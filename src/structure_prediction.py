import os
import shutil
import subprocess
from RNA import RNA
from Protein import Protein
import math
import random
import tarfile
import time
from custom_types import Config
from stopwatch import Stopwatch
from typing import List, Tuple, Optional
from io import TextIOWrapper

def predict_structures(population: List[RNA], targets: Optional[List[Protein]], generation_num: int, config: Config):
    stopwatch = Stopwatch()
    os.makedirs(config['tmp_dir'], exist_ok=True)
    input_root = f'{config["tmp_dir"]}/boltz_inputs'
    input_dirs = [f'{input_root}/partition_{i}' for i in range(config['num_gpus'])]
    output_dir = f'{config["tmp_dir"]}/boltz_outputs'
    cache_dir = f'{config["tmp_dir"]}/boltz_cache'
    archive_dir = config['archive_dir']
    pdb_dir = f'{config["tmp_dir"]}/pdb'
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(archive_dir, exist_ok=True)
    os.makedirs(pdb_dir, exist_ok=True)

    stopwatch.start('preparing Boltz-2 inputs')
    prepare_for_predicting(population, targets, input_dirs, None if targets is None else config['msa_dir'])
    stopwatch.stop()

    stopwatch.start('predicting structures with Boltz-2')
    run_predictions(input_dirs, output_dir, cache_dir, config['boltz_container'], config['singularity_bind_path'])
    stopwatch.stop()

    stopwatch.start('archiving Boltz-2 results')
    archive_results(f'{archive_dir}/boltz_predictions_gen_{generation_num}_{math.floor(time.time())}.tar.gz', output_dir)
    stopwatch.stop()

    stopwatch.start('gathering Boltz-2 predictions')
    gather_predictions(input_dirs, output_dir, pdb_dir)
    stopwatch.stop()

    stopwatch.start('removing Boltz-2 temporary files')
    shutil.rmtree(input_root)
    shutil.rmtree(output_dir)
    stopwatch.stop()

def write_yaml(path: str, rna_seq: str, prot_id: Optional[str], prot_seq: Optional[str], msa_dir: Optional[str]):
    assert((prot_id is None) == (prot_seq is None) == (msa_dir is None))
    with open(path, 'w') as f:
        f.write(f'version: 1\nsequences:\n')
        if prot_id is not None:
            f.write(f'  - protein:\n      id: A\n      sequence: {prot_seq}\n      msa: {msa_dir}/{prot_id}.a3m\n')
        f.write(f'  - rna:\n      id: B\n      sequence: {rna_seq}\n')
        f.write(f'      modifications:\n')
        for i, base in enumerate(rna_seq):
            if base == 'C':
                f.write(f'        - position: {i}\n          ccd: CFZ\n')
            elif base == 'U':
                f.write(f'        - position: {i}\n          ccd: UFT\n')

def pair_rna_prot(population: List[RNA], targets: List[Protein]):
    pairs: List[Tuple[RNA, Protein]] = []
    for rna in population:
        for t in targets:
            pairs.append((rna, t))
    return pairs

def divide_to_partitions(entries: list, partition_count: int):
    count = len(entries)
    entries_per_partition = math.ceil(count / partition_count)
    smaller_count = entries_per_partition * partition_count - count
    full_count = partition_count - smaller_count
    random.Random(42).shuffle(entries)
    partitions = []
    allocated = 0
    for i in range(partition_count):
        size = entries_per_partition if i < full_count else entries_per_partition - 1
        partitions.append(entries[allocated:allocated+size])
        allocated += size
    return partitions

def write_partition(pairs: List[Tuple[RNA, Optional[Protein]]], input_dir: str, msa_dir: Optional[str]):
    if os.path.exists(input_dir):
        shutil.rmtree(input_dir)
    os.makedirs(input_dir)
    for rna, prot in pairs:
        if prot is None:
            write_yaml(f'{input_dir}/{rna.id}.yaml', rna.sequence, None, None, None)
        else:
            write_yaml(f'{input_dir}/{rna.id}_{prot.id}.yaml', rna.sequence, prot.id, prot.sequence, msa_dir)

def prepare_for_predicting(population: List[RNA], targets: Optional[List[Protein]], input_dirs: List[str], msa_dir: Optional[str]):
    partition_count = len(input_dirs)
    partitions = divide_to_partitions(
        [(r, None) for r in population] if targets is None else pair_rna_prot(population, targets),
        partition_count
    )
    for i in range(partition_count):
        write_partition(partitions[i], input_dirs[i], msa_dir)

def launch_boltz_instance(input_dir: str, output_dir: str, cache_dir: str, gpu: str, boltz_container: str, bind_path: str):
    env = os.environ.copy()
    env['CUDA_VISIBLE_DEVICES'] = gpu
    log_file = open(f'{output_dir}/boltz_{gpu}.log', 'a')
    process = subprocess.Popen(
        [
            shutil.which('singularity'), 'exec',
            '--bind', bind_path,
            boltz_container,
            'boltz', 'predict', input_dir,
            '--output_format', 'pdb',
            '--out_dir', output_dir,
            '--cache', cache_dir,
            '--no_kernels'
        ],
        stdout=log_file,
        stderr=subprocess.STDOUT,
        env=env
    )
    return process, log_file

def run_predictions(input_dirs: List[str], output_dir: str, cache_dir: str, boltz_container: str, bind_path: str):
    processes: List[Tuple[subprocess.Popen, TextIOWrapper]] = []
    for i in range(len(input_dirs)):
        processes.append(launch_boltz_instance(
            input_dirs[i], output_dir, cache_dir, str(i), boltz_container, bind_path
        ))
    for process, file_pointer in processes:
        process.wait()
        file_pointer.close()
    codes = [t[0].returncode for t in processes]
    if any(codes):
        raise Exception(f'boltz-2 run exited with non-zero code {codes}')

def archive_results(output_file: str, source_dir: str):
    with tarfile.open(output_file, 'w:gz') as tar:
        tar.add(source_dir, arcname=os.path.basename(source_dir))

def gather_predictions(input_dirs: List[str], output_dir: str, destination: str):
    for input_dir in input_dirs:
        dir_name = input_dir.split('/')[-1]
        root = f'{output_dir}/boltz_results_{dir_name}/predictions'
        entries = os.listdir(root)
        for entry in entries:
            shutil.move(f'{root}/{entry}/{entry}_model_0.pdb', f'{destination}/{entry}.pdb')

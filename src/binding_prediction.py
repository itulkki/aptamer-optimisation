import os
import shutil
import subprocess
from RNA import RNA
from Protein import Protein
from custom_types import Config
from stopwatch import Stopwatch
from typing import List, Tuple
import math
import time
from io import TextIOWrapper
import random
import tarfile

def get_output_csv_location(config: Config):
    return f'{config["tmp_dir"]}/coral_output.csv'

def predict_binding(population: List[RNA], targets: List[Protein], generation_num: int, config: Config):
    from structure_prediction import pair_rna_prot

    stopwatch = Stopwatch()
    input_dir = f'{config["tmp_dir"]}/coral_input'
    output_dir = f'{config["tmp_dir"]}/coral_tmp'
    input_csvs = [f'{input_dir}/coral_input_gpu_{i}.csv' for i in range(config['num_gpus'])]
    output_csvs = [f'{output_dir}/coral_output_gpu_{i}.csv' for i in range(config['num_gpus'])]
    output_csv = get_output_csv_location(config)
    archive_ending = f'gen_{generation_num}_{math.floor(time.time())}'
    archive_csv = f'{config["archive_dir"]}/coral_output_{archive_ending}.csv'
    archive_tar = f'{config["archive_dir"]}/coral_outputs_{archive_ending}.tar.gz'
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(input_dir, exist_ok=True)

    stopwatch.start('forming rna-prot pairs')
    pairs = pair_rna_prot(population, targets)
    stopwatch.stop()

    stopwatch.start('writing Coral inputs')
    write_input_csvs(pairs, input_csvs)
    stopwatch.stop()

    stopwatch.start('predicting binding with Coral')
    run_coral(input_csvs, output_csvs, config['coral_container'], config['singularity_bind_path'], output_dir)
    stopwatch.stop()

    stopwatch.start('gathering Coral predictions')
    gather_predictions(output_csvs, output_csv)
    stopwatch.stop()

    stopwatch.start('archiving Coral predictions')
    shutil.copyfile(output_csv, archive_csv)
    archive_results(archive_tar, output_dir)
    stopwatch.stop()

    stopwatch.start('removing Coral temporary files')
    shutil.rmtree(input_dir)
    shutil.rmtree(output_dir)
    stopwatch.stop()

def write_input_csv(pairs: List[Tuple[RNA, Protein]], input_csv: str):
    with open(input_csv, 'w') as f:
        f.write('RNA_id,Protein_id,RNA_seqs,Prot_seqs')
        for rna, prot in pairs:
            f.write(f'\n{rna.id},{prot.id},{rna.sequence},{prot.sequence}')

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

def write_input_csvs(pairs: List[Tuple[RNA, Protein]], input_csvs: str):
    partition_count = len(input_csvs)
    partitions = divide_to_partitions(pairs, partition_count)
    for i in range(partition_count):
        write_input_csv(partitions[i], input_csvs[i])

def launch_coral_instance(input_csv: str, output_csv: str, coral_container: str, bind_path: str, gpu: str, output_dir: str):
    env = os.environ.copy()
    env['CUDA_VISIBLE_DEVICES'] = gpu
    log_file = open(f'{output_dir}/coral_{gpu}.log', 'a')
    process = subprocess.Popen(
        [
            shutil.which('singularity'), 'run',
            '--bind', bind_path,
            coral_container,
            '--input-csv', input_csv,
            '--output', output_csv
        ],
        stdout=log_file,
        stderr=subprocess.STDOUT,
        env=env
    )
    return process, log_file

def run_coral(input_csvs: List[str], output_csvs: List[str], coral_container: str, bind_path: str, output_dir: str):
    processes: List[Tuple[subprocess.Popen, TextIOWrapper]] = []
    for i in range(len(input_csvs)):
        processes.append(launch_coral_instance(
            input_csvs[i], output_csvs[i], coral_container, bind_path, str(i), output_dir
        ))
    for process, file_pointer in processes:
        process.wait()
        file_pointer.close()
    codes = [t[0].returncode for t in processes]
    if any(codes):
        raise Exception(f'coral run exited with non-zero code {codes}')

def archive_results(output_file: str, source_dir: str):
    with tarfile.open(output_file, 'w:gz') as tar:
        tar.add(source_dir, arcname=os.path.basename(source_dir))

output_csv_header_line = 'RNA_id,Protein_id,PDB_id,RNA_seqs,Prot_seqs,prediction,interaction_probability,non_interaction_probability\n'

def load_output_csv_lines(output_csv: str):
    with open(output_csv, 'r') as f:
        lines = f.readlines()
        assert(lines[0] == output_csv_header_line)
    return lines[1:]

def gather_predictions(output_csvs: List[str], output_csv: str):
    with open(output_csv, 'w') as f:
        f.write(output_csv_header_line)
        for csv in output_csvs:
            lines = load_output_csv_lines(csv)
            f.writelines(lines)

def read_coral_results(output_csv: str):
    results: dict[str, float] = dict()
    lines = load_output_csv_lines(output_csv)
    for line in lines:
        parts = line.split(',')
        id = f'{parts[0]}_{parts[1]}'
        prediction = float(parts[6])
        results[id] = prediction
    return results

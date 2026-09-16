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

def get_output_csv_location(config: Config):
    return f'{config["tmp_dir"]}/copra_output.csv'

def predict_binding_affinities(population: List[RNA], targets: List[Protein], generation_num: int, config: Config):
    from structure_prediction import pair_rna_prot, archive_results

    stopwatch = Stopwatch()
    pdb_dir = f'{config["tmp_dir"]}/pdb'
    input_csv = f'{config["tmp_dir"]}/copra_input.csv'
    output_csv = get_output_csv_location(config)
    cache_dir = f'{config["tmp_dir"]}/copra_cache'
    archive_csv = f'{config["archive_dir"]}/copra_output_gen_{generation_num}_{math.floor(time.time())}.csv'
    archive_tar = f'{config["archive_dir"]}/copra_outputs_gen_{generation_num}_{math.floor(time.time())}.tar.gz'
    work_dir = f'{config["tmp_dir"]}/copra_work'
    os.makedirs(cache_dir, exist_ok=True)
    os.makedirs(work_dir, exist_ok=True)

    stopwatch.start('forming and filtering rna-prot pairs')
    pairs = pair_rna_prot(population, targets)
    pairs = get_pairs_with_pdbs(pairs, pdb_dir)
    stopwatch.stop()

    stopwatch.start('writing CoPRA input csv')
    write_input_csv(pairs, input_csv)
    stopwatch.stop()

    stopwatch.start('predicting binding affinities with CoPRA')
    run_copra(input_csv, output_csv, pdb_dir, cache_dir, work_dir, config['copra_container'], config['singularity_bind_path'], config['copra_weights_path'])
    stopwatch.stop()

    stopwatch.start('archiving CoPRA predictions')
    shutil.copyfile(output_csv, archive_csv)
    archive_results(archive_tar, f'{work_dir}/outputs')
    stopwatch.stop()

    stopwatch.start('removing CoPRA temporary files')
    os.remove(input_csv)
    shutil.rmtree(cache_dir)
    shutil.rmtree(work_dir)
    shutil.rmtree(pdb_dir)
    stopwatch.stop()

def get_pairs_with_pdbs(pairs: List[Tuple[RNA, Protein]], pdb_dir: str):
    pairs_with_pdbs = []
    pdbs = set(os.listdir(pdb_dir))
    for pair in pairs:
        if f'{pair[0].id}_{pair[1].id}.pdb' in pdbs:
            pairs_with_pdbs.append(pair)
    return pairs_with_pdbs

def write_input_csv(pairs: List[Tuple[RNA, Protein]], input_csv: str):
    with open(input_csv, 'w') as f:
        f.write('id,pdb_file,protein_chains,rna_chains,protein_sequence,rna_sequence')
        for rna, prot in pairs:
            id = f'{rna.id}_{prot.id}'
            f.write(f'\n{id},{id}.pdb,A,B,{prot.sequence},{rna.sequence}')

def run_copra(input_csv: str, output_csv: str, pdb_dir: str, cache_dir: str, work_dir: str, copra_container: str, bind_path: str, weights_path: str):
    res = subprocess.run([
        shutil.which('singularity'), 'run',
        '--bind', bind_path,
        '--bind', f'{weights_path}:/weights:ro',
        copra_container,
        '--input-csv', input_csv,
        '--output-csv', output_csv,
        '--pdb-dir', pdb_dir,
        '--cache-dir', cache_dir,
        '--work-dir', work_dir,
        '--weights-dir', '/weights'
    ])
    if res.returncode != 0:
        raise Exception(f'copra run exited with non-zero code {res.returncode}')

def read_copra_results(output_csv: str):
    results: dict[str, float] = dict()
    with open(output_csv, 'r') as f:
        lines = f.readlines()
        assert(lines[0] == 'id,pdb_file,protein_chains,rna_chains,protein_sequence,rna_sequence,predicted_dG_kcal_mol\n')
        for line in lines[1:]:
            parts = line.split(',')
            id = parts[0]
            affinity = float(parts[6])
            results[id] = (-affinity - 5) * 0.125
    return results

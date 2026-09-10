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
    return f'{config["tmp_dir"]}/coral_output.csv'

def predict_binding(population: List[RNA], targets: List[Protein], generation_num: int, config: Config):
    from structure_prediction import pair_rna_prot

    stopwatch = Stopwatch()
    input_csv = f'{config["tmp_dir"]}/coral_input.csv'
    output_csv = get_output_csv_location(config)
    archive_csv = f'{config["archive_dir"]}/coral_output_gen_{generation_num}_{math.floor(time.time())}.csv'

    stopwatch.start('forming rna-prot pairs')
    pairs = pair_rna_prot(population, targets)
    stopwatch.stop()

    stopwatch.start('writing Coral input csv')
    write_input_csv(pairs, input_csv)
    stopwatch.stop()

    stopwatch.start('predicting binding with Coral')
    run_coral(input_csv, output_csv, config['coral_container'], config['singularity_bind_path'])
    stopwatch.stop()

    stopwatch.start('archiving Coral predictions')
    shutil.copyfile(output_csv, archive_csv)
    stopwatch.stop()

    stopwatch.start('removing Coral temporary files')
    os.remove(input_csv)
    stopwatch.stop()

def write_input_csv(pairs: List[Tuple[RNA, Protein]], input_csv: str):
    with open(input_csv, 'w') as f:
        f.write('RNA_id,Protein_id,RNA_seqs,Prot_seqs')
        for rna, prot in pairs:
            f.write(f'\n{rna.id},{prot.id},{rna.sequence},{prot.sequence}')

def run_coral(input_csv: str, output_csv: str, coral_container: str, bind_path: str):
    res = subprocess.run([
        shutil.which('singularity'), 'run',
        '--bind', bind_path,
        coral_container,
        '--input-csv', input_csv,
        '--output', output_csv
    ])
    if res.returncode != 0:
        raise Exception(f'coral run exited with non-zero code {res.returncode}')

def read_coral_results(output_csv: str):
    results: dict[str, float] = dict()
    with open(output_csv, 'r') as f:
        lines = f.readlines()
        assert(lines[0] == 'RNA_id,Protein_id,PDB_id,RNA_seqs,Prot_seqs,prediction,interaction_probability,non_interaction_probability\n')
        for line in lines[1:]:
            parts = line.split(',')
            id = f'{parts[0]}_{parts[1]}'
            prediction = float(parts[6])
            results[id] = prediction
    return results

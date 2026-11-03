import sys
import os
from RNA import RNA
from Protein import Protein
from structure_prediction import predict_structures
from binding_affinity_prediction import predict_binding_affinities
from binding_prediction import predict_binding
from custom_types import Config
import json
from typing import List
from State import State
import reporting
from score_and_mutate import score_and_mutate
import subprocess

def load_config() -> Config:
    with open('./config.json', 'r') as f:
        return json.load(f)

def load_RNAs(file: str):
    out: List[RNA] = []
    with open(file, 'r') as f:
        for line in f.readlines():
            out.append(RNA.from_json(line))
    return out

def load_proteins(file: str):
    out: List[Protein] = []
    with open(file, 'r') as f:
        for line in f.readlines():
            id, seq = line.strip().split(' ')
            out.append(Protein(id, seq))
    return out

def load_state():
    with open('./state.json', 'r') as f:
        return State.from_json(f.read())

def save_state(state: State):
    with open('./state.json', 'w') as f:
        f.write(state.to_json())

def launch_score_and_mutate(biopython_container: str, bind_path: str):
    res = subprocess.run([
        'singularity', 'run',
        '--bind', bind_path,
        biopython_container,
        'python3', 'src/score_and_mutate.py'
    ])
    if res.returncode != 0:
        raise Exception(f'score and mutate step exited with non-zero code {res.returncode}')

def get_state(config: Config):
    try:
        return load_state()
    except:
        state = State(0, 1, load_RNAs('data/rna_sequences.jsonl'), [], [], 0, reporting.file, None, None)
        if config['mode'] == 'structure':
            state.reference_rna = load_RNAs('data/reference_rna.json')[0]
            state.reference_pdb = 'data/reference_rna.pdb'
        else:
            state.targets = load_proteins('data/target_sequences.txt')
            state.antitargets = load_proteins('data/antitarget_sequences.txt')
        save_state(state)
        return state

def coral_program_loop(config: Config, state: State):
    while True:
        if state.step == 1:
            predict_binding(state.population, state.targets + state.antitargets, state.generation, config)
            state.step += 1
        elif state.step == 2:
            score_and_mutate(state, config)
            state.step = 1
            state.generation += 1
        else:
            raise Exception(f'Unrecognized step: {state.step}')
        save_state(state)

def copra_program_loop(config: Config, state: State):
    while True:
        if state.step == 1:
            predict_structures(state.population, state.targets + state.antitargets, state.generation, config)
            state.step += 1
        elif state.step == 2:
            predict_binding_affinities(state.population, state.targets + state.antitargets, state.generation, config)
            state.step += 1
        elif state.step == 3:
            score_and_mutate(state, config)
            state.step = 1
            state.generation += 1
        else:
            raise Exception(f'Unrecognized step: {state.step}')
        save_state(state)

def structure_preserving_program_loop(config: Config, state: State):
    while True:
        if state.step == 1:
            predict_structures(state.population, None, state.generation, config)
            state.step += 1
        elif state.step == 2:
            launch_score_and_mutate(config['biopython_container'], config['singularity_bind_path'])
            state = load_state()
            state.step = 1
            state.generation += 1
        else:
            raise Exception(f'Unrecognized step: {state.step}')
        save_state(state)

def main(args: List[str]):
    config = load_config()
    state = get_state(config)

    reporting.set_report_file(state.report_file)

    os.makedirs(config['tmp_dir'], exist_ok=True)
    os.makedirs(config['archive_dir'], exist_ok=True)

    reporting.report('session start')

    if config['mode'] == 'copra':
        copra_program_loop(config, state)
    elif config['mode'] == 'coral':
        coral_program_loop(config, state)
    elif config['mode'] == 'structure':
        structure_preserving_program_loop(config, state)
    else:
        raise Exception(f'Unrecognized mode: {config['mode']}')

if __name__ == '__main__':
    main(sys.argv)

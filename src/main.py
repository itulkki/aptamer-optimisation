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
import time

def load_config() -> Config:
    with open('./config.json', 'r') as f:
        return json.load(f)

def load_RNAs(file: str):
    out: List[RNA] = []
    with open(file, 'r') as f:
        for line in f.readlines():
            if len(line.strip()) == 0:
                continue
            out.append(RNA.from_json(line))
    return out

def load_proteins(file: str):
    out: List[Protein] = []
    with open(file, 'r') as f:
        for line in f.readlines():
            line = line.strip()
            if len(line) == 0:
                continue
            id, seq = line.split(' ')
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

def coral_program_loop_body(config: Config, state: State):
    if state.step == 1:
        predict_binding(state.population, state.targets + state.antitargets, state.generation, config)
        state.step += 1
    elif state.step == 2:
        score_and_mutate(state, config)
        state.step = 1
        state.generation += 1
    else:
        raise Exception(f'Unrecognized step: {state.step}')
    return state

def copra_program_loop_body(config: Config, state: State):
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
    return state

def structure_preserving_program_loop_body(config: Config, state: State):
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
    return state

def program_loop(config: Config, state: State, start_time: float):
    last_generation_runtime = 0.0
    generation = -1

    while True:
        if generation != state.generation:
            generation = state.generation
            if config['max_generations'] is not None and state.generation > config['max_generations']:
                reporting.report('max generations reached')
                break
            time_estimate = time.time() - start_time + last_generation_runtime * 1.2
            if config['max_runtime_seconds'] is not None and time_estimate > config['max_runtime_seconds']:
                reporting.report('stopping due to time limit')
                break
            last_generation_runtime = -time.time()

        if config['mode'] == 'copra':
            state = copra_program_loop_body(config, state)
        elif config['mode'] == 'coral':
            state = coral_program_loop_body(config, state)
        elif config['mode'] == 'structure':
            state = structure_preserving_program_loop_body(config, state)
        else:
            raise Exception(f'Unrecognized mode: {config["mode"]}')
        save_state(state)

        if generation != state.generation:
            last_generation_runtime += time.time()

    return state

def main(args: List[str]):
    start_time = time.time()
    config = load_config()
    state = get_state(config)

    reporting.set_report_file(state.report_file)

    os.makedirs(config['tmp_dir'], exist_ok=True)
    os.makedirs(config['archive_dir'], exist_ok=True)

    reporting.report('session start')

    state = program_loop(config, state, start_time)

    reporting.report(f'stopping\ngeneration: {state.generation}\nruntime: {time.time() - start_time} s')

if __name__ == '__main__':
    main(sys.argv)

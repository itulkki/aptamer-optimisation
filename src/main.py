import sys
from RNA import RNA
from Protein import Protein
from structure_prediction import predict_structures
from binding_affinity_prediction import predict_binding_affinities
from custom_types import Config
import json
from typing import List
from State import State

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

def main(args: List[str]):
    config = load_config()
    rnas = load_RNAs('./data/rna_sequences.jsonl')
    for rna in rnas:
        rna = rnas[1]
        targets = load_proteins(f'./data/proteins/{rna.id}_target_sequences.txt') + load_proteins(f'./data/proteins/{rna.id}_antitarget_sequences.txt')
        #predict_structures([rna], targets, 0, config)
        predict_binding_affinities([rna], targets, config)
        break

if __name__ == '__main__':
    main(sys.argv)

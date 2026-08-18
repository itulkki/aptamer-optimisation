import sys
from RNA import RNA
from structure_prediction import predict_structures
from custom_types import Config
import json
from typing import List, Tuple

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
    out: List[Tuple[str, str]] = []
    with open(file, 'r') as f:
        for line in f.readlines():
            id, seq = line.strip().split(' ')
            out.append((id, seq))
    return out

def main(args: List[str]):
    config = load_config()
    rnas = load_RNAs('./data/rna_sequences.jsonl')
    for rna in rnas:
        targets = load_proteins(f'./data/proteins/{rna.id}_target_sequences.txt') + load_proteins(f'./data/proteins/{rna.id}_antitarget_sequences.txt')
        predict_structures([rna], targets, 0, config)
        break

if __name__ == '__main__':
    main(sys.argv)

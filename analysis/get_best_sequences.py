import sys
import os

sys.path.append('./../src/')

from RNA import RNA

from typing import List, Set

archive_path = './../data/archive/'
generation_files = list(filter(
    lambda f: f.startswith('generation_'),
    os.listdir(archive_path)
))
generation_files.sort(key=lambda f: int(f.split('_')[1]))

candidates: List[RNA] = []
for file in generation_files:
    with open(archive_path + file) as f:
        lines = f.readlines()
    for line in lines:
        rna = RNA.from_json(line)
        if rna.scores.target_binding_score + rna.scores.antitarget_binding_score > 1.70:
            candidates.append(rna)

candidate_sequences: Set[str] = set()
filtered_candidates: list[RNA] = []
for rna in candidates:
    if rna.sequence not in candidate_sequences:
        candidate_sequences.add(rna.sequence)
        filtered_candidates.append(rna)

filtered_candidates.sort(key=lambda r: r.scores.target_binding_score + r.scores.antitarget_binding_score, reverse=True)

print(repr(filtered_candidates[0]))

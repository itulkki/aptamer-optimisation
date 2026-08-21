import json
from RNA import RNA
from Protein import Protein
from typing import List

class State:
    def __init__(
        self, generation: int, step: int, population: List[RNA], targets: List[Protein],
        antitargets: List[Protein], last_rna_id: int, report_file: str
    ):
        self.generation = generation
        self.step = step
        self.population = population
        self.targets = targets
        self.antitargets = antitargets
        self.last_rna_id = last_rna_id
        self.report_file = report_file

    def to_dict(self):
        return {
            'generation': self.generation,
            'step': self.step,
            'population': [r.to_dict() for r in self.population],
            'targets': [p.to_dict() for p in self.targets],
            'antitargets': [p.to_dict() for p in self.antitargets],
            'last_rna_id': self.last_rna_id,
            'report_file': self.report_file
        }

    @staticmethod
    def from_dict(d: dict):
        return State(
            d['generation'],
            d['step'],
            [RNA.from_dict(s) for s in d['population']],
            [Protein.from_dict(s) for s in d['targets']],
            [Protein.from_dict(s) for s in d['antitargets']],
            d['last_rna_id'],
            d['report_file']
        )

    def to_json(self):
        return json.dumps(self.to_dict())

    @staticmethod
    def from_json(s: str):
        return State.from_dict(json.loads(s))

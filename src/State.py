import json
from RNA import RNA
from Protein import Protein
from typing import List

class State:
    def __init__(self, generation: int, step: int, population: List[RNA], targets: List[Protein], antitargets: List[Protein]):
        self.generation = generation
        self.step = step
        self.population = population
        self.targets = targets
        self.antitargets = antitargets

    def to_dict(self):
        return {
            'generation': self.generation,
            'step': self.step,
            'population': self.population,
            'targets': self.targets,
            'antitargets': self.antitargets
        }

    @staticmethod
    def from_dict(d: dict):
        return State(
            d['generation'],
            d['step'],
            d['population'],
            d['targets'],
            d['antitargets']
        )

    def to_json(self):
        d = self.to_dict()
        d['population'] = [r.to_json() for r in d['population']]
        d['targets'] = [p.to_json() for p in d['targets']]
        d['antitargets'] = [p.to_json() for p in d['antitargets']]
        return json.dumps(d)

    @staticmethod
    def from_json(s: str):
        d = json.loads(s)
        d['population'] = [RNA.from_json(s) for s in d['population']]
        d['targets'] = [Protein.from_json(s) for s in d['targets']]
        d['antitargets'] = [Protein.from_json(s) for s in d['antitargets']]
        return State.from_dict(d)

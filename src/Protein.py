import json

class Protein:
    def __init__(self, id: str, sequence: str):
        assert(type(id) == str)
        assert(type(sequence) == str)
        self.id = id
        self.sequence = sequence

    def __hash__(self):
        return hash(self.id)

    def __str__(self):
        return f'{self.id}:{self.sequence}'

    def __repr__(self):
        return f'Protein(id={repr(self.id)}, sequence={repr(self.sequence)})'

    def to_dict(self):
        return {
            'id': self.id,
            'sequence': self.sequence
        }

    @staticmethod
    def from_dict(d: dict):
        return Protein(d['id'], d['sequence'])

    def to_json(self):
        d = self.to_dict()
        return json.dumps(d)

    @staticmethod
    def from_json(s: str):
        d = json.loads(s)
        return Protein.from_dict(d)

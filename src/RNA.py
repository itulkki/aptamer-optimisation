from typing import List, Optional

class RNA:
    def __init__(self, id: str, sequence: str, start_primer_len: int, end_primer_len: int, parents: List[str] = [], mutation: Optional[str] = None):
        self.id = id
        self.sequence = sequence
        self.start_primer_end = start_primer_len
        self.end_primer_start = len(sequence) - end_primer_len
        self.parents = parents
        self.mutation = mutation

    @property
    def length(self):
        return len(self.sequence)

    def __len__(self):
        return self.length

    @property
    def start_primer_len(self):
        return self.start_primer_end

    @property
    def end_primer_len(self):
        return self.length - self.end_primer_start

    @property
    def center_len(self):
        return self.end_primer_start - self.start_primer_end

    def __str__(self):
        start_primer = self.sequence[0:self.start_primer_end]
        center = self.sequence[self.start_primer_end:self.end_primer_start]
        end_primer = self.sequence[self.end_primer_start:self.length]
        return f'{self.id}:{start_primer}-{center}-{end_primer}'

    def to_dict(self):
        return {
            'id': self.id,
            'sequence': self.sequence,
            'start_primer_len': self.start_primer_len,
            'end_primer_len': self.end_primer_len,
            'parents': self.parents,
            'mutation': self.mutation
        }

    def __repr__(self):
        properties = []
        for property, value in self.to_dict().items():
            properties.append(f'{property}={repr(value)}')
        return f'RNA({", ".join(properties)})'

    def to_json(self):
        import json
        d = self.to_dict()
        return json.dumps(d)

    @staticmethod
    def from_dict(d: dict):
        return RNA(
            d['id'],
            d['sequence'],
            d['start_primer_len'],
            d['end_primer_len'],
            d['parents'],
            d['mutation']
        )

    @staticmethod
    def from_json(s: str):
        import json
        d = json.loads(s)
        return RNA.from_dict(d)

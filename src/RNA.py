from typing import List, Optional
import json

class SequenceScore:
    def __init__(self, target_binding_score: float, antitarget_binding_score: float, similarity_score: float, length_score: float):
        assert(type(target_binding_score) == float)
        assert(type(antitarget_binding_score) == float)
        assert(type(similarity_score) == float)
        assert(type(length_score) == float)
        self.target_binding_score = target_binding_score
        self.antitarget_binding_score = antitarget_binding_score
        self.similarity_score = similarity_score
        self.length_score = length_score

    def to_dict(self):
        return {
            'target_binding_score': self.target_binding_score,
            'antitarget_binding_score': self.antitarget_binding_score,
            'similarity_score': self.similarity_score,
            'length_score': self.length_score
        }

    @staticmethod
    def from_dict(d: dict):
        return SequenceScore(
            d['target_binding_score'],
            d['antitarget_binding_score'],
            d['similarity_score'],
            d['length_score']
        )

    def __repr__(self):
        properties = []
        for property, value in self.to_dict().items():
            properties.append(f'{property}={repr(value)}')
        return f'SequenceScore({", ".join(properties)})'

class RNA:
    """
    An instance of the RNA class represents a single RNA sequence.
    The instances of the class are supposed to be immutable,
    except that the 'scores' property can be set without creating a new instance.
    """

    def __init__(
        self, id: str, sequence: str, start_primer_len: int, end_primer_len: int,
        parents: List[str] = [], mutation: Optional[str] = None, scores: Optional[SequenceScore] = None
    ):
        assert(type(id) == str)
        assert(type(sequence) == str)
        assert(type(start_primer_len) == int)
        assert(type(end_primer_len) == int)
        assert(type(parents) == list and all(type(e) == str for e in parents))
        assert(mutation is None or type(mutation) == str)
        assert(scores is None or isinstance(scores, SequenceScore))
        assert(start_primer_len + end_primer_len <= len(sequence))
        self.id = id
        self.sequence = sequence
        self.start_primer_end = start_primer_len
        self.end_primer_start = len(sequence) - end_primer_len
        self.parents = parents
        self.mutation = mutation
        self.scores = scores

    def __hash__(self):
        return hash(self.id)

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

    @property
    def start_primer(self):
        return self.sequence[0:self.start_primer_end]

    @property
    def end_primer(self):
        return self.sequence[self.end_primer_start:]

    @property
    def center(self):
        return self.sequence[self.start_primer_end:self.end_primer_start]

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
            'mutation': self.mutation,
            'scores': self.scores if self.scores is None else self.scores.to_dict()
        }

    def __repr__(self):
        properties = []
        for property, value in self.to_dict().items():
            if property == 'scores':
                properties.append(f'scores={repr(self.scores)}')
            else:
                properties.append(f'{property}={repr(value)}')
        return f'RNA({", ".join(properties)})'

    def to_json(self):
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
            d['mutation'],
            None if 'scores' not in d or d['scores'] is None else SequenceScore.from_dict(d['scores'])
        )

    @staticmethod
    def from_json(s: str):
        d = json.loads(s)
        return RNA.from_dict(d)

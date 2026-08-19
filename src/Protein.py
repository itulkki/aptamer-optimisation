class Protein:
    def __init__(self, id: str, sequence: str):
        self.id = id
        self.sequence = sequence

    def __str__(self):
        return f'{self.id}:{self.sequence}'

    def __repr__(self):
        return f'Protein(id={repr(self.id)}, sequence={repr(self.sequence)})'

from typing import Set

db_file = 'data/sequence_db.txt'

db: Set[str] = set()
try:
    with open(db_file, 'r') as f:
        db = set(seq.strip() for seq in f.readlines())
except:
    print('starting with an empty sequence db')

def save():
    with open(db_file, 'w') as f:
        first = True
        for seq in db:
            if first:
                first = False
            else:
                f.write('\n')
            f.write(seq)

def add(sequence: str):
    db.add(sequence)

def has(sequence: str):
    return sequence in db

from RNA import RNA
from Bio import Align
import random

aligner = Align.PairwiseAligner(mode='global')

def generate_nucleotides(count: int):
    choices = ['A', 'C', 'D', 'U']
    return ''.join(choices[random.randint(0, 3)] for _ in range(count))

def get_index_after_deletion(index: int, start: int, end: int):
    if end < index:
        return index - end
    elif start < index and end >= index:
        return start
    else:
        return index

def get_index_after_insertion(index: int, start: int, length: int):
    if start < index:
        return index + length
    else:
        return index

def delete_nucleotides(rna: RNA, index: int, length: int):
    end = index + length
    sequence = rna.sequence[0:index] + rna.sequence[end:rna.length]
    start_primer_end = get_index_after_deletion(rna.start_primer_end, index, end)
    end_primer_start = get_index_after_deletion(rna.end_primer_start, index, end)
    return RNA(
        'id',
        sequence,
        start_primer_end,
        len(sequence) - end_primer_start,
        [rna.id],
        'deletion'
    )

def insert_nucleotides(rna: RNA, index: int, length: int):
    sequence = rna.sequence[0:index] + generate_nucleotides(length) + rna.sequence[index:rna.length]
    start_primer_end = get_index_after_insertion(rna.start_primer_end, index, length)
    end_primer_start = get_index_after_insertion(rna.end_primer_start, index, length)
    return RNA(
        'id',
        sequence,
        start_primer_end,
        len(sequence) - end_primer_start,
        [rna.id],
        'insertion'
    )

def substitute_nucleotides(rna: RNA, index: int, length: int):
    sequence = rna.sequence[0:index] + generate_nucleotides(length) + rna.sequence[index+length:rna.length]
    return RNA(
        'id',
        sequence,
        rna.start_primer_len,
        rna.end_primer_len,
        [rna.id],
        'substitution'
    )

def deletion(rna: RNA):
    position = random.randint(1, rna.length + rna.start_primer_len + rna.end_primer_len)
    if position <= rna.start_primer_len * 2:
        index = position // 2 - 1
    elif position <= rna.start_primer_len * 2 + rna.center_len:
        index = position - rna.start_primer_len - 1
    else:
        index = (position - rna.start_primer_len * 2 - rna.center_len) // 2 + rna.start_primer_len + rna.center_len - 1
    length = random.randint(1, min(5, rna.length - index - 1))
    return delete_nucleotides(rna, index, length)

def insertion(rna: RNA):
    length = random.randint(1, 3)
    index = random.randint(0, rna.length)
    return insert_nucleotides(rna, index, length)

def substitution(rna: RNA):
    length = random.randint(1, min(3, rna.length))
    index = random.randint(0, rna.length - length)
    return substitute_nucleotides(rna, index, length)

def crossover(a: RNA, b: RNA):
    pass

def mutate(population: list[str], samples: int):
    pass
from RNA import RNA
import random
import numpy as np
from reporting import report
from State import State
from needleman_wunsch import align
from typing import List, Optional
import sequence_db

deletion_prob = 0.7
insertion_prob = 0.0
substitution_prob = 0.0
crossover_prob = 0.3

probs = np.array([deletion_prob, insertion_prob, substitution_prob, crossover_prob])
probs_without_crossover = np.array([deletion_prob, insertion_prob, substitution_prob])
probs_without_crossover /= probs_without_crossover.sum()

last_rna_id = 0
def generate_new_id() -> str:
    global last_rna_id
    last_rna_id += 1
    return str(last_rna_id)

def generate_nucleotides(count: int):
    choices = ['A', 'C', 'D', 'U']
    return ''.join(choices[random.randint(0, 3)] for _ in range(count))

def get_index_after_deletion(index: int, start: int, end: int):
    if end < index:
        return index - (end - start)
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
        generate_new_id(),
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
        generate_new_id(),
        sequence,
        start_primer_end,
        len(sequence) - end_primer_start,
        [rna.id],
        'insertion'
    )

def substitute_nucleotides(rna: RNA, index: int, length: int):
    sequence = rna.sequence[0:index] + generate_nucleotides(length) + rna.sequence[index+length:rna.length]
    return RNA(
        generate_new_id(),
        sequence,
        rna.start_primer_len,
        rna.end_primer_len,
        [rna.id],
        'substitution'
    )

def deletion(rna: RNA):
    #position = random.randint(1, rna.length + rna.start_primer_len + rna.end_primer_len)
    #if position <= rna.start_primer_len * 2:
    #    index = max(0, position // 2 - 1)
    #elif position <= rna.start_primer_len * 2 + rna.center_len:
    #    index = position - rna.start_primer_len - 1
    #else:
    #    index = max(0, (position - rna.start_primer_len * 2 - rna.center_len) // 2 + rna.start_primer_len + rna.center_len - 1)

    #index = random.randint(0, rna.length - 1)
    #length = random.randint(1, min(3, rna.length - index))
    
    if rna.start_primer_len + rna.end_primer_len == 0:
        d = rna.to_dict()
        d['id'] = generate_new_id()
        return RNA.from_dict(d)
    index = random.randint(1, rna.start_primer_len + rna.end_primer_len)
    if index <= rna.start_primer_len:
        index -= 1
        length = random.randint(1, min(5, rna.start_primer_len - index))
    else:
        index = index - rna.start_primer_len - 1 + rna.end_primer_start
        length = random.randint(1, min(5, rna.length - index))

    return delete_nucleotides(rna, index, length)

def insertion(rna: RNA):
    length = random.randint(1, 3)
    index = random.randint(0, rna.length)
    return insert_nucleotides(rna, index, length)

def substitution(rna: RNA):
    length = random.randint(1, min(3, rna.length))
    index = random.randint(0, rna.length - length)
    return substitute_nucleotides(rna, index, length)

def build_crossover_sequence(a: RNA, b: RNA):
    alignment = align(a.sequence, b.sequence)
    sequence: List[str] = []
    block_sources: List[int] = []
    coords = np.array(alignment[1])
    sources = (a, b)
    for i in range(coords.shape[1] - 1):
        source = random.randint(0, 1)
        start = coords[source, i]
        end = coords[source, i + 1]
        sequence.append(sources[source].sequence[start:end])
        block_sources.append(source)
    return sequence, block_sources, coords

def get_offsets(sequence: List[str]):
    acc = 0
    offsets = []
    for part in sequence:
        offsets.append(acc)
        acc += len(part)
    return offsets

def find_primer_border_blocks(rna: RNA, coords: np.ndarray):
    """
    Find the alignment blocks inside which the start and end primer border indices are.
    """
    start_primer_end = -1
    end_primer_start = -1
    for i in range(len(coords) - 1):
        start = coords[i]
        end = coords[i + 1]
        if start_primer_end == -1 and rna.start_primer_end >= start and rna.start_primer_end <= end:
            start_primer_end = i
        if end_primer_start == -1 and rna.end_primer_start >= start and rna.end_primer_start <= end:
            end_primer_start = i
    return start_primer_end, end_primer_start

def find_primer_position(
    a_pos: int, b_pos: int, a_block: int, b_block: int, block_sources: List[int],
    coords: np.ndarray, offsets: List[int], start_primer: bool
):
    in_a = block_sources[a_block] == 0
    in_b = block_sources[b_block] == 1
    first_a = a_block < b_block
    if in_a and (not in_b or (first_a != start_primer)):
        return a_pos - int(coords[0, a_block]) + offsets[a_block]
    else:
        return b_pos - int(coords[1, b_block]) + offsets[b_block]

def find_primer_positions(a: RNA, b: RNA, block_sources: List[int], coords: np.ndarray, offsets: List[int]):
    a_blocks = find_primer_border_blocks(a, coords[0, :])
    b_blocks = find_primer_border_blocks(b, coords[1, :])
    start_primer_end = find_primer_position(a.start_primer_end, b.start_primer_end, a_blocks[0], b_blocks[0], block_sources, coords, offsets, True)
    end_primer_start = find_primer_position(a.end_primer_start, b.end_primer_start, a_blocks[1], b_blocks[1], block_sources, coords, offsets, False)
    if end_primer_start < start_primer_end:
        # a stupid solution but at this point the primer borders have already lost their meaning
        tmp = end_primer_start
        end_primer_start = start_primer_end
        start_primer_end = tmp
    return start_primer_end, end_primer_start

def crossover(a: RNA, b: RNA):
    sequence, block_sources, coords = build_crossover_sequence(a, b)
    offsets = get_offsets(sequence)
    start_primer_end, end_primer_start = find_primer_positions(a, b, block_sources, coords, offsets)
    sequence = ''.join(sequence)
    return RNA(
        generate_new_id(),
        sequence,
        start_primer_end,
        len(sequence) - end_primer_start,
        [a.id, b.id],
        'crossover'
    )

def choose_index(p: np.ndarray):
    cumulative = p.cumsum()
    num = random.random()
    i = 0
    while True:
        if cumulative[i] > num:
            return i
        i += 1

def generate_sample(population: List[RNA], index: int):
    mutation_num = choose_index(probs) if len(population) > 1 else choose_index(probs_without_crossover)
    if mutation_num == 3:
        other_index = random.randint(0, len(population) - 2)
        if other_index >= index:
            other_index += 1
        return crossover(population[index], population[other_index])
    return (deletion, insertion, substitution)[mutation_num](population[index])

def get_new_rna(population: List[RNA], min_rna_len: int, force_use_index: Optional[int] = None):
    for _ in range(10):
        index = force_use_index if force_use_index is not None else random.randint(0, len(population) - 1)
        rna = generate_sample(population, index)
        if rna.length < min_rna_len:
            report(f'rejecting too short rna:\n{repr(rna)}')
            return None
        elif sequence_db.has(rna.sequence):
            report(f'rejecting already explored rna: \n{repr(rna)}')
        else:
            sequence_db.add(rna.sequence)
            return rna
    report('too many rna collisions')
    return None

def generate_forced_mutations(population: List[RNA], forced_samples_per_rna: int, min_rna_len: int):
    new_population: List[RNA] = []
    for i in range(len(population)):
        for _ in range(forced_samples_per_rna):
            new_rna = get_new_rna(population, min_rna_len, i)
            if new_rna is not None:
                new_population.append(new_rna)
    return new_population

def generate_random_mutations(population: List[RNA], count: int, min_rna_len: int):
    new_population = []
    for _ in range(count):
        new_rna = get_new_rna(population, min_rna_len)
        if new_rna is not None:
            new_population.append(new_rna)
    return new_population

def generate_mutations(population: List[RNA], samples: int, state: State, min_rna_len: int):
    global last_rna_id
    assert(len(population) > 0)
    last_rna_id = state.last_rna_id
    samples_per_rna = samples // len(population)
    new_population = generate_forced_mutations(population, round(samples_per_rna / 3), min_rna_len)
    new_population += generate_random_mutations(population, samples - len(new_population), min_rna_len)
    state.last_rna_id = last_rna_id
    sequence_db.save()
    return new_population

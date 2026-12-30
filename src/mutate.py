from RNA import RNA
import random
import numpy as np
from reporting import report
from State import State
from needleman_wunsch import align
from typing import List, Optional
import sequence_db
from custom_types import Config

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

def dummy_copy_rna(rna: RNA):
    d = rna.to_dict()
    d['id'] = generate_new_id()
    return rna.from_dict(d)

def deletion(rna: RNA, protect_center: bool):
    if protect_center:
        if rna.start_primer_len + rna.end_primer_len == 0:
            return dummy_copy_rna(rna)
        index = random.randint(1, rna.start_primer_len + rna.end_primer_len)
        if index <= rna.start_primer_len:
            index -= 1
            length = random.randint(1, min(5, rna.start_primer_len - index))
        else:
            index = index - rna.start_primer_len - 1 + rna.end_primer_start
            length = random.randint(1, min(5, rna.length - index))
    else:
        index = random.randint(0, rna.length - 1)
        length = random.randint(1, min(5, rna.length - index))
    return delete_nucleotides(rna, index, length)

def insertion(rna: RNA, protect_center: bool):
    length = random.randint(1, 3)
    if protect_center:
        # the +1 and -1 make it possible to select an index both right before or right after the center piece
        index = random.randint(0, rna.start_primer_len + rna.end_primer_len + 1)
        if index > rna.start_primer_len:
            index += rna.center_len - 1
    else:
        index = random.randint(0, rna.length)
    return insert_nucleotides(rna, index, length)

def substitution(rna: RNA, protect_center: bool):
    if protect_center:
        if rna.start_primer_len + rna.end_primer_len == 0:
            return dummy_copy_rna(rna)
        index = random.randint(0, rna.start_primer_len + rna.end_primer_len - 1)
        if index < rna.start_primer_len:
            length = random.randint(1, min(3, rna.start_primer_len - index))
        else:
            index += rna.center_len
            length = random.randint(1, min(3, rna.length - index))
    else:
        length = random.randint(1, min(3, rna.length))
        index = random.randint(0, rna.length - length)
    return substitute_nucleotides(rna, index, length)

def build_crossover_sequence(a: str, b: str):
    # Using Biopython's implementation of Needleman-Wunsch would kill the performance once the sequences start to diverge.
    # This probably happens because it finds all the alignments that produce the best score
    # and creates an object for each of those alignments.
    alignment = align(a, b)
    sequence: List[str] = []
    coords = np.array(alignment[1])
    sources = (a, b)
    for i in range(coords.shape[1] - 1):
        source = random.randint(0, 1)
        start = coords[source, i]
        end = coords[source, i + 1]
        sequence.append(sources[source][start:end])
    return ''.join(sequence)

def crossover(a: RNA, b: RNA):
    start_primer = build_crossover_sequence(a.start_primer, b.start_primer)
    center = build_crossover_sequence(a.center, b.center)
    end_primer = build_crossover_sequence(a.end_primer, b.end_primer)
    return RNA(
        generate_new_id(),
        start_primer + center + end_primer,
        len(start_primer),
        len(end_primer),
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

def generate_sample(population: List[RNA], index: int, probs: np.ndarray, probs_without_crossover: np.ndarray, protect_center: bool):
    mutation_num = choose_index(probs) if len(population) > 1 else choose_index(probs_without_crossover)
    if mutation_num == 3:
        other_index = random.randint(0, len(population) - 2)
        if other_index >= index:
            other_index += 1
        return crossover(population[index], population[other_index])
    return (deletion, insertion, substitution)[mutation_num](population[index], protect_center)

def get_new_rna(
    population: List[RNA], min_rna_len: int, protect_center: bool, use_sequence_db: bool,
    probs: np.ndarray, probs_without_crossover: np.ndarray, force_use_index: Optional[int] = None
):
    for _ in range(10):
        index = force_use_index if force_use_index is not None else random.randint(0, len(population) - 1)
        rna = generate_sample(population, index, probs, probs_without_crossover, protect_center)
        if rna.length < min_rna_len:
            report(f'rejecting too short rna:\n{repr(rna)}')
            return None
        elif use_sequence_db:
            if sequence_db.has(rna.sequence):
                report(f'rejecting already explored rna: \n{repr(rna)}')
                continue
            else:
                sequence_db.add(rna.sequence)
        return rna
    report('too many rna collisions')
    return None

def generate_forced_mutations(
    population: List[RNA], forced_samples_per_rna: int, min_rna_len: int, protect_center: bool,
    use_sequence_db: bool, probs: np.ndarray, probs_without_crossover: np.ndarray
):
    new_population: List[RNA] = []
    for i in range(len(population)):
        for _ in range(forced_samples_per_rna):
            new_rna = get_new_rna(population, min_rna_len, protect_center, use_sequence_db, probs, probs_without_crossover, i)
            if new_rna is not None:
                new_population.append(new_rna)
    return new_population

def generate_random_mutations(
    population: List[RNA], count: int, min_rna_len: int, protect_center: bool,
    use_sequence_db: bool, probs: np.ndarray, probs_without_crossover: np.ndarray
):
    new_population = []
    for _ in range(count):
        new_rna = get_new_rna(population, min_rna_len, protect_center, use_sequence_db, probs, probs_without_crossover)
        if new_rna is not None:
            new_population.append(new_rna)
    return new_population

def generate_mutations(population: List[RNA], samples: int, state: State, config: Config):
    global last_rna_id
    assert(len(population) > 0)
    last_rna_id = state.last_rna_id
    samples_per_rna = samples // len(population)
    probs = np.array([config['deletion_prob'], config['insertion_prob'], config['substitution_prob'], config['crossover_prob']])
    probs_without_crossover = np.array([config['deletion_prob'], config['insertion_prob'], config['substitution_prob']])
    probs_without_crossover /= probs_without_crossover.sum()
    new_population = generate_forced_mutations(
        population, round(samples_per_rna / 3), config['min_rna_len'], config['protect_center'], config['use_sequence_db'], probs, probs_without_crossover
    )
    new_population += generate_random_mutations(
        population, samples - len(new_population), config['min_rna_len'], config['protect_center'], config['use_sequence_db'], probs, probs_without_crossover
    )
    state.last_rna_id = last_rna_id
    if config['use_sequence_db']:
        sequence_db.save()
    return new_population

import os
from RNA import RNA
from State import State
from custom_types import Config
import binding_prediction as coral
import binding_affinity_prediction as copra
from scoring import score_population, get_binding_score, get_total_score
from stopwatch import Stopwatch
import math
from mutate import generate_mutations
import time
from typing import Dict, List

def binding_results_to_nested_dicts(results: Dict[str, float]):
    out: Dict[str, Dict[str, float]] = dict()
    for key, value in results.items():
        rna_id, prot_id = key.split('_')
        if rna_id not in out:
            out[rna_id] = dict()
        out[rna_id][prot_id] = value
    return out

def archive_population(file: str, population: List[RNA]):
    with open(file, 'w') as f:
        f.write('\n'.join(r.to_json() for r in population))

def select_fittest(population: List[RNA], count: int):
    if count >= len(population):
        print('keeping the entire population')
        return population
    count_by_binding = math.ceil(count / 5)
    population = sorted(population, key=get_binding_score, reverse=True)
    new_population = set(population[0:count_by_binding])
    population.sort(key=get_total_score)
    while len(new_population) < count:
        new_population.add(population.pop())
    return list(new_population)

def score_and_mutate(state: State, config: Config):
    stopwatch = Stopwatch()

    stopwatch.start('reading binding predictions')
    if config['use_copra']:
        results = copra.read_copra_results(copra.get_output_csv_location(config))
    else:
        results = coral.read_coral_results(coral.get_output_csv_location(config))
    results = binding_results_to_nested_dicts(results)
    stopwatch.stop()

    stopwatch.start('scoring population')
    score_population(state.population, state.targets, state.antitargets, results)
    stopwatch.stop()

    stopwatch.start('archiving population')
    archive_file = f'{config["archive_dir"]}/generation_{state.generation}_{math.floor(time.time())}.jsonl'
    archive_population(archive_file, state.population)
    stopwatch.stop()

    stopwatch.start('selecting fittest')
    fittest = select_fittest(state.population, config['fittest_count'])
    stopwatch.stop()

    stopwatch.start('generating new mutations')
    new_population = fittest + generate_mutations(fittest, config['population_size'], state, config['min_rna_len'])
    stopwatch.stop()
    state.population = new_population

    stopwatch.start('removing binding prediction output csv')
    if config['use_copra']:
        os.remove(copra.get_output_csv_location(config))
    else:
        os.remove(coral.get_output_csv_location(config))
    stopwatch.stop()

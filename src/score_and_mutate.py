import sys
import os
from RNA import RNA
from main import load_state, save_state, load_config
from binding_affinity_prediction import read_copra_results, get_output_csv_location
from scoring import score_population, get_binding_score, get_total_score
from stopwatch import Stopwatch
import math
from mutate import generate_mutations
import time
from reporting import set_report_file

def copra_results_to_nested_dicts(results: dict[str, float]):
    out: dict[str, dict[str, float]] = dict()
    for key, value in results.items():
        rna_id, prot_id = key.split('_')
        if rna_id not in out:
            out[rna_id] = dict()
        out[rna_id][prot_id] = value
    return out

def archive_population(file: str, population: list[RNA]):
    with open(file, 'w') as f:
        f.write('\n'.join(r.to_json() for r in population))

def select_fittest(population: list[RNA], count: int):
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

def main(args: list[str]):
    stopwatch = Stopwatch()
    config = load_config()
    state = load_state()

    set_report_file(state.report_file)

    stopwatch.start('reading CoPRA predictions')
    results = read_copra_results(f'{config["tmp_dir"]}/copra_output.csv')
    results = copra_results_to_nested_dicts(results)
    stopwatch.stop()

    stopwatch.start('scoring population')
    score_population(state.population, state.targets, state.antitargets, results)
    stopwatch.stop()

    stopwatch.start('archiving population')
    archive_file = f'{config["archive_dir"]}/generation_{state.generation}_{math.floor(time.time())}.txt'
    archive_population(archive_file, state.population)
    stopwatch.stop()

    stopwatch.start('selecting fittest')
    fittest = select_fittest(state.population, config['fittest_count'])
    stopwatch.stop()

    stopwatch.start('generating new mutations')
    new_population = fittest + generate_mutations(fittest, config['population_size'], state, config['min_rna_len'])
    stopwatch.stop()
    state.population = new_population

    stopwatch.start('removing CoPRA output csv')
    os.remove(get_output_csv_location(config))
    stopwatch.stop()

    save_state(state)

if __name__ == '__main__':
    main(sys.argv)

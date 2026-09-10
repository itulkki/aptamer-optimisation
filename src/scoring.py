import numpy as np
from RNA import RNA, SequenceScore
from Protein import Protein
from reporting import report

def build_results_matrix(population: list[RNA], targets: list[Protein], binding_results: dict[str, dict[str, float]]):
    n = len(population)
    m = len(targets)
    results: np.ndarray = np.zeros((n, m), dtype=np.float64)
    for i in range(n):
        rna_id = population[i].id
        if rna_id not in binding_results:
            report(f'missing binding predictions for rna {rna_id}')
            continue
        rna_results = binding_results[rna_id]
        for j in range(m):
            prot_id = targets[j].id
            if prot_id not in rna_results:
                report(f'missing binding prediction for rna {rna_id} and protein {prot_id}')
                continue
            results[i, j] = rna_results[prot_id]
    return results

def calc_similarity_matrix(population: list[str]):
    """
    Returns a similarity matrix where the values are 64 bit floats in range [0, 1].
    1 means that the sequences are identical and 0 means no similarity.
    Values on the diagonal are 0.
    """
    from Bio import Align
    aligner = Align.PairwiseAligner(mode='global')
    size = len(population)
    matrix: np.ndarray = np.zeros((size, size), dtype=np.float64)
    for i in range(0, size):
        for j in range(i + 1, size):
            score = aligner.score(population[i], population[j]) / max(len(population[i]), len(population[j]))
            matrix[i, j] = score
            matrix[j, i] = score
    return matrix

def score_target_binding(population: list[RNA], targets: list[Protein], binding_results: dict[str, dict[str, float]]) -> np.ndarray:
    results = build_results_matrix(population, targets, binding_results)
    scores = (results.min(axis=1) * (-1) - 5) * 0.125
    return scores

def score_antitarget_binding(population: list[RNA], antitargets: list[Protein], binding_results: dict[str, dict[str, float]]) -> np.ndarray:
    results = build_results_matrix(population, antitargets, binding_results)
    scores = 1 - (results.mean(axis=1) + 5) * 0.125
    return scores

def score_similarity(population: list[RNA]) -> np.ndarray:
    similarity_matrix = calc_similarity_matrix([r.sequence for r in population])
    scores = similarity_matrix.sum(axis=1) * (1 / similarity_matrix.shape[0] - 1)
    return scores

def score_length(population: list[RNA]):
    scores: np.ndarray = np.array([len(r) for r in population], dtype=np.float64)
    scores = 20 / scores.clip(min=20)
    return scores

def score_population(population: list[RNA], targets: list[Protein], antitargets: list[Protein], binding_results: dict[str, dict[str, float]]):
    target_binding_scores = score_target_binding(population, targets, binding_results).tolist()
    antitarget_binding_scores = score_antitarget_binding(population, antitargets, binding_results).tolist()
    similarity_scores = score_similarity(population).tolist()
    length_scores = score_length(population).tolist()
    for i, rna in enumerate(population):
        rna.scores = SequenceScore(
            target_binding_scores[i],
            antitarget_binding_scores[i],
            similarity_scores[i],
            length_scores[i]
        )

def get_binding_score(rna: RNA):
    return 0.5 * rna.scores.targete_binding_score + 0.5 * rna.scores.antitarget_binding_score

def get_total_score(rna: RNA):
    return 0.5 * get_binding_score(rna) + 0.3 * rna.scores.similarity_score + 0.2 * rna.scores.length_score

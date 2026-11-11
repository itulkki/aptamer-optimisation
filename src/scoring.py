import numpy as np
from RNA import RNA, SequenceScore
from Protein import Protein
from reporting import report
from typing import List, Dict
from custom_types import Config

def build_results_matrix(population: List[RNA], targets: List[Protein], binding_results: Dict[str, Dict[str, float]]):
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

def calc_similarity_matrix(population: List[str]):
    """
    Returns a similarity matrix where the values are 64 bit floats in range [0, 1].
    1 means that the sequences are identical and 0 means no similarity.
    Values on the diagonal are 0.
    """
    from needleman_wunsch import align
    size = len(population)
    matrix: np.ndarray = np.zeros((size, size), dtype=np.float64)
    for i in range(0, size):
        for j in range(i + 1, size):
            score = align(population[i], population[j])[0]
            score /= max(len(population[i]), len(population[j])) * (-2)
            score += 0.5
            matrix[i, j] = score
            matrix[j, i] = score
    return matrix

def calc_binding_region_rmsd_wrt_ref(ref_rna: RNA, ref_pdb: str, population: List[RNA], pdbs: List[str]):
    from Bio.PDB import PDBParser, Superimposer
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Atom import Atom

    assert(len(population) == len(pdbs))
    count = len(population)

    def select_binding_region(rna: RNA, chain: Chain):
        out: List[Atom] = []
        for i, res in enumerate(chain.get_residues()):
            if i >= rna.start_primer_end and i < rna.end_primer_start:
                out.append(res["C4'"])
        return out

    parser = PDBParser()
    superimposer = Superimposer()
    ref_chain = parser.get_structure(ref_rna.id, ref_pdb).get_chains().__next__()
    ref_atoms = select_binding_region(ref_rna, ref_chain)
    outputs = np.zeros(count, dtype=np.float64)
    for i in range(count):
        chain = parser.get_structure(population[i].id, pdbs[i]).get_chains().__next__()
        atoms = select_binding_region(population[i], chain)
        superimposer.set_atoms(ref_atoms, atoms)
        outputs[i] = superimposer.rms
    return outputs

def score_structure_similarity(ref_rna: RNA, ref_pdb: str, population: List[RNA], pdbs: List[str]):
    results = calc_binding_region_rmsd_wrt_ref(ref_rna, ref_pdb, population, pdbs)
    scores = 1 / (1 + np.exp(results - 5))
    return scores

def score_target_binding(population: List[RNA], targets: List[Protein], binding_results: Dict[str, Dict[str, float]]) -> np.ndarray:
    results = build_results_matrix(population, targets, binding_results)
    scores = results.max(axis=1)
    return scores

def score_antitarget_binding(population: List[RNA], antitargets: List[Protein], binding_results: Dict[str, Dict[str, float]]) -> np.ndarray:
    results = build_results_matrix(population, antitargets, binding_results)
    scores = 1 - results.mean(axis=1)
    return scores

def score_similarity(population: List[RNA]) -> np.ndarray:
    if len(population) == 1:
        return np.array([0.5], dtype=np.float64)
    similarity_matrix = calc_similarity_matrix([r.sequence for r in population])
    scores = similarity_matrix.sum(axis=1) * (1 / (similarity_matrix.shape[0] - 1))
    return scores

def score_length(population: List[RNA]):
    scores: np.ndarray = np.array([len(r) for r in population], dtype=np.float64)
    scores = 40 / scores.clip(min=40)
    return scores

def score_population(population: List[RNA], targets: List[Protein], antitargets: List[Protein], binding_results: Dict[str, Dict[str, float]]):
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

def score_population_w_structure_similarity(population: List[RNA], ref_rna: RNA, ref_pdb: str, config: Config):
    pdbs = [f'{config["tmp_dir"]}/pdb/{r.id}.pdb' for r in population]
    structure_similarity_scores = score_structure_similarity(ref_rna, ref_pdb, population, pdbs).tolist()
    similarity_scores = score_similarity(population).tolist()
    length_scores = score_length(population).tolist()
    for i, rna in enumerate(population):
        rna.scores = SequenceScore(
            structure_similarity_scores[i],
            structure_similarity_scores[i],
            similarity_scores[i],
            length_scores[i]
        )

def get_binding_score(rna: RNA):
    return 0.5 * rna.scores.target_binding_score + 0.5 * rna.scores.antitarget_binding_score

def get_total_score(rna: RNA):
    return 0.5 * get_binding_score(rna) + 0.4 * rna.scores.similarity_score + 0.1 * rna.scores.length_score

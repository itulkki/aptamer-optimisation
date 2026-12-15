from typing import List
from RNA import RNA
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.Chain import Chain
from Bio.PDB.Atom import Atom

parser = PDBParser()
superimposer = Superimposer()

def select_binding_region(chain: Chain, start: int, end: int):
    out: List[Atom] = []
    for i, res in enumerate(chain.get_residues()):
        if i >= start and i < end:
            out.append(res["C4'"])
    return out

def calc_binding_region_rmsd_wrt_ref(ref_rna: RNA, ref_pdb: str, population: List[RNA], pdbs: List[str]):
    """
    Does the superimposing and calculates the RMSD only over the center piece of the sequences.
    The center pieces must have equal lengths.
    """
    assert(len(population) == len(pdbs))
    count = len(population)
    ref_chain = parser.get_structure(ref_rna.id, ref_pdb).get_chains().__next__()
    ref_atoms = select_binding_region(ref_chain, ref_rna.start_primer_end, ref_rna.end_primer_start)
    outputs = np.zeros(count, dtype=np.float64)
    for i in range(count):
        rna = population[i]
        chain = parser.get_structure(rna.id, pdbs[i]).get_chains().__next__()
        atoms = select_binding_region(chain, rna.start_primer_end, rna.end_primer_start)
        superimposer.set_atoms(ref_atoms, atoms)
        outputs[i] = superimposer.rms
    return outputs

def calc_max_sequence_rmsd_wrt_ref(ref_rna: RNA, ref_pdb: str, population: List[RNA], pdbs: List[str]):
    """
    Does the superimposing and calculates the RMSD over a maximally long sub-sequence,
    after aligning the center pieces.
    The sub-sequences have equal lengths, but they don't have to match otherwise.
    The center pieces must have equal lengths.
    """
    assert(len(population) == len(pdbs))
    count = len(population)    
    ref_chain = parser.get_structure(ref_rna.id, ref_pdb).get_chains().__next__()
    outputs = np.zeros(count, dtype=np.float64)
    for i in range(count):
        rna = population[i]
        common_start_len = min(rna.start_primer_len, ref_rna.start_primer_len)
        common_end_len = min(rna.end_primer_len, ref_rna.end_primer_len)
        ref_atoms = select_binding_region(ref_chain, ref_rna.start_primer_end - common_start_len, ref_rna.end_primer_start + common_end_len)
        chain = parser.get_structure(rna.id, pdbs[i]).get_chains().__next__()
        atoms = select_binding_region(chain, rna.start_primer_end - common_start_len, rna.end_primer_start + common_end_len)
        superimposer.set_atoms(ref_atoms, atoms)
        outputs[i] = superimposer.rms
    return outputs

try:
    from typing import TypedDict, Literal
    Config = TypedDict('Config', {
        'num_gpus': int,
        'tmp_dir': str,
        'msa_dir': str,
        'archive_dir': str,
        'boltz_container': str,
        'copra_container': str,
        'biopython_container': str,
        'coral_container': str,
        'copra_weights_path': str,
        'singularity_bind_path': str,
        'fittest_count': int,
        'population_size': int,
        'min_rna_len': int,
        'mode': Literal['copra', 'coral', 'structure'],
        'max_generations': int | None,
        'max_runtime_seconds': int | None,
        'pass_fittest': bool,
        'deletion_prob': float,
        'insertion_prob': float,
        'substitution_prob': float,
        'crossover_prob': float,
        'protect_center': bool,
        'use_sequence_db': bool
    })
except:
    from typing import Dict
    Config = Dict

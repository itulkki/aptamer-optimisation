try:
    from typing import TypedDict
    Config = TypedDict('Config', {
        'num_gpus': int,
        'tmp_dir': str,
        'msa_dir': str,
        'boltz_container': str,
        'copra_container': str,
        'singularity_bind_path': str
    })
except:
    from typing import Dict
    Config = Dict

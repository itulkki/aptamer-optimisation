# Aptamer optimisation

This project provides a framework for optimising aptamers via a genetic algorithm.
The algorithm tries to find aptamers that are short and have specific target proteins to which they bind.

The optimisation process consists of three steps that are repeated:

1. score all aptamers in the current population

2. select the aptamers with the highest scores to be the parents of the next population

3. apply random mutations to the parents to generate a new population and return to step 1

The project has been designed to be run on one full LUMI GPU node, but it can be run with fewer resources.
Multi-node setups are not supported.
Porting the project to another HPC system may require recontainerizing the dependencies.

NOTE: if the project is ported to another HPC system, the `tmp/` directory (at least) should be placed on a compute node's local storage device.
This reduces the load on the shared file system and may also increase the performance.
LUMI does not have such storage on the compute nodes.

# Modes

The project supports three different modes for optimizing the aptamers: Structure, Coral, and CoPRA.
These modes differ from each other in how the aptamers are scored, or more specifically, how their binding behaviour is estimated.

## Structure mode

The aptamers are scored based on their similarity to a reference sequence.
The assumption is that RNA sequences with similar 3D structures bind the same proteins.
The 3D structure of a new aptamer is predicted with Boltz-2 (Passaro et al., 2025)
and the predicted structure is then superimposed on the structure of the reference sequence.
The superimposing is done using only the center pieces of the sequences, which exclude the start and end primers.
The score given to each aptamer is based on the RMSD calculated between the superimposed center pieces.

## Coral mode

The aptamers are scored based on how Coral (Catalano et al., 2026) predicts they would bind to target and antitarget proteins.
The aptamer and protein sequences are directly given to Coral, which predicts their interaction probability.

## CoPRA mode

The aptamers are scored based on how CoPRA (Han et al., 2024) predicts they would bind to target and antitarget proteins.
The 3D structure of each aptamer-protein complex is first predicted with Boltz-2 (Passaro et al., 2025).
The Boltz-2 predictions are then used as input for CoPRA, which predicts the Gibbs free energy change of the binding reaction.

# Installing on LUMI

1. Clone the repository

    ```bash
    git clone https://github.com/itulkki/aptamer-optimisation.git
    cd aptamer-optimisation
    ```

2. Compile the Needleman-Wunsch implementation

    ```bash
    make
    ```

3. Pull the Boltz-2 container (Structure and CoPRA modes)

    ```bash
    ./boltz-2_env/pull_image.sh
    ```

4. Build the Biopython container (Structure mode)

    ```bash
    ./biopython_env/build.sh
    ```

5. Build CoPRA container (CoPRA mode)

    ```bash
    ./copra_env/build.sh
    ```

6. Build Coral container (Coral mode)

    ```bash
    ./coral_env/build.sh
    ```

# Configuration

1. Write config.json

    You can use the `lumi-config-example.json` as a template.
    ```bash
    cp lumi-config-example.json config.json
    nano config.json
    ```

2. Write `data/rna_sequences.jsonl`

    This file specifies the initial RNA population. Each line in the file is a JSON object representing one RNA sequence.

3. Write `data/reference_rna.json` and add `data/reference_rna.pdb` (Structure mode)

    In Structure mode, `data/reference_rna.json` specifies the RNA sequence against which the new mutated sequences are evaluated.
    The RNA is given in the same JSON format as the sequences in `data/rna_sequences.jsonl`.
    The entire JSON object must be contained on a single line because `data/reference_rna.json`
    is parsed with the same function as `data/rna_sequences.jsonl`.
    `data/reference_rna.pdb` should contain the 3D structure of the same reference sequence in PDB format.

4. Write `data/target_sequences.txt` and `data/antitarget_sequences.txt` (CoPRA and Coral modes)

    `data/target_sequences.txt` lists the proteins to which the aptamer is supposed to bind,
    and `data/antitarget_sequences.txt` lists the proteins to which it is not supposed to bind.
    In both files, one line corresponds to one protein. Each line contains a string ID for the protein and the amino acid sequence of the protein.
    These two are separated with a single space.

## config.json

- `num_gpus` (string): number of GPUs to use

- `tmp_dir` (string): path to the directory where all temporary files will be stored
    
- `msa_dir` (string): path to the directory containing MSA files (CoPRA mode only)
    
- `archive_dir` (string): path to the directory where the results will be archived
    
- `boltz_container` (string): path to the Boltz-2 container (CoPRA and Structure modes only)
    
- `copra_container` (string): path to the CoPRA container (CoPRA mode only)
    
- `biopython_container` (string): path to the Biopython container (Structure mode only)
    
- `coral_container` (string): path to the Coral container (Coral mode only)
    
- `copra_weights_path` (string): path to the directory where CoPRA weights are stored
    
- `singularity_bind_path` (string): the only point that will be mounted to the containers, this should contain `tmp_dir`, `msa_dir`, `archive_dir`, and `copra_weights_path`
    
- `fittest_count` (int): the number of aptamert that will be selected to be the parents of the next generation
    
- `population_size` (int): maximum number of aptamers that will be generated for the new generation
    
- `min_rna_len` (int): minimum length allowed for the aptamers
    
- `mode` (string): structure, coral, or copra
    
- `max_generations` (int | null): null or the maximum number of generations that can be generated before exiting
    
- `max_runtime_seconds` (int | float | null): null or a time limit that the program shoud try not to exceed.
    
- `pass_fittest` (boolean): pass the fittest (the parents) to the next generation, the total size of the population will then be `population_size` + `fittest_count` and the aptamers from the previous generation will be rescored.
    
- `deletion_prob` (float): the probability of a deletion mutation
    
- `insertion_prob` (float): the probability of a insetion mutation
    
- `substitution_prob` (float): the probability of a substitution mutation
    
- `crossover_prob` (float): the probability of a crossover mutation
    
- `protect_center` (boolean): apply the mutations only to the primer regions and keep the center piece constant

- `use_sequence_db` (boolean): use sequence data base to prevent the same RNA sequence from being explored repeatedly

The sum of `deletion_prob`, `insertion_prob`, `substitution_prob`, and `crossover_prob` must be 1.

## JSON format for RNA

In JSON format, RNAs are represented as JSON objects with the following properties:

- `id` (str): identifier that is unique for each RNA in the program memory (RNA's hash is based solely on the id)

- `sequence` (str): the sequence of the RNA

- `start_primer_len` (int): length of the start primer

- `end_primer_len` (int): lenght of the end primer

- `parents` (string[]): list of parents from which the RNA was derived (can be empty)

- `mutation` (string): mutation that generated the RNA from its parents (deletion, insertion, substitution, or crossover)

- `scores` ({targete_binding_score: float, antitarget_binding_score: float, similarity_score: float, length_score: float} | null): an object (dictionary in Python) that represents a SequenceScore instance or null if the RNA hasn't been scored yet.

# Running on LUMI

After following the installation and configuration instructions, submit a new job to Slurm queue from a LUMI login node:
```bash
sbatch lumi-run.sh
```
Slurm will launch the process once the requested resources are available.
After a clean exit, the process can be continued in another Slurm task by submitting a new Slurm job with the same command.

# Scoring

Each RNA is assigned four scores: target binding score, antitarget binding score, similarity score, and length score.
All these scores are floats, preferably between 0 and 1, and they are stored inside a SequenceScore object (defined in `src/RNA.py`).
Higher scores are alway better than lower scores.

## target binding score and antitarget binding score

In Coral and Copra modes, the target binding score tells how well the RNA binds to the target protein it binds the best.
The target binding score is taken as a maximum over the target proteins.
Hence, the highest scores can be achieved by binding well to only one of the targets.

The antitarget binding score tells how well the RNA avoids binding the antitarget proteins on average.
The antitarge binding score is calculated as an average over the antitarget proteins.
Therefore, the score can be high even if the RNA binds to some of the antitargets.

NOTE: in CoPRA mode, the target binding score and the antitarget binding score can take values outside the [0, 1] interval!

In Structure mode, the target binding score and the antitarget binding score are both assigned a score that describes
how well the predicted 3D structure of the RNA matches the 3D structure of the reference RNA.
The same value is assigned both to target binding score and to antitarget binding score,
so there is no difference between these two in the Structure mode.

## similarity score

The purpose of the similarity score is to encourage diversity and prevent the population from collapsing into one solution.
If the population is sufficiently diverse, the corssover mutation works better and may help the population to escape known local optima.
The similarity score of an RNA is based on the average Needleman-Wunsch alignment score with every other RNA in the population.

## length score

Lenght score is inversely proportional to the lenght of the RNA.
The maximum value (1) of the length score is reached at 40 nucleotides and it stays constant after that.

# Files and directories written during execution

## archive directory

The location of this directory is defined by `archive_dir` in `config.json`.
The archive directory is where all the results will be saved.
On each generation, all structure and interaction predictions are saved here as well as jsonl file containing the entire scored population.

## `data/sequence_db.txt`

Collection of RNA sequences that have already been explored.
This file is used only if `use_sequence_db` in `config.json` is set to `true`.
Each line in the file corresponds to one sequence.
The sequences are not stored in any particular order.

## `state.json`

Stores the program state.
The state is mainly kept in memory in the main program loop.
However, the `state.json` is used to communicate the state with some steps that run in their own containers.
This file (together with `tmp/`) also allows a new process to continue where the previous one left after a clean exit.
To start a new optimisation process without continuing the previous one, remove this file as well as the contents of the `tmp/` directory.

If the program crashes, the state may need to be manually modified.
The previously archived data may help to restore the last valid state.
Again, the `tmp/` directory should also be modified accordingly.

## `tmp/`

The location of this directory is defined by `tmp_dir` in `config.json`.
This is where all intermediate input and output files of different steps are written.
When cleaning the `tmp/` directory, it is recommended not to delete Boltz cache directory.

## report files

The name of the report file is determined in the beginning of to process and stored in the state after that.
The report describes what happens during the process.
Everything written to the report is also written to the standard output stream.

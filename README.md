# How Conserved Is the Same Gene Across Species?

Justine Afaga — ICS 691G: Computational Genomics, University of Hawaiʻi at Mānoa (Fall 2026)

## About my project

I originally got the idea for this project from thinking about ancestry trees and how genetic information is passed down over generations. I wanted to see how similar the same gene could be in different species. An ancestry tree and a sequence alignment are not the same thing, but this question gave me a way to apply what we learned in class to real DNA sequences.

I implemented the Smith–Waterman local alignment algorithm in Python from scratch. My hypothesis was that human BRCA1 and TP53 would have higher alignment scores and percent identity with chimpanzee than with cat or mouse under the same scoring rules. I also look at coverage because a short matching region alone can be misleading.

## The species and genes I used

| Human | Chimpanzee | Cat | Mouse |
| :---: | :---: | :---: | :---: |
| Reference DNA | <img src="https://upload.wikimedia.org/wikipedia/commons/6/68/A_chimpanzee_%28Pan_troglodytes%29.jpg" width="130" alt="Chimpanzee"> | <img src="https://upload.wikimedia.org/wikipedia/commons/0/02/Domestic_Cat.jpg" width="130" alt="Domestic cat"> | <img src="https://upload.wikimedia.org/wikipedia/commons/a/ab/House_mouse.jpg" width="130" alt="House mouse"> |
| *Homo sapiens* | *Pan troglodytes* | *Felis catus* | *Mus musculus* |
| Reference | Closely related comparison | Other mammalian comparison | Other mammalian comparison |

*Species photos are illustrative, not photographs of the individuals sequenced: [chimpanzee — Vasil Vyagov, public domain](https://commons.wikimedia.org/wiki/File:A_chimpanzee_(Pan_troglodytes).jpg); [cat — Halved sandwich, public domain](https://commons.wikimedia.org/wiki/File:Domestic_Cat.jpg); [mouse — NIH, public domain](https://commons.wikimedia.org/wiki/File:House_mouse.jpg).*

I chose BRCA1 because of its role in DNA repair and added TP53, another important tumor suppressor, to see whether the same pattern appeared in a second gene. BRCA2 is also available in the terminal demo, but it is not part of the full-length final experiment.

The data come from public [NCBI](https://www.ncbi.nlm.nih.gov/) coding sequence records, not from animals I collected samples from. The final biological dataset contains eight coding sequences and 26,997 nucleotides. The exact transcript accessions, lengths and checksums are in the [BRCA1 manifest](data/manifest.json) and [TP53 manifest](data/TP53/manifest.json). The [BRCA2 manifest](data/BRCA2/manifest.json) documents the extra demo dataset.

## How the experiment works

1. Read the human and target coding DNA sequences from FASTA files.
2. Fill the Smith–Waterman scoring matrix (match +2, mismatch −1, gap −2).
3. Trace back from the highest-scoring cell to recover the local alignment.
4. Record the alignment score, identity, coverage, matches, mismatches and gaps.
5. Shuffle the target bases while keeping their composition the same, then compare the original and shuffled scores.

The algorithm takes O(mn) time and O(mn) space for sequences of lengths m and n because my implementation stores the scoring and traceback matrices. I used compact arrays to reduce memory usage. See [alignment.py](alignment.py) and the [methods notes](docs/METHODS.md) for details.

## Quick start

Python 3.10 or newer is recommended. The basic demo uses the Python standard library and the bundled data, so there is no need to download new sequences first.

```bash
git clone https://github.com/Jafaga/brca1-conservation.git
cd brca1-conservation
python3 demo.py --query TTACGTAA --target GGACGTCC
python3 demo.py --species chimpanzee
python3 demo.py --species cat
python3 demo.py --species mouse
```

The toy example should find ACGT with a score of 8. The species demos use short windows so they can run during a presentation.

## From my checkpoint to the final experiment

I started with three 600-base BRCA1 windows. Based on feedback, I moved away from counting local matches and focused on scores, percent identity and coverage. For the final report, I used complete BRCA1 and TP53 coding sequences, five shuffled controls per comparison, and repeated performance tests.

Here is a figure from my original BRCA1 checkpoint:

![Preliminary BRCA1 conservation across the selected mammals](results/conservation.png)

![Checkpoint runtime and memory benchmark](results/benchmark.png)

The second figure shows the preliminary runtime and memory measurements. For the final report I extended this to full-length alignments and actual KOA scaling tests.

The final experiment supported my hypothesis for both genes. Chimpanzee had the highest identity and alignment score among the comparisons. The final paper discusses the detailed findings and limitations.

## Running on KOA

I ran the final benchmark on the university's KOA HPC cluster using Slurm. The job completed successfully in 55 minutes and 25 seconds with eight allocated CPUs. It included 17 experimental runs, with tests at different sequence lengths and worker counts. The report includes the measured runtime-versus-length and parallel speedup graphs; the eight-worker median speedup was approximately 6.06× over one worker.

To reproduce it, transfer this repository to KOA, activate the appropriate Python environment and run:

```bash
sbatch koa_benchmark.sh
squeue -u "$USER"
```

Use your own course account/partition settings if needed. If Git is unavailable on KOA, clone on your local computer and transfer the project with SCP. Results are written to runs/. The original workspace benchmarks in this repository are separate from the KOA experiment; they should not be presented as cluster timings.

The full-length experiment can also be run locally (it takes substantially longer than the demo):

```bash
python3 final_experiment.py --workers 8 --output runs/final-full
```

BRCA2 exceeds the full traceback memory cap for the selected sequences; for a prefix-only comparison use:

```bash
python3 final_experiment.py --genes BRCA2 --limit 6000 --output runs/brca2-prefix
```

## Project files

| File or folder | Purpose |
| --- | --- |
| [alignment.py](alignment.py) | My Smith–Waterman implementation |
| [demo.py](demo.py) | Short terminal examples |
| [prepare_data.py](prepare_data.py) | Prepare NCBI sequence data |
| [data/](data/) | Bundled FASTA files and source manifests |
| [final_experiment.py](final_experiment.py) | Full CDS and shuffled comparisons |
| [koa_benchmark.sh](koa_benchmark.sh) | Slurm benchmark script |
| [validate_final.py](validate_final.py) | Independent validation checks |
| [results/](results/) | Earlier measured outputs and figures |
| [docs/METHODS.md](docs/METHODS.md) | Technical notes and references |

To check the implementation, run `python3 validate_final.py`. Earlier validation recorded 506 small-input score and traceback checks and 36 full-length traceback checks. See the [validation record](results/final-workspace/validation.json).

## What I learned

This project helped me understand why dynamic programming is useful in computational genomics and why sequence length matters so much for runtime. Parallel workers help with independent alignments, but the underlying per-pair algorithm is still quadratic. The completed benchmark did not reach the original goal of one million alignments; repeated matrix-cell updates are not the same as independent sequence comparisons.

I also learned that sequence similarity is not the same thing as reconstructing an evolutionary tree. A future extension could calculate distances for all species pairs and apply the phylogenetic methods we covered in class.

## Set up on your Mac

Open **Terminal** or **Terminal → New Terminal** in VS Code. Run commands from the project folder. If you already have a clone, open that folder and run `git pull --ff-only origin main`. For a new copy, run:

```bash
git clone https://github.com/Jafaga/brca1-conservation.git
cd brca1-conservation
```

Use Python 3.10 or newer. You can reuse the virtual environment you already set up, or create one with `python3 -m venv .venv`. Activate it before running the demo.

```bash
source .venv/bin/activate
python --version
```

The terminal alignment and summaries use the Python standard library. Create the environment first with `python3 -m venv .venv` if needed. For optional PNG/PDF plots or the validation tests, install dependencies with `python -m pip install -r requirements.txt`.

## Download official NCBI files

Install the [NCBI Datasets command-line tool](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/) if needed. Each command below downloads one gene's ortholog package with coding DNA sequences.

| Gene | Official human gene record | Downloaded file |
|---|---|---|
| BRCA1 | [NCBI Gene 672](https://www.ncbi.nlm.nih.gov/gene/672) | `brca1_orthologs.zip` |
| TP53 | [NCBI Gene 7157](https://www.ncbi.nlm.nih.gov/gene/7157) | `tp53_orthologs.zip` |
| BRCA2 | [NCBI Gene 675](https://www.ncbi.nlm.nih.gov/gene/675) | `brca2_orthologs.zip` |

```bash
datasets download gene gene-id 672 --ortholog all --include cds --filename brca1_orthologs.zip
datasets download gene gene-id 7157 --ortholog all --include cds --filename tp53_orthologs.zip
datasets download gene gene-id 675 --ortholog all --include cds --filename brca2_orthologs.zip
```

Use your existing BRCA1 ZIP if you already downloaded it. Supply its actual path after `--package`. Keep the ZIP intact. The program reads `ncbi_dataset/data/cds.fna` for the coding DNA and `ncbi_dataset/data/data_report.jsonl` for the gene metadata. See the [NCBI gene package documentation](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-packages/gene-package/).

## Run the live demo in Terminal

Start with a hand-checkable example. The best local match is `ACGT`, giving a score of 8, 100% identity within the match, and 50% coverage of each input.

```bash
python demo.py --query TTACGTAA --target GGACGTCC
```

Run one BRCA1 comparison at a time with the bundled NCBI files.

```bash
python demo.py --species chimpanzee
python demo.py --species cat
python demo.py --species mouse
```

Human is the reference in each command. The table shows the real and shuffled scores for each window, plus identity and human coverage for the real alignment. The final row averages the windows. Each command writes its results to a separate folder under `runs/`. The three species runs use the same windows and shuffled controls as the full BRCA1 pilot.

To compare all three species in a single run, use `python demo.py --output runs/brca1-all`.

Then run one command per official ZIP. Each command imports the downloaded data and computes new alignments.

```bash
python demo.py --gene BRCA1 --package brca1_orthologs.zip --output runs/brca1
python demo.py --gene TP53 --package tp53_orthologs.zip --output runs/tp53
python demo.py --gene BRCA2 --package brca2_orthologs.zip --output runs/brca2
```

If you need to rehearse offline, use the bundled NCBI snapshots. For example, run `python demo.py --data-dir data/TP53 --output runs/tp53-rehearsal`. BRCA1 is in `data` and BRCA2 is in `data/BRCA2`.

### Reading the output

Each row averages the three real windows for one comparison to human and includes the mean shuffled score for context. Percent identity uses all alignment columns, including gaps. Human coverage shows how much of the human input window appears in the alignment. For comparisons across genes at a common window length, add `--window 300` to each command.

### Saved outputs

| File | What it contains |
|---|---|
| `alignments.csv` | One row per comparison with score, identity, coverage, and timing |
| `alignments.json` | Per-comparison results and the aligned DNA strings |
| `benchmark.json` | Input size, runtime, memory, scoring parameters, and window sizes |
| `input/manifest.json` | Package name, accessions, lengths, and checksums for an imported ZIP |
| `input/source_package.zip` | A copy of the official ZIP used for the run |

Add `--plots` to a run to save PNG and PDF figures. See [Methods and reproducibility](docs/METHODS.md) for the scoring recurrence, transcript selection, and scaling discussion. The original BRCA1 [conservation figure](results/conservation.png) and [benchmark measurements](results/benchmark.json) are included for comparison with the final experiments.

*I used AI tools, including ChatGPT, to help me plan the project, think through the approach, and format the project materials.*

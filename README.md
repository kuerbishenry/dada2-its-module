# Fungal Species ID with DADA2 (ITS) — Teaching Module

A Jupyter notebook (R kernel) that walks students from raw paired-end ITS
amplicon reads to a table of fungal species, explaining what each DADA2 step
does to the data and why.

## What's in this folder

| File | What it is |
|---|---|
| `dada2_its_fungal_id.ipynb` | The module notebook (R kernel) |
| `tool_library.R` | Helper functions the notebook calls (keep next to the notebook; no need to edit) |
| `environment.yml` | Conda recipe that installs R, DADA2, cutadapt, Jupyter and the R kernel |
| `README.md` | This file: setup instructions |

## One-time setup (students' laptops)

Everything is installed through conda, so you don't need a separate R
install or admin rights.

### 1. Install a conda distribution

Install **Miniforge**: https://github.com/conda-forge/miniforge
(Anaconda or Miniconda also work, but Miniforge is smaller and uses the
conda-forge channel by default.)

**Windows users:** cutadapt and the Bioconductor builds are not available
for native Windows. Install WSL2 first (open PowerShell as administrator and
run `wsl --install`, then restart), open the *Ubuntu* app, and do every step
below inside that Ubuntu terminal using the Linux Miniforge installer.

### 2. Create the environment

In a terminal, from this folder:

```bash
conda env create -f environment.yml
```

This takes 5–15 minutes the first time.

**Apple Silicon Macs (M1/M2/M3/M4):** if the command fails because a package
can't be found, create an Intel (Rosetta) environment instead:

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
conda activate dada2-its
conda config --env --set subdir osx-64
```

### 3. Launch the notebook

```bash
conda activate dada2-its
jupyter lab
```

Open `dada2_its_fungal_id.ipynb` and pick the **R** kernel if asked.
The first code cell checks that everything installed correctly.

### 4. The UNITE reference database

Taxonomic assignment needs the UNITE "general FASTA release" for Fungi. The
notebook downloads it automatically (~25 MB) into `reference/` the first time
you reach Part 10, so you don't need to do anything. To use a different
release, download it from https://unite.ut.ee/repository.php, unzip it, and
set `unite_fasta` in the Part 10 settings cell to the `.fasta` file's path.

## Running with your own data

The notebook can run on a small demo dataset (a fungal mock community, with
`use_demo_data = TRUE`) or on your own reads. To use your own reads, change
these settings. Each one is in a
small settings cell (lines starting with `config$`) right before the step
that uses it:

- Part 1 configuration:
  - `use_demo_data = FALSE`
  - `raw_dir`: the folder that contains one sub-folder per sample
    (e.g. `01.RawData/S_10/`, `01.RawData/S_101/`, ...)
  - `sample_sheet`: the `SampleSeq_info.xls` file listing each sample's
    barcodes and primers, or `NA` if you don't have one
  - `sample_names`: the sample folders to run, e.g. `c("S_10", "S_101")`,
    or `"all"`
- Section 2.1: `fwd_pattern` / `rev_pattern`, how your forward and reverse
  files end (default `"\\.raw_1\\.fastq\\.gz$"` / `"\\.raw_2\\.fastq\\.gz$"`;
  Illumina files often end in `"_R1_001.fastq.gz$"` / `"_R2_001.fastq.gz$"`)
- Section 3.2: each sample's primers are looked up in the sample sheet;
  for samples not in it, enter the primers in `primer_fwd` / `primer_rev`
  (the demo data's primers are filled in automatically)

Your files must be **demultiplexed** (one forward and one reverse file per
sample). Barcodes in front of the primers are fine: cutadapt removes them
together with the primers.

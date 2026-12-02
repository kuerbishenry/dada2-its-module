# DADA2 ITS fungal-ID teaching module

## What this project is
A Jupyter notebook (R kernel, `ir`) that teaches students the DADA2 amplicon
pipeline for fungal species identification from ITS reads, from raw paired-end
FASTQ to taxonomy assigned against UNITE. Audience: undergraduate/early grad
students running it on their own laptops. Goal of every section: explain how
the data is transformed at that step and *why* the step is needed.

## Files
- `dada2_its_fungal_id.ipynb`: the module (explanations, settings, function calls, plots). Edit it directly (NotebookEdit).
- `tool_library.R`: every function the notebook calls. Loaded in the first code cell with `source("tool_library.R")`. Must be in the same folder as the notebook.
- `environment.yml`: conda env `dada2-its` (R, dada2, ShortRead, Biostrings,
  cutadapt, jupyterlab, r-irkernel, ggplot2/dplyr/tidyr/scales).
- `tests/simulate_test_data.R`: makes a small fake dataset + UNITE-format
  reference so the whole notebook can run offline.
- `README.md`: student-facing setup instructions.

## Notebook conventions
- Each step = markdown explanation, then a cell calling a function from
  `tool_library.R`, then a visual. Function definitions (including plot
  functions and constants they need) live in `tool_library.R`, in notebook
  order; the notebook itself contains no `function` definitions.
- User-editable settings live in the `config` list. The Part 1 cell (tagged
  `config`) creates it with only run-wide settings (data source, out_dir,
  multithread, seed). Step-specific settings are added (`config$x <- ...`)
  in a cell tagged `settings` placed right before the step that uses them,
  and explained in that step's markdown. Functions take arguments; never
  read `config` inside a function.
- `samples` is a data.frame that gains file-path and read-count columns as it
  moves through the pipeline (fwd, fwd_filtN, fwd_cut, fwd_filt, ...).
- Plots: ggplot2, `theme_minimal`, palette #81B29A (kept/real), #E07A5F
  (removed/primer), #B8C4D6 (neutral), #3D405B. Every plot gets a title and,
  where useful, a one-line subtitle saying how to read it.
- `<!-- TODO: ... -->` comments mark explanation text still to be written.
- Code must stay beginner-readable: explicit names, short comments on *why*.
- Must work on macOS, Linux and WSL. Native Windows is unsupported.

## Testing
```bash
conda activate dada2-its
Rscript tests/simulate_test_data.R tests/sim
```
Then run a copy of the notebook with these overrides inserted after the
Part 1 config cell: `config$use_demo_data <- FALSE; config$raw_dir <- "tests/sim/raw"; config$sample_sheet <- NA; config$sample_names <- "all"`,
this one after the Part 2.1 `settings` cell: `config$fwd_pattern <- "_1\\.fastq\\.gz$"; config$rev_pattern <- "_2\\.fastq\\.gz$"`,
and this one after the Part 10 `settings` cell (the one setting `unite_fasta`):
`config$unite_fasta <- "tests/sim/reference/unite_test.fasta"`.
Execute headlessly with
`jupyter nbconvert --to notebook --execute <copy>.ipynb --output executed.ipynb`.
Expected: 5 species recovered (Naganishia albida, Alternaria tenuissima,
Podila humilis, Fusarium graminearum, Saitoella complicata), chimeras removed.

## Known gaps
- Demo download (ENA PRJNA377530) is untested.
- Mock-community expected species list not yet added (Part 10 TODO).

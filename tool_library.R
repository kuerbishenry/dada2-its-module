# tool_library.R
# Helper functions for the DADA2 ITS fungal-ID module.
#
# Students are not expected to read or modify this file. The notebook loads it
# with source("tool_library.R") and calls the functions with a small number of
# readable settings (kept in the `config` list). Functions take arguments only;
# none of them read `config` directly.
#
# Order follows the notebook: environment, data, primers, filtering, error
# model, denoising, merging, chimeras, taxonomy.

check_environment <- function(
    pkgs = c("dada2", "ShortRead", "Biostrings",
             "ggplot2", "dplyr", "tidyr", "scales"),
    cutadapt = Sys.which("cutadapt")) {
  installed <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  version <- rep(NA_character_, length(pkgs))
  version[installed] <- vapply(pkgs[installed], function(p) as.character(packageVersion(p)), "")

  cut_ok <- nzchar(cutadapt) && file.exists(cutadapt)
  cut_version <- if (cut_ok) {
    tryCatch(system2(cutadapt, "--version", stdout = TRUE)[1], error = function(e) NA_character_)
  } else NA_character_

  status <- data.frame(
    component = c(pkgs, "cutadapt (command-line tool)"),
    installed = c(installed, cut_ok),
    version   = c(version, cut_version),
    row.names = NULL
  )
  print(status, row.names = FALSE)
  cat("\nR version:", R.version$version.string, "\n")

  if (all(status$installed)) {
    cat("\nAll components found. You're ready to go!\n")
  } else {
    cat("\nMissing:", paste(status$component[!status$installed], collapse = ", "), "\n")
    cat("Did you activate the environment (conda activate dada2-its) before starting Jupyter?\n")
    cat("If you are not using conda, run the optional install cell below.\n")
  }
  invisible(all(status$installed))
}



install_missing_packages <- function() {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  bioc <- c("dada2", "ShortRead", "Biostrings")
  cran <- c("ggplot2", "dplyr", "tidyr", "scales")
  for (p in cran) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  for (p in bioc) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)
}



# ENA stores run SRRxxxxxxx under vol1/fastq/<first 6 chars>/<00 + last digit>/<run>/
# ENA run accessions of the demo mock-community samples
demo_accessions <- c(
  "SRR5314331", "SRR5314332", "SRR5314333",   # even mix, standard workflow
  "SRR5314355", "SRR5314356", "SRR5314357",   # staggered A, standard workflow
  "SRR5314314"                                # negative control (PCR step)
)

ena_fastq_urls <- function(run) {
  digits <- nchar(run) - 3
  subdir <- if (digits > 6) sprintf("%03d", as.integer(substring(run, 10))) else NULL
  base <- paste(c("https://ftp.sra.ebi.ac.uk/vol1/fastq", substr(run, 1, 6), subdir, run), collapse = "/")
  paste0(base, "/", run, c("_1.fastq.gz", "_2.fastq.gz"))
}

download_demo_data <- function(dest_dir, n_samples = 4) {
  dir.create(dest_dir, showWarnings = FALSE, recursive = TRUE)
  runs <- head(demo_accessions, n_samples)
  old_timeout <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old_timeout))
  for (run in runs) {
    for (url in ena_fastq_urls(run)) {
      dest <- file.path(dest_dir, basename(url))
      if (file.exists(dest)) next
      cat("Downloading", basename(url), "...\n")
      ok <- tryCatch(utils::download.file(url, dest, mode = "wb", quiet = TRUE) == 0,
                     error = function(e) FALSE)
      if (!ok) {
        unlink(dest)
        stop("Download failed for ", url,
             "\nCheck your internet connection, or download the files manually from ",
             "https://www.ebi.ac.uk/ena/browser/view/PRJNA377530 into ", dest_dir)
      }
    }
  }
  cat("Demo data ready:", length(runs), "samples in", dest_dir, "\n")
}


# The sample name of each file:
#   files in a sample folder:  01.RawData/S_10/S_10.raw_1.fastq.gz -> "S_10" (the folder name)
#   files directly in raw_dir: SRR5314314_1.fastq.gz -> "SRR5314314" (file name minus the pattern)
sample_name_from_path <- function(files, raw_dir, pattern) {
  in_subfolder <- normalizePath(dirname(files)) != normalizePath(raw_dir)
  ifelse(in_subfolder, basename(dirname(files)), sub(pattern, "", basename(files)))
}

find_read_pairs <- function(raw_dir, fwd_pattern, rev_pattern) {
  if (!dir.exists(raw_dir)) stop("Folder not found: ", raw_dir, " (if it is on an external drive, is it plugged in?)")

  # recursive = TRUE also searches inside each sample folder
  fwd <- sort(list.files(raw_dir, pattern = fwd_pattern, full.names = TRUE, recursive = TRUE))
  rev <- sort(list.files(raw_dir, pattern = rev_pattern, full.names = TRUE, recursive = TRUE))

  if (length(fwd) == 0) stop("No forward files matching '", fwd_pattern, "' in ", raw_dir)
  if (length(fwd) != length(rev)) {
    stop(length(fwd), " forward files but ", length(rev), " reverse files: every sample needs both.")
  }

  sample_fwd <- sample_name_from_path(fwd, raw_dir, fwd_pattern)
  sample_rev <- sample_name_from_path(rev, raw_dir, rev_pattern)
  if (!identical(sample_fwd, sample_rev)) {
    stop("Forward and reverse files don't pair up. Check: ",
         paste(setdiff(union(sample_fwd, sample_rev), intersect(sample_fwd, sample_rev)), collapse = ", "))
  }
  if (anyDuplicated(sample_fwd)) stop("Duplicate sample names: ", paste(sample_fwd[duplicated(sample_fwd)], collapse = ", "))

  data.frame(sample = sample_fwd, fwd = fwd, rev = rev, stringsAsFactors = FALSE)
}

# Keep only the samples the user asked for, in the order they were listed
select_samples <- function(samples, sample_names = "all") {
  if (identical(sample_names, "all")) return(samples)
  sample_names <- unique(sample_names)
  missing <- setdiff(sample_names, samples$sample)
  if (length(missing) > 0) {
    stop("Sample(s) not found: ", paste(missing, collapse = ", "),
         "\nAvailable samples: ", paste(samples$sample, collapse = ", "))
  }
  selected <- samples[match(sample_names, samples$sample), , drop = FALSE]
  rownames(selected) <- NULL
  selected
}

# SampleSeq_info.xls has three tab-separated columns and no header:
#   S_10    CCACTGTACA,CGCAGTAATATTAT    GGAAGTAAAAGTCGTAACAAGG,GCTGCGTTCTTCATCGATGC
#   sample  forward,reverse barcode      forward,reverse primer
read_sample_sheet <- function(sheet_file) {
  if (!file.exists(sheet_file)) stop("Sample sheet not found: ", sheet_file)
  bad_format <- paste0("Could not read ", sheet_file, ". Expected 3 tab-separated columns: ",
                       "sample, barcodes (forward,reverse), primers (forward,reverse). If it is ",
                       "a real Excel file, open it in Excel and save it as tab-delimited text.")
  # comment.char = "#" skips a "#SampleID ..." header line if the file has one
  sheet <- tryCatch(read.delim(sheet_file, header = FALSE, comment.char = "#",
                               colClasses = "character", strip.white = TRUE),
                    error = function(e) stop(bad_format))
  if (ncol(sheet) < 3) stop(bad_format)

  barcodes <- strsplit(sheet[[2]], ",")
  primers  <- strsplit(toupper(sheet[[3]]), ",")
  info <- data.frame(sample      = sheet[[1]],
                     barcode_fwd = vapply(barcodes, `[`, "", 1),
                     barcode_rev = vapply(barcodes, `[`, "", 2),
                     primer_fwd  = vapply(primers, `[`, "", 1),
                     primer_rev  = vapply(primers, `[`, "", 2),
                     stringsAsFactors = FALSE)

  # Every barcode and primer should be a DNA sequence (IUPAC codes allowed)
  is_dna <- grepl("^[ACGTRYSWKMBDHVN]+$", toupper(unlist(info[-1])))
  if (!all(is_dna)) stop(bad_format)
  info
}

# Add barcode and primer columns to `samples`
add_sample_sheet <- function(samples, sheet_file) {
  if (is.null(sheet_file) || is.na(sheet_file)) {
    cat("No sample sheet given: skipping barcodes and primers.\n")
    return(samples)
  }
  info <- read_sample_sheet(sheet_file)

  not_in_sheet <- setdiff(samples$sample, info$sample)
  if (length(not_in_sheet) > 0) {
    warning("Not listed in the sample sheet (barcodes/primers will be NA): ",
            paste(not_in_sheet, collapse = ", "))
  }
  samples <- cbind(samples, info[match(samples$sample, info$sample), -1])
  rownames(samples) <- NULL

  cat("Primers listed in the sample sheet for these samples:\n")
  print(unique(na.omit(samples[, c("primer_fwd", "primer_rev")])), row.names = FALSE)
  samples
}


peek_fastq <- function(file, n = 1) {
  con <- gzfile(file, "r")
  on.exit(close(con))
  lines <- readLines(con, n = 4 * n)
  for (i in seq_len(n)) {
    rec <- lines[(4 * i - 3):(4 * i)]
    cat("ID:       ", rec[1], "\n")
    cat("Sequence: ", rec[2], "\n")
    cat("Separator:", rec[3], "\n")
    cat("Quality:  ", rec[4], "\n")
    q <- utf8ToInt(rec[4]) - 33  # Illumina encodes Q as the character with code Q + 33
    cat("First 10 bases and their Phred scores:\n")
    print(data.frame(base = strsplit(substr(rec[2], 1, 10), "")[[1]],
                     char = strsplit(substr(rec[4], 1, 10), "")[[1]],
                     Q = q[1:10],
                     prob_error = signif(10^(-q[1:10] / 10), 2)),
          row.names = FALSE)
    cat("\n")
  }
}

plot_read_quality <- function(file, read_number = 1) {
  stream <- ShortRead::FastqStreamer(file, n = read_number)
  on.exit(close(stream))
  rec <- ShortRead::yield(stream)[read_number]
  q <- as.integer(as(Biostrings::quality(rec), "matrix")[1, ])
  q <- q[!is.na(q)]
  ggplot(data.frame(position = seq_along(q), Q = q), aes(position, Q)) +
    geom_hline(yintercept = c(20, 30), linetype = "dashed", colour = "grey60") +
    geom_line(colour = "steelblue") +
    labs(title = paste("Quality along a single read:", basename(file)),
         subtitle = "Dashed lines: Q20 (1% error) and Q30 (0.1% error)",
         x = "Position in read (bp)", y = "Phred quality score")
}


draw_read_through_schematic <- function(read_len = 250) {
  scenarios <- data.frame(scenario = c("A. Long ITS amplicon (400 bp)", "B. Short ITS amplicon (150 bp)"),
                          its_len = c(400, 150))
  primer_len <- 20
  blocks <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
    L <- scenarios$its_len[i]; total <- L + 2 * primer_len; s <- scenarios$scenario[i]
    rbind(
      data.frame(scenario = s, track = "Amplicon", part = "Forward primer", start = 0, end = primer_len),
      data.frame(scenario = s, track = "Amplicon", part = "ITS (biological)", start = primer_len, end = primer_len + L),
      data.frame(scenario = s, track = "Amplicon", part = "Reverse primer", start = primer_len + L, end = total),
      data.frame(scenario = s, track = "Forward read (R1)", part = "Read", start = 0, end = min(read_len, total)),
      data.frame(scenario = s, track = "Reverse read (R2)", part = "Read", start = max(0, total - read_len), end = total)
    )
  }))
  blocks$track <- factor(blocks$track, levels = c("Reverse read (R2)", "Forward read (R1)", "Amplicon"))
  ggplot(blocks, aes(xmin = start, xmax = end, ymin = as.numeric(track) - 0.35, ymax = as.numeric(track) + 0.35, fill = part)) +
    geom_rect(colour = "white") +
    facet_wrap(~scenario, ncol = 1) +
    scale_y_continuous(breaks = 1:3, labels = levels(blocks$track)) +
    scale_fill_manual(values = c("Forward primer" = "#E07A5F", "Reverse primer" = "#3D405B",
                                 "ITS (biological)" = "#81B29A", "Read" = "#B8C4D6")) +
    labs(title = paste0("Why ITS reads can contain both primers (read length = ", read_len, " bp)"),
         subtitle = "In B, each read runs past the end of the ITS and into the opposite primer",
         x = "Position along amplicon (bp)", y = NULL, fill = NULL) +
    theme(panel.grid = element_blank(), legend.position = "bottom")
}


prefilter_n <- function(samples, out_dir, multithread = TRUE) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  samples$fwd_filtN <- file.path(out_dir, basename(samples$fwd))
  samples$rev_filtN <- file.path(out_dir, basename(samples$rev))
  counts <- dada2::filterAndTrim(samples$fwd, samples$fwd_filtN, samples$rev, samples$rev_filtN,
                                 maxN = 0, multithread = multithread)
  samples$reads_raw   <- counts[, "reads.in"]
  samples$reads_filtN <- counts[, "reads.out"]
  samples
}


primer_orientations <- function(primer) {
  dna <- Biostrings::DNAString(primer)
  c(Forward    = toString(dna),
    Complement = toString(Biostrings::complement(dna)),
    Reverse    = toString(Biostrings::reverse(dna)),
    RevComp    = toString(Biostrings::reverseComplement(dna)))
}

# Count reads containing a primer. fixed = FALSE lets ambiguity codes (R, Y, ...) match.
# Only the first n_reads reads are checked, which is plenty and keeps it fast.
count_primer_hits <- function(primer, fastq_file, n_reads = 20000) {
  stream <- ShortRead::FastqStreamer(fastq_file, n = n_reads)
  on.exit(close(stream))
  reads <- ShortRead::sread(ShortRead::yield(stream))
  sum(Biostrings::vcountPattern(primer, reads, fixed = FALSE) > 0)
}

primer_hit_table <- function(primer_fwd, primer_rev, fwd_file, rev_file, n_reads = 20000) {
  fo <- primer_orientations(primer_fwd)
  ro <- primer_orientations(primer_rev)
  rbind(
    `Fwd primer in forward reads` = sapply(fo, count_primer_hits, fastq_file = fwd_file, n_reads = n_reads),
    `Fwd primer in reverse reads` = sapply(fo, count_primer_hits, fastq_file = rev_file, n_reads = n_reads),
    `Rev primer in forward reads` = sapply(ro, count_primer_hits, fastq_file = fwd_file, n_reads = n_reads),
    `Rev primer in reverse reads` = sapply(ro, count_primer_hits, fastq_file = rev_file, n_reads = n_reads)
  )
}

plot_primer_hits <- function(hits, title = "Primer hits") {
  df <- as.data.frame(as.table(hits))
  names(df) <- c("where", "orientation", "reads")
  ggplot(df, aes(orientation, where, fill = reads)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = reads)) +
    scale_fill_gradient(low = "white", high = "#E07A5F", limits = c(0, max(1, max(hits)))) +
    labs(title = title, x = "Primer orientation", y = NULL, fill = "Reads") +
    theme(panel.grid = element_blank())
}

# Give every sample its own primers. They come from the sample sheet (the
# primer_fwd / primer_rev columns added in 2.1); samples with no primers
# there get the default primers instead.
assign_primers <- function(samples, default_fwd, default_rev) {
  if (!"primer_fwd" %in% names(samples)) {  # no sample sheet was used
    samples$primer_fwd <- NA_character_
    samples$primer_rev <- NA_character_
  }
  from_sheet <- !is.na(samples$primer_fwd) & !is.na(samples$primer_rev)

  # Stop early with a clear message if a sample would end up without primers
  if (any(!from_sheet) && !(nzchar(default_fwd) && nzchar(default_rev))) {
    stop("No primers found for: ", paste(samples$sample[!from_sheet], collapse = ", "),
         "\nEnter the primer sequences used for your samples in the settings cell above: ",
         "config$primer_fwd (forward) and config$primer_rev (reverse), then run it and this cell again.")
  }

  samples$primer_fwd[!from_sheet] <- toupper(default_fwd)
  samples$primer_rev[!from_sheet] <- toupper(default_rev)
  samples$primer_source <- ifelse(from_sheet, "sample sheet", "default (config)")

  cat(sum(from_sheet), "samples use primers from the sample sheet,",
      sum(!from_sheet), "use the default primers.\n")
  samples
}


remove_primers <- function(samples, out_dir, cutadapt, discard_untrimmed = FALSE) {
  if (!nzchar(cutadapt) || !file.exists(cutadapt)) stop("cutadapt not found. Check config$cutadapt.")
  if (!"primer_fwd" %in% names(samples)) stop("samples has no primer columns: run the 3.2 cells first.")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  samples$fwd_cut <- file.path(out_dir, basename(samples$fwd))
  samples$rev_cut <- file.path(out_dir, basename(samples$rev))
  log_file <- file.path(out_dir, "cutadapt_log.txt")
  unlink(log_file)

  for (i in seq_len(nrow(samples))) {
    # This sample's primers, and their reverse complements for read-through
    primer_fwd <- samples$primer_fwd[i]
    primer_rev <- samples$primer_rev[i]
    fwd_rc <- primer_orientations(primer_fwd)[["RevComp"]]
    rev_rc <- primer_orientations(primer_rev)[["RevComp"]]

    args <- c("-g", primer_fwd, "-a", rev_rc,   # forward read: 5' primer, 3' read-through
              "-G", primer_rev, "-A", fwd_rc,   # reverse read: 5' primer, 3' read-through
              "-n", 2,
              if (discard_untrimmed) "--discard-untrimmed",
              "-o", samples$fwd_cut[i], "-p", samples$rev_cut[i],
              samples$fwd_filtN[i], samples$rev_filtN[i])
    out <- suppressWarnings(system2(cutadapt, args, stdout = TRUE, stderr = TRUE))
    cat(paste0("===== ", samples$sample[i], " =====\n"), out, sep = "\n", file = log_file, append = TRUE)
    status <- attr(out, "status")
    if (!is.null(status) && status != 0) stop("cutadapt failed on ", samples$sample[i], ". See ", log_file)
  }
  cat("cutadapt finished for", nrow(samples), "samples. Full report:", log_file, "\n")
  samples
}


show_trimmed_reads <- function(raw_file, cut_file, n = 3, n_scan = 5000) {
  read_some <- function(f) {
    s <- ShortRead::FastqStreamer(f, n = n_scan); on.exit(close(s))
    r <- ShortRead::yield(s)
    setNames(as.character(ShortRead::sread(r)), sub(" .*", "", as.character(ShortRead::id(r))))
  }
  raw <- read_some(raw_file)
  cut <- read_some(cut_file)
  shared <- intersect(names(cut), names(raw))
  shared <- shared[nchar(raw[shared]) != nchar(cut[shared])]  # reads where something was removed
  for (id in head(sample(shared), n)) {
    orig <- raw[[id]]; trimmed <- cut[[id]]
    start <- regexpr(trimmed, orig, fixed = TRUE)
    if (start < 0) next
    end <- start + nchar(trimmed) - 1
    shown <- paste0(tolower(substr(orig, 1, start - 1)), trimmed, tolower(substr(orig, end + 1, nchar(orig))))
    cat(sprintf("%s\n  original %d bp -> trimmed %d bp (removed %d from start, %d from end)\n  %s\n\n",
                id, nchar(orig), nchar(trimmed), start - 1, nchar(orig) - end, shown))
  }
}


plot_quality <- function(files, n = 2) {
  # DADA2 labels the x axis "Cycle" (sequencing cycle); "Read position" is clearer
  dada2::plotQualityProfile(head(files, n)) +
    labs(x = "Read position (bp)")
}

# Number of reads in a FASTQ file, and the median quality score over all their bases
read_stats <- function(fastq_file, chunk_size = 1e5) {
  stream <- ShortRead::FastqStreamer(fastq_file, n = chunk_size)
  on.exit(close(stream))

  # Count how often each quality character occurs, one chunk of reads at a time,
  # so that big files don't fill up the computer's memory
  n_reads <- 0
  counts <- numeric(256)
  while (length(reads <- ShortRead::yield(stream)) > 0) {
    n_reads <- n_reads + length(reads)
    quality_strings <- Biostrings::quality(Biostrings::quality(reads))
    counts <- counts + Biostrings::alphabetFrequency(quality_strings, collapse = TRUE)
  }
  if (sum(counts) == 0) return(c(n_reads = n_reads, median_q = NA))  # the file has no bases

  # The median is the score at which half of all bases have been counted
  scores <- 0:255 - 33  # Illumina encodes Q as the character with code Q + 33
  median_q <- scores[which(cumsum(counts) >= sum(counts) / 2)[1]]
  c(n_reads = n_reads, median_q = median_q)
}

# Read depth and median quality of each sample's trimmed reads, flagging samples where
# the forward or reverse median is below min_median_q. Flagged samples are only
# reported, not removed.
summarise_quality <- function(samples, min_median_q = 10) {
  # One column per sample, with rows "n_reads" and "median_q"
  fwd_stats <- sapply(samples$fwd_cut, read_stats)
  rev_stats <- sapply(samples$rev_cut, read_stats)
  median_q_fwd <- fwd_stats["median_q", ]
  median_q_rev <- rev_stats["median_q", ]
  is_low <- is.na(median_q_fwd) | is.na(median_q_rev) |
    median_q_fwd < min_median_q | median_q_rev < min_median_q

  if (any(is_low)) {
    cat("WARNING: median quality below Q", min_median_q, " in: ",
        paste(samples$sample[is_low], collapse = ", "), "\n", sep = "")
  } else {
    cat("All samples have a median quality of at least Q", min_median_q, ".\n", sep = "")
  }

  data.frame(sample       = samples$sample,
             read_depth   = fwd_stats["n_reads", ],  # read pairs: the reverse file has the same number
             median_q_fwd = median_q_fwd,
             median_q_rev = median_q_rev,
             flag         = ifelse(is_low, "LOW", "ok"),
             row.names    = NULL)
}


expected_errors <- function(fastq_file, n_reads = 10000) {
  s <- ShortRead::FastqStreamer(fastq_file, n = n_reads); on.exit(close(s))
  q <- as(Biostrings::quality(ShortRead::yield(s)), "matrix")  # reads x positions, NA past read end
  rowSums(10^(-q / 10), na.rm = TRUE)
}

plot_expected_errors <- function(fwd_file, rev_file, max_ee = c(2, 2)) {
  df <- rbind(data.frame(read = "Forward", ee = expected_errors(fwd_file), cutoff = max_ee[1]),
              data.frame(read = "Reverse", ee = expected_errors(rev_file), cutoff = max_ee[2]))
  removed <- df %>% group_by(read) %>% summarise(pct = round(100 * mean(ee > cutoff), 1), cutoff = first(cutoff))
  ggplot(df, aes(ee)) +
    geom_histogram(bins = 60, fill = "steelblue", colour = "white") +
    scale_x_continuous(limits = c(0, NA)) +
    facet_wrap(~read) +
    labs(title = "Expected errors per read", x = "Expected errors (EE)", y = "Reads")
}


filter_reads <- function(samples, out_dir, max_ee = c(2, 2), trunc_q = 2,
                         min_len = 50, max_len = Inf, multithread = TRUE) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  samples$fwd_filt <- file.path(out_dir, basename(samples$fwd))
  samples$rev_filt <- file.path(out_dir, basename(samples$rev))
  counts <- dada2::filterAndTrim(
    samples$fwd_cut, samples$fwd_filt, samples$rev_cut, samples$rev_filt,
    maxN = 0,          # no ambiguous bases
    maxEE = max_ee,    # expected-error ceiling (forward, reverse)
    truncQ = trunc_q,  # truncate at the first very-low-quality base
    minLen = min_len,  # drop very short leftovers
    maxLen = max_len,
    rm.phix = TRUE,    # remove PhiX control DNA added by the sequencing facility
    compress = TRUE, multithread = multithread
  )
  samples$reads_cut      <- counts[, "reads.in"]
  samples$reads_filtered <- counts[, "reads.out"]

  # filterAndTrim writes no file for a sample with zero surviving reads
  empty <- !file.exists(samples$fwd_filt)
  if (any(empty)) {
    warning("No reads survived filtering for: ", paste(samples$sample[empty], collapse = ", "),
            ". These samples are dropped from the rest of the pipeline.")
  }
  samples[!empty, ]
}

# Percent of reads each sample kept in filter_reads(), flagging samples that kept
# less than min_pct_kept. Flagged samples are only reported, not removed.
summarise_filtering <- function(samples, min_pct_kept = 50) {
  pct_kept <- 100 * samples$reads_filtered / samples$reads_cut
  is_low   <- pct_kept < min_pct_kept

  if (any(is_low)) {
    cat("WARNING: less than ", min_pct_kept, "% of reads kept in: ",
        paste(samples$sample[is_low], collapse = ", "), "\n", sep = "")
  } else {
    cat("All samples kept at least ", min_pct_kept, "% of their reads.\n", sep = "")
  }

  data.frame(sample         = samples$sample,
             reads_cut      = samples$reads_cut,
             reads_filtered = samples$reads_filtered,
             pct_kept       = round(pct_kept, 1),
             flag           = ifelse(is_low, "LOW", "ok"))
}


# The loop dada2::learnErrors() runs internally (its "self-consistency" loop),
# written out step by step so we can record what happens in every round.
learn_error_model <- function(files, nbases = 1e8, max_rounds = 10,
                              multithread = TRUE, seed = 42) {
  set.seed(seed)
  files <- sample(files)  # random sample order, as learnErrors(randomize = TRUE) does

  # Read samples until we have about `nbases` bases to learn from
  dereps <- list()
  total_bases <- 0
  for (f in files) {
    derep <- dada2::derepFastq(f)
    dereps[[length(dereps) + 1]] <- derep
    total_bases <- total_bases + sum(derep$uniques * nchar(names(derep$uniques)))
    if (total_bases > nbases) break
  }
  cat(format(total_bases, big.mark = ","), "bases from", length(dereps),
      "samples are used to learn the error rates.\n\n")

  # OMEGA_C = 0 keeps every read in some cluster while learning, as learnErrors() does
  run_dada <- function(err, first_round) {
    # First round: err = NULL with MAX_CONSIST = 0 makes DADA2 put all reads of a
    # sample into ONE cluster around its most abundant sequence, then stop.
    dd <- if (first_round) {
      dada2::dada(dereps, err = NULL, selfConsist = TRUE, MAX_CONSIST = 0, OMEGA_C = 0,
                  multithread = multithread, verbose = FALSE)
    } else {
      dada2::dada(dereps, err = err, selfConsist = FALSE, OMEGA_C = 0,
                  multithread = multithread, verbose = FALSE)
    }
    if (inherits(dd, "dada")) dd <- list(dd)  # keep a list even for one sample
    dd
  }

  history <- NULL
  cluster_sizes <- NULL
  past_errs <- list()
  err <- NULL
  for (round in 0:max_rounds) {
    dd <- run_dada(err, first_round = (round == 0))
    err <- dd[[1]]$err_out  # the error model re-estimated from this round's clusters

    row <- summarise_round(round, dd, err)
    history <- rbind(history, row)
    cluster_sizes <- rbind(cluster_sizes, data.frame(
      round = round, reads = unlist(lapply(dd, function(x) x$clustering$abundance))))
    cat(sprintf("Round %d: %s clusters | reads per cluster: median %s, largest %s | observed error rate %.3f%% | model error at Q30: %.5f\n",
                round, format(row$clusters, big.mark = ","), format(row$median_reads, big.mark = ","),
                format(row$largest_cluster, big.mark = ","), 100 * row$observed_error_rate, row$model_error_q30))

    # Stop once the error model stops changing
    if (any(vapply(past_errs, identical, logical(1), err))) {
      cat("Converged: the error model did not change in round", round, "\n")
      break
    }
    past_errs[[length(past_errs) + 1]] <- err
  }

  list(err = dada2::getErrors(dd, detailed = TRUE),  # same format learnErrors() returns
       history = history, cluster_sizes = cluster_sizes)
}

# One row of numbers describing a round
summarise_round <- function(round, dd, err) {
  sizes <- unlist(lapply(dd, function(x) x$clustering$abundance))
  # trans counts, for every base of every read, which base it was in the cluster's
  # sequence (row, e.g. A2C) at each quality score (column)
  same <- c("A2A", "C2C", "G2G", "T2T")
  mismatches <- sum(vapply(dd, function(x) sum(x$trans[!rownames(x$trans) %in% same, ]), numeric(1)))
  total      <- sum(vapply(dd, function(x) sum(x$trans), numeric(1)))
  substitutions <- setdiff(rownames(err), same)
  data.frame(round = round,
             clusters = length(sizes),
             median_reads = median(sizes),
             largest_cluster = max(sizes),
             observed_error_rate = mismatches / total,
             model_error_q30 = if ("30" %in% colnames(err)) mean(err[substitutions, "30"]) else NA)
}

plot_error_learning <- function(history) {
  history %>%
    select(round, clusters, observed_error_rate, model_error_q30) %>%
    pivot_longer(-round, names_to = "measure", values_to = "value") %>%
    mutate(measure = factor(measure,
                            levels = c("clusters", "observed_error_rate", "model_error_q30"),
                            labels = c("Number of clusters", "Observed error rate",
                                       "Model error rate at Q30"))) %>%
    ggplot(aes(round, value)) +
    geom_line(colour = "#3D405B") +
    geom_point(colour = "#3D405B", size = 2.5) +
    scale_x_continuous(breaks = history$round) +
    scale_y_log10(labels = scales::label_comma(drop0trailing = TRUE)) +
    facet_wrap(~measure, scales = "free_y") +
    labs(title = "How the error model changes in each round of the loop",
         subtitle = "Round 0 puts all reads of a sample in one cluster; the lines flatten once the model stops changing (log scale)",
         x = "Round", y = NULL)
}

plot_cluster_sizes <- function(cluster_sizes) {
  ggplot(cluster_sizes, aes(factor(round), reads)) +
    geom_jitter(width = 0.2, height = 0, colour = "#81B29A", alpha = 0.6) +
    geom_boxplot(fill = NA, colour = "#3D405B", outlier.shape = NA) +
    scale_y_log10(labels = scales::label_comma()) +
    labs(title = "Reads in each cluster, round by round",
         subtitle = "Each point is one cluster: big clusters split into smaller ones as the error model gets better",
         x = "Round", y = "Reads in cluster (log scale)")
}


dereplicate_reads <- function(files, sample_names) {
  derep <- dada2::derepFastq(files)
  if (length(files) == 1) derep <- list(derep)  # keep the same shape for a single sample
  names(derep) <- sample_names
  derep
}

summarise_derep <- function(derep) {
  data.frame(sample  = names(derep),
             reads   = vapply(derep, function(d) sum(d$uniques), numeric(1)),
             uniques = vapply(derep, function(d) length(d$uniques), numeric(1)),
             row.names = NULL) %>%
    mutate(reads_per_unique = round(reads / uniques, 1))
}

plot_rank_abundance <- function(derep_one, title = "", top = 200) {
  ab <- sort(derep_one$uniques, decreasing = TRUE)
  shown <- min(top, length(ab))
  # Bars start at 0.5 rather than 0: on a log scale a bar from 0 to 1 has no height,
  # which would hide every sequence seen only once
  ggplot(data.frame(rank = seq_along(ab), count = ab)[seq_len(shown), ]) +
    geom_rect(aes(xmin = rank - 0.5, xmax = rank + 0.5, ymin = 0.5, ymax = count), fill = "steelblue") +
    scale_y_log10() +
    labs(title = paste0("Abundance of unique sequences: ", title,
                        " (top ", shown, " of ", length(ab), ")"),
         subtitle = "A few very common sequences, then a long tail of rare ones (many are errors)",
         x = "Unique sequences, most to least common", y = "Reads (log scale)")
}


infer_asvs <- function(derep, err, omega_a = 1e-40, multithread = TRUE, pool = FALSE) {
  # OMEGA_A is DADA2's name for the abundance p-value threshold
  dd <- dada2::dada(derep, err = err, OMEGA_A = omega_a,
                    multithread = multithread, pool = pool, verbose = FALSE)
  if (inherits(dd, "dada")) dd <- setNames(list(dd), names(derep))  # single sample
  dd
}

summarise_denoising <- function(derep, dada_res) {
  data.frame(sample  = names(dada_res),
             uniques = vapply(derep, function(d) length(d$uniques), numeric(1)),
             asvs    = vapply(dada_res, function(d) length(d$denoised), numeric(1)),
             row.names = NULL)
}


merge_read_pairs <- function(dada_fwd, derep_fwd, dada_rev, derep_rev,
                             min_overlap = 12, just_concatenate = FALSE) {
  m <- dada2::mergePairs(dada_fwd, derep_fwd, dada_rev, derep_rev,
                         minOverlap = min_overlap, justConcatenate = just_concatenate,
                         returnRejects = TRUE, verbose = FALSE)
  if (is.data.frame(m)) m <- setNames(list(m), names(dada_fwd))
  m
}

plot_merge_overlaps <- function(mergers) {
  df <- bind_rows(lapply(names(mergers), function(s) mutate(mergers[[s]], sample = s)))

  # abundance = number of read pairs behind each row, so sum it rather than counting rows
  n_pairs    <- sum(df$abundance)
  n_rejected <- sum(df$abundance[!df$accept])
  rejected_text <- sprintf("Rejected: %s of %s read pairs (%.1f%%), all samples combined",
                           format(n_rejected, big.mark = ","), format(n_pairs, big.mark = ","),
                           100 * n_rejected / n_pairs)

  ggplot(df, aes(nmatch + nmismatch, weight = abundance, fill = accept)) +
    geom_histogram(binwidth = 5, colour = "white") +
    scale_fill_manual(values = c(`TRUE` = "#81B29A", `FALSE` = "#E07A5F"),
                      labels = c(`TRUE` = "Merged", `FALSE` = "Rejected")) +
    labs(title = "Overlap length between forward and reverse reads",
         subtitle = paste0(rejected_text, "\nWeighted by reads. Short ITS amplicons give long overlaps."),
         x = "Overlap length (bp)", y = "Reads", fill = NULL)
}

# Keep only accepted merges for building the ASV table
accepted_merges <- function(mergers) lapply(mergers, function(m) m[m$accept, ])


build_asv_table <- function(mergers) {
  dada2::makeSequenceTable(mergers)
}

plot_length_distribution <- function(seqtab, title = "Length of ASVs") {
  df <- data.frame(length = nchar(colnames(seqtab)), reads = colSums(seqtab))
  ggplot(df, aes(length, weight = reads)) +
    geom_histogram(binwidth = 5, fill = "steelblue", colour = "white") +
    labs(title = title,
         subtitle = "Weighted by reads. Multiple peaks are normal for ITS: different fungi have different ITS lengths.",
         x = "ASV length (bp)", y = "Reads")
}


remove_chimeras <- function(seqtab, multithread = TRUE) {
  nochim <- dada2::removeBimeraDenovo(seqtab, method = "consensus",
                                      multithread = multithread, verbose = FALSE)
  cat(sprintf("Chimeric ASVs removed: %d of %d (%.1f%%)\n",
              ncol(seqtab) - ncol(nochim), ncol(seqtab), 100 * (1 - ncol(nochim) / ncol(seqtab))))
  cat(sprintf("Reads kept: %.1f%%\n", 100 * sum(nochim) / sum(seqtab)))
  nochim
}


track_reads <- function(samples, dada_fwd, dada_rev, mergers, seqtab_nochim) {
  get_n <- function(x) sum(dada2::getUniques(x))
  data.frame(
    sample    = samples$sample,
    raw       = samples$reads_raw,
    no_N      = samples$reads_filtN,
    filtered  = samples$reads_filtered,
    denoisedF = vapply(dada_fwd[samples$sample], get_n, numeric(1)),
    denoisedR = vapply(dada_rev[samples$sample], get_n, numeric(1)),
    merged    = vapply(mergers[samples$sample], get_n, numeric(1)),
    nonchim   = unname(rowSums(seqtab_nochim)[samples$sample]),
    row.names = NULL
  )
}

plot_read_tracking <- function(track) {
  track %>%
    pivot_longer(-sample, names_to = "step", values_to = "reads") %>%
    group_by(sample) %>% mutate(pct = 100 * reads / first(reads)) %>% ungroup() %>%
    mutate(step = factor(step, levels = names(track)[-1])) %>%
    ggplot(aes(step, pct, group = sample, colour = sample)) +
    geom_line() + geom_point() +
    scale_y_continuous(limits = c(0, 100)) +
    labs(title = "Reads remaining after each step", x = NULL, y = "% of raw reads", colour = "Sample")
}

# One row per sample: what was done to it and what was measured at every step.
# `all_samples` is the samples table from before quality filtering, so samples that
# lost all their reads (and were dropped) still get a row.
# `settings` is a named list of the settings used; each one becomes a column.
build_master_table <- function(all_samples, quality_summary, filter_summary,
                               derep_fwd, derep_rev, dada_fwd, dada_rev,
                               seqtab, seqtab_nochim, track, settings = list()) {
  primers <- all_samples %>%
    select(sample, primer_fwd, primer_rev, primer_source, reads_raw, reads_no_N = reads_filtN)

  quality <- quality_summary %>%
    select(sample, read_depth, median_q_fwd, median_q_rev, quality_flag = flag)

  filtering <- filter_summary %>%
    select(sample, reads_cut, reads_filtered, pct_kept_filter = pct_kept, filter_flag = flag)

  denoising_fwd <- summarise_denoising(derep_fwd, dada_fwd) %>%
    rename(uniques_fwd = uniques, asvs_fwd = asvs)
  denoising_rev <- summarise_denoising(derep_rev, dada_rev) %>%
    rename(uniques_rev = uniques, asvs_rev = asvs)

  reads_after <- track %>%
    select(sample, reads_denoised_fwd = denoisedF, reads_denoised_rev = denoisedR,
           reads_merged = merged, reads_final = nonchim)

  # Number of different ASVs found in each sample, before and after chimera removal
  asv_counts <- data.frame(sample = rownames(seqtab), asvs_merged = rowSums(seqtab > 0))
  final_asv_counts <- data.frame(sample = rownames(seqtab_nochim),
                                 asvs_final = rowSums(seqtab_nochim > 0))

  # left_join keeps every sample in `primers`; a dropped sample gets NA for later steps
  master <- primers %>%
    left_join(quality, by = "sample") %>%
    left_join(filtering, by = "sample") %>%
    left_join(denoising_fwd, by = "sample") %>%
    left_join(denoising_rev, by = "sample") %>%
    left_join(reads_after, by = "sample") %>%
    left_join(asv_counts, by = "sample") %>%
    left_join(final_asv_counts, by = "sample")

  # Dropped samples really do have zero reads, so show 0 instead of NA
  dropped <- !master$sample %in% filter_summary$sample
  master$reads_cut[dropped] <- master$read_depth[dropped]
  master$reads_filtered[dropped] <- 0
  master$pct_kept_filter[dropped] <- 0
  master$reads_final[dropped] <- 0

  master <- master %>%
    mutate(pct_chimeric   = ifelse(reads_merged > 0,
                                   round(100 * (reads_merged - reads_final) / reads_merged, 1), NA),
           pct_kept_total = round(100 * reads_final / reads_raw, 1),
           status = case_when(
             dropped                                      ~ "dropped: no reads passed filtering",
             quality_flag == "LOW" & filter_flag == "LOW" ~ "check: low quality, few reads kept",
             quality_flag == "LOW"                        ~ "check: low quality",
             filter_flag == "LOW"                         ~ "check: few reads kept",
             TRUE                                         ~ "ok")) %>%
    relocate(status, .after = sample)

  # The settings are the same for every sample, so each value is repeated down its column
  for (name in names(settings)) master[[paste0("set_", name)]] <- rep(settings[[name]], nrow(master))
  master
}



# UNITE is shipped as a .tgz archive holding two FASTA files: the normal one and
# a "_dev" version with extra sequences. We only need the normal one.
unite_default_url <- "https://s3.hpc.ut.ee/plutof-public/original/d18aa648-3f4c-4f46-84d4-c8c5d48439ba.tgz"

download_unite <- function(dest_fasta, url = unite_default_url) {
  if (file.exists(dest_fasta)) return(invisible(dest_fasta))
  # config$unite_url is NULL if the config cell hasn't been re-run since it was added
  if (is.null(url) || !nzchar(url)) url <- unite_default_url
  dir.create(dirname(dest_fasta), showWarnings = FALSE, recursive = TRUE)
  archive <- tempfile(fileext = ".tgz")
  on.exit(unlink(archive))
  old_timeout <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old_timeout), add = TRUE)

  cat("Downloading the UNITE reference database (~25 MB) ...\n")
  ok <- tryCatch(utils::download.file(url, archive, mode = "wb", quiet = TRUE) == 0,
                 error = function(e) FALSE)
  if (!ok) {
    stop("UNITE download failed from ", url,
         "\nCheck your internet connection, or download the 'general FASTA release' from ",
         "https://unite.ut.ee/repository.php by hand and set config$unite_fasta to its path.")
  }

  contents <- utils::untar(archive, list = TRUE)
  fasta <- grep("\\.fasta$", contents, value = TRUE)
  fasta <- fasta[!grepl("_dev", fasta)]
  if (length(fasta) != 1) stop("Unexpected contents in the UNITE archive: ", paste(contents, collapse = ", "))

  unpack_dir <- tempfile()
  utils::untar(archive, files = fasta, exdir = unpack_dir)
  file.copy(file.path(unpack_dir, fasta), dest_fasta)
  unlink(unpack_dir, recursive = TRUE)
  cat("UNITE reference saved to", dest_fasta, "\n")
  invisible(dest_fasta)
}

assign_fungal_taxonomy <- function(seqtab, unite_fasta, min_boot = 50,
                                   multithread = TRUE, seed = 42) {
  if (!file.exists(unite_fasta)) {
    stop("UNITE reference not found at '", unite_fasta, "'. Run download_unite() first, or ",
         "download the 'general FASTA release' from https://unite.ut.ee/repository.php ",
         "and set config$unite_fasta to the .fasta file's path.")
  }
  set.seed(seed)
  res <- dada2::assignTaxonomy(seqtab, unite_fasta, minBoot = min_boot, tryRC = TRUE,
                               outputBootstraps = TRUE, multithread = multithread)
  # UNITE labels look like "g__Fusarium"; strip the rank prefix for readability
  res$tax[] <- sub("^[a-z]__", "", res$tax)
  res
}


build_asv_summary <- function(seqtab, taxonomy) {
  ranks <- colnames(taxonomy$tax)
  seqs <- colnames(seqtab)
  ord <- order(colSums(seqtab), decreasing = TRUE)
  tax  <- as.data.frame(taxonomy$tax[seqs, , drop = FALSE], stringsAsFactors = FALSE)
  boot <- as.data.frame(taxonomy$boot[seqs, , drop = FALSE])
  names(boot) <- paste0("boot_", names(boot))
  out <- data.frame(asv = NA_character_, length = nchar(seqs), total_reads = colSums(seqtab),
                    n_samples = colSums(seqtab > 0), tax, boot, sequence = seqs,
                    row.names = NULL, stringsAsFactors = FALSE)[ord, ]
  out$asv <- paste0("ASV", seq_len(nrow(out)))
  # deepest rank that received a name
  out$identified_to <- apply(out[, ranks], 1, function(r) {
    named <- which(!is.na(r)); if (length(named)) ranks[max(named)] else "Unassigned"
  })
  out$label <- ifelse(!is.na(out$Species), paste(out$Genus, out$Species),
                      ifelse(!is.na(out$Genus), paste0(out$Genus, " sp."),
                             paste0("Unidentified (", out$identified_to, ")")))
  rownames(out) <- NULL
  out
}


plot_top_taxa <- function(seqtab, asv_summary, top_n = 15) {
  rel <- seqtab / rowSums(seqtab)  # convert counts to proportions within each sample
  long <- data.frame(sample = rep(rownames(rel), times = ncol(rel)),
                     sequence = rep(colnames(rel), each = nrow(rel)),
                     prop = as.vector(rel)) %>%
    left_join(asv_summary[, c("sequence", "label")], by = "sequence") %>%
    group_by(sample, label) %>% summarise(prop = sum(prop), .groups = "drop")
  top <- long %>% group_by(label) %>% summarise(total = sum(prop)) %>%
    slice_max(total, n = top_n) %>% pull(label)
  long %>%
    mutate(label = ifelse(label %in% top, label, "Other")) %>%
    group_by(sample, label) %>% summarise(prop = sum(prop), .groups = "drop") %>%
    mutate(label = factor(label, levels = c(top, "Other"))) %>%
    ggplot(aes(sample, prop, fill = label)) +
    geom_col() +
    scale_y_continuous(labels = scales::percent) +
    labs(title = paste("Top", top_n, "taxa per sample"), x = NULL, y = "Share of reads", fill = NULL) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.text = element_text(face = "italic"))
}


plot_denoising_summary <- function(denoise_summary) {
  denoise_summary %>%
    pivot_longer(c(uniques, asvs), names_to = "stage", values_to = "n") %>%
    mutate(stage = factor(stage, c("uniques", "asvs"), c("Unique sequences", "ASVs (real variants)"))) %>%
    ggplot(aes(sample, n, fill = stage)) +
    geom_col(position = "dodge") +
    scale_y_log10() +
    scale_fill_manual(values = c("#B8C4D6", "#81B29A")) +
    labs(title = "Forward reads: unique sequences vs. inferred ASVs",
         x = NULL, y = "Count (log scale)", fill = NULL) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}


export_results <- function(seqtab, asv_summary, track, out_dir) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  id <- setNames(asv_summary$asv, asv_summary$sequence)
  counts <- seqtab[, asv_summary$sequence, drop = FALSE]
  colnames(counts) <- id[colnames(counts)]
  write.csv(asv_summary, file.path(out_dir, "asv_summary.csv"), row.names = FALSE)
  write.csv(counts, file.path(out_dir, "asv_counts.csv"))
  write.csv(track, file.path(out_dir, "read_tracking.csv"), row.names = FALSE)
  Biostrings::writeXStringSet(
    setNames(Biostrings::DNAStringSet(asv_summary$sequence), paste(asv_summary$asv, asv_summary$label)),
    file.path(out_dir, "asvs.fasta"))
  cat("Saved to", normalizePath(out_dir), ":\n")
  print(list.files(out_dir))
}

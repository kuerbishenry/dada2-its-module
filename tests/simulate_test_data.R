# Simulate a small paired-end ITS dataset (5 known "species", 3 samples, ~3% chimeras)
# plus a UNITE-format reference, for testing the notebook offline.
# Usage: Rscript tests/simulate_test_data.R tests/sim
suppressPackageStartupMessages(library(Biostrings))
set.seed(1)
args <- commandArgs(TRUE); out <- args[1]
dir.create(file.path(out, "raw"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "reference"), recursive = TRUE, showWarnings = FALSE)

rseq <- function(n) paste(sample(c("A","C","G","T"), n, TRUE), collapse = "")
rc <- function(s) as.character(reverseComplement(DNAString(s)))
fwd <- "ACCTGCGGAAGGATCA"        # BITS3 with R->A
rev <- "GAGATCCATTGCTAAAAGTT"    # B58S3 with R->A, Y->C, R->A
taxa <- data.frame(
  name = c("Fusarium_graminearum","Alternaria_tenuissima","Naganishia_albida","Podila_humilis","Saitoella_complicata"),
  phylum = c("Ascomycota","Ascomycota","Basidiomycota","Mortierellomycota","Ascomycota"),
  len = c(140, 180, 230, 300, 380))
its <- vapply(taxa$len, rseq, "")
adapter <- "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
readlen <- 250

mkread <- function(s) {
  s <- substr(paste0(s, adapter), 1, readlen)
  q <- pmin(40, pmax(2, round(38 - seq_len(readlen) * 0.05 + rnorm(readlen, 0, 2))))
  b <- strsplit(s, "")[[1]]
  err <- runif(readlen) < 10^(-q/10)
  b[err] <- vapply(b[err], function(x) sample(setdiff(c("A","C","G","T"), x), 1), "")
  list(seq = paste(b, collapse = ""), qual = rawToChar(as.raw(q + 33)))
}

for (smp in c("SampleA","SampleB","SampleC")) {
  props <- prop.table(runif(nrow(taxa), 0.2, 1))
  n <- 3000
  who <- sample(seq_len(nrow(taxa)), n, TRUE, props)
  r1 <- r2 <- character(0); q1 <- q2 <- character(0); ids <- character(0)
  for (i in seq_len(n)) {
    ins <- its[who[i]]
    if (runif(1) < 0.03) {  # chimera
      other <- its[sample(setdiff(seq_len(nrow(taxa)), who[i]), 1)]
      ins <- paste0(substr(ins, 1, nchar(ins) %/% 2), substr(other, nchar(other) %/% 2 + 1, nchar(other)))
    }
    amp <- paste0(fwd, ins, rc(rev))
    a <- mkread(amp); b <- mkread(rc(amp))
    ids[i] <- sprintf("@%s.%d %d length=%d", smp, i, i, readlen)
    r1[i] <- a$seq; q1[i] <- a$qual; r2[i] <- b$seq; q2[i] <- b$qual
  }
  w <- function(f, s, q) { con <- gzfile(f, "w"); writeLines(c(rbind(ids, s, "+", q)), con); close(con) }
  w(file.path(out, "raw", paste0(smp, "_1.fastq.gz")), r1, q1)
  w(file.path(out, "raw", paste0(smp, "_2.fastq.gz")), r2, q2)
}

# UNITE-style reference: true taxa (2 reps each, slight variants) + decoys
hdr <- function(nm, ph, k) {
  g <- sub("_.*", "", nm)
  sprintf(">%s|AB%06d|SH%07d.10FU|reps|k__Fungi;p__%s;c__%s_cls;o__%s_ord;f__%s_fam;g__%s;s__%s",
          nm, k, k, ph, ph, g, g, g, nm)
}
lines <- character(0); k <- 1
for (i in seq_len(nrow(taxa))) for (r in 1:2) {
  s <- its[i]; pos <- sample(nchar(s), 2); for (p in pos) substr(s, p, p) <- sample(c("A","C","G","T"), 1)
  lines <- c(lines, hdr(taxa$name[i], taxa$phylum[i], k), s); k <- k + 1
}
for (j in 1:20) { lines <- c(lines, hdr(sprintf("Decoyus_sp%d", j), "Ascomycota", k), rseq(250)); k <- k + 1 }
writeLines(lines, file.path(out, "reference", "unite_test.fasta"))
cat("done\n")

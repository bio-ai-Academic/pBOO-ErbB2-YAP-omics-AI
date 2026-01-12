############################################################
## RNA-seq preprocessing & quality control (FastQC + Trimmomatic + MultiQC)
## Input : paired-end Illumina FASTQ(.gz)
## Output: cleaned FASTQ, FastQC reports, MultiQC report,
##         and QC summary tables/plots generated in R
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(ggplot2)
})

## ----------------------------
## 0) Project paths and tool locations
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

raw_fastq_dir   <- file.path(project_dir, "data", "fastq_raw")
clean_fastq_dir <- file.path(project_dir, "data", "fastq_clean")

fastqc_raw_dir   <- file.path(project_dir, "qc", "fastqc_raw")
fastqc_clean_dir <- file.path(project_dir, "qc", "fastqc_clean")
multiqc_dir      <- file.path(project_dir, "qc", "multiqc")

## External tools (edit to your local installation if not on PATH)
fastqc_bin  <- "fastqc"
multiqc_bin <- "multiqc"
java_bin    <- "java"

trimmomatic_jar <- "D:/tools/Trimmomatic-0.39/trimmomatic-0.39.jar"
adapters_fa     <- "D:/tools/Trimmomatic-0.39/adapters/TruSeq3-PE.fa"

threads <- 8

## Trimmomatic steps
trimmomatic_steps <- c(
  sprintf("ILLUMINACLIP:%s:2:30:10", adapters_fa),
  "LEADING:3",
  "TRAILING:3",
  "SLIDINGWINDOW:4:15",
  "MINLEN:36"
)

## ----------------------------
## 1) Create required directories
## ----------------------------
dir.create(raw_fastq_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(clean_fastq_dir, recursive = TRUE, showWarnings = FALSE)

dir.create(fastqc_raw_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(fastqc_clean_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(multiqc_dir,      recursive = TRUE, showWarnings = FALSE)

## ----------------------------
## 2) Build a paired-end sample sheet (auto-detect R1/R2)
## ----------------------------
fastq_all <- list.files(raw_fastq_dir, pattern = "(fastq|fq)\\.gz$", full.names = TRUE)
stopifnot(length(fastq_all) > 0)

is_r1 <- str_detect(basename(fastq_all), "(^|_)R?1(_|\\.)|_1\\.")
is_r2 <- str_detect(basename(fastq_all), "(^|_)R?2(_|\\.)|_2\\.")

r1_files <- fastq_all[is_r1]
r2_files <- fastq_all[is_r2]

make_key <- function(x) {
  basename(x) %>%
    str_replace("_R?1(_001)?", "_") %>%
    str_replace("_R?2(_001)?", "_") %>%
    str_replace("_1\\.", "_.") %>%
    str_replace("_2\\.", "_.") %>%
    str_replace("\\.(fastq|fq)\\.gz$", "") %>%
    str_replace("_$", "")
}

dt_r1 <- data.table(r1 = r1_files, key = vapply(r1_files, make_key, character(1)))
dt_r2 <- data.table(r2 = r2_files, key = vapply(r2_files, make_key, character(1)))

samples <- merge(dt_r1, dt_r2, by = "key", all = FALSE)
setnames(samples, "key", "sample_id")
setorder(samples, sample_id)

stopifnot(nrow(samples) > 0)

fwrite(samples, file.path(project_dir, "sample_sheet_fastq.tsv"), sep = "\t")

## ----------------------------
## 3) Run FastQC on raw FASTQ
## ----------------------------
run_fastqc <- function(fq_paths, out_dir, threads = 8) {
  cmd  <- fastqc_bin
  args <- c("-t", threads, "-o", out_dir, fq_paths)
  message("[FastQC] ", cmd, " ", paste(args, collapse = " "))
  system2(cmd, args = args)
}

run_fastqc(samples$r1, fastqc_raw_dir, threads)
run_fastqc(samples$r2, fastqc_raw_dir, threads)

## ----------------------------
## 4) Run Trimmomatic PE
## ----------------------------
make_trim_outputs <- function(sample_id) {
  list(
    r1_paired   = file.path(clean_fastq_dir, paste0(sample_id, "_R1_paired.fq.gz")),
    r1_unpaired = file.path(clean_fastq_dir, paste0(sample_id, "_R1_unpaired.fq.gz")),
    r2_paired   = file.path(clean_fastq_dir, paste0(sample_id, "_R2_paired.fq.gz")),
    r2_unpaired = file.path(clean_fastq_dir, paste0(sample_id, "_R2_unpaired.fq.gz"))
  )
}

run_trimmomatic_pe <- function(r1, r2, out, threads = 8, steps = trimmomatic_steps) {
  cmd <- java_bin
  args <- c(
    "-Xmx8g", "-jar", trimmomatic_jar,
    "PE", "-threads", threads,
    "-phred33",
    r1, r2,
    out$r1_paired, out$r1_unpaired,
    out$r2_paired, out$r2_unpaired,
    steps
  )
  message("[Trimmomatic] ", cmd, " ", paste(args, collapse = " "))
  system2(cmd, args = args)
}

trim_manifest <- samples[, {
  outs <- make_trim_outputs(sample_id)
  list(
    r1_clean = outs$r1_paired,
    r2_clean = outs$r2_paired,
    r1_unpaired = outs$r1_unpaired,
    r2_unpaired = outs$r2_unpaired
  )
}, by = sample_id]

for (i in seq_len(nrow(samples))) {
  sid  <- samples$sample_id[i]
  outs <- make_trim_outputs(sid)

  run_trimmomatic_pe(
    r1 = samples$r1[i],
    r2 = samples$r2[i],
    out = outs,
    threads = threads,
    steps = trimmomatic_steps
  )
}

fwrite(trim_manifest, file.path(project_dir, "sample_sheet_fastq_clean.tsv"), sep = "\t")

## ----------------------------
## 5) Run FastQC on cleaned FASTQ
## ----------------------------
run_fastqc(trim_manifest$r1_clean, fastqc_clean_dir, threads)
run_fastqc(trim_manifest$r2_clean, fastqc_clean_dir, threads)

## ----------------------------
## 6) Run MultiQC to aggregate FastQC results
## ----------------------------
run_multiqc <- function(in_dirs, out_dir) {
  cmd  <- multiqc_bin
  args <- c(in_dirs, "-o", out_dir, "--force")
  message("[MultiQC] ", cmd, " ", paste(args, collapse = " "))
  system2(cmd, args = args)
}

run_multiqc(c(fastqc_raw_dir, fastqc_clean_dir), multiqc_dir)

## ----------------------------
## 7) Parse FastQC outputs (fastqc_data.txt inside *_fastqc.zip)
## ----------------------------
read_fastqc_zip <- function(zip_file) {
  stopifnot(file.exists(zip_file))
  tmp <- tempfile("fastqc_unzip_")
  dir.create(tmp, showWarnings = FALSE)
  unzip(zip_file, exdir = tmp)

  qc_folder <- list.dirs(tmp, recursive = FALSE, full.names = TRUE)[1]
  fastqc_txt <- file.path(qc_folder, "fastqc_data.txt")
  stopifnot(file.exists(fastqc_txt))

  lines <- readLines(fastqc_txt, warn = FALSE)

  ## Basic Statistics block
  bs_idx <- grep("^>>Basic Statistics", lines)
  stopifnot(length(bs_idx) == 1)

  end_idx <- grep("^>>END_MODULE", lines)
  bs_end <- end_idx[end_idx > bs_idx][1]

  bs_lines <- lines[(bs_idx + 1):(bs_end - 1)]
  bs_lines <- bs_lines[bs_lines != ""]
  bs_kv <- tstrsplit(bs_lines, "\t", fixed = TRUE)
  dt_basic <- data.table(field = bs_kv[[1]], value = bs_kv[[2]])

  ## Module statuses
  mod_lines <- lines[str_detect(lines, "^>>") & !str_detect(lines, "^>>END_MODULE")]
  mod_split <- tstrsplit(mod_lines, "\t", fixed = TRUE)
  dt_mod <- data.table(module = mod_split[[1]], status = mod_split[[2]])
  dt_mod[, module := str_replace(module, "^>>", "")]

  list(basic = dt_basic, modules = dt_mod)
}

parse_fastqc_batch <- function(zip_files, stage = c("raw", "clean")) {
  stage <- match.arg(stage)

  basic_list <- vector("list", length(zip_files))
  mod_list   <- vector("list", length(zip_files))

  for (i in seq_along(zip_files)) {
    zf <- zip_files[i]
    sample_name <- basename(zf) %>%
      str_replace("_fastqc\\.zip$", "")

    res <- read_fastqc_zip(zf)

    dt_b <- copy(res$basic)
    dt_b[, sample := sample_name]
    dt_b[, stage := stage]

    dt_m <- copy(res$modules)
    dt_m[, sample := sample_name]
    dt_m[, stage := stage]

    basic_list[[i]] <- dt_b
    mod_list[[i]]   <- dt_m
  }

  list(
    basic = rbindlist(basic_list, use.names = TRUE, fill = TRUE),
    modules = rbindlist(mod_list, use.names = TRUE, fill = TRUE)
  )
}

zip_raw   <- list.files(fastqc_raw_dir,   pattern = "_fastqc\\.zip$", full.names = TRUE)
zip_clean <- list.files(fastqc_clean_dir, pattern = "_fastqc\\.zip$", full.names = TRUE)

stopifnot(length(zip_raw) > 0, "No FastQC zip files found for raw data.")
stopifnot(length(zip_clean) > 0, "No FastQC zip files found for cleaned data.")

qc_raw   <- parse_fastqc_batch(zip_raw,   "raw")
qc_clean <- parse_fastqc_batch(zip_clean, "clean")

qc_basic  <- rbindlist(list(qc_raw$basic,   qc_clean$basic),   use.names = TRUE, fill = TRUE)
qc_module <- rbindlist(list(qc_raw$modules, qc_clean$modules), use.names = TRUE, fill = TRUE)

dir.create(file.path(project_dir, "qc"), showWarnings = FALSE, recursive = TRUE)
fwrite(qc_basic,  file.path(project_dir, "qc", "fastqc_basic_statistics.tsv"), sep = "\t")
fwrite(qc_module, file.path(project_dir, "qc", "fastqc_module_status.tsv"),    sep = "\t")

## ----------------------------
## 8) Summarize key modules (fail/warn/pass) and plot raw vs clean
## ----------------------------
key_modules <- c(
  "Per base sequence quality",
  "Per sequence quality scores",
  "Per base sequence content",
  "Per sequence GC content",
  "Sequence Duplication Levels",
  "Overrepresented sequences",
  "Adapter Content",
  "Kmer Content"
)

qc_key_summary <- qc_module[module %in% key_modules,
  .(
    n_fail = sum(status == "fail"),
    n_warn = sum(status == "warn"),
    n_pass = sum(status == "pass")
  ),
  by = .(stage, module)
][order(module, stage)]

fwrite(qc_key_summary, file.path(project_dir, "qc", "fastqc_keymodule_summary.tsv"), sep = "\t")

p_fail <- ggplot(qc_key_summary, aes(x = module, y = n_fail, group = stage)) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(title = "FastQC key modules: Fail counts (raw vs clean)", x = NULL, y = "Fail count")

p_warn <- ggplot(qc_key_summary, aes(x = module, y = n_warn, group = stage)) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(title = "FastQC key modules: Warn counts (raw vs clean)", x = NULL, y = "Warn count")

ggsave(file.path(project_dir, "qc", "fastqc_fail_compare.png"), p_fail, width = 10, height = 5, dpi = 300)
ggsave(file.path(project_dir, "qc", "fastqc_warn_compare.png"), p_warn, width = 10, height = 5, dpi = 300)

## ----------------------------
## 9) Summarize basic stats (reads / %GC / length) and plot
## ----------------------------
extract_field <- function(dt, field_name) {
  dt[field == field_name, .(sample, stage, value)]
}

to_numeric <- function(x) as.numeric(str_replace_all(x, "[^0-9\\.\\-]", ""))

dt_reads <- extract_field(qc_basic, "Total Sequences")
dt_gc    <- extract_field(qc_basic, "%GC")
dt_len   <- extract_field(qc_basic, "Sequence length")

dt_reads[, value := to_numeric(value)]
dt_gc[,    value := to_numeric(value)]
dt_len[,   value := to_numeric(value)]

dt_reads[, metric := "Total Sequences"]
dt_gc[,    metric := "%GC"]
dt_len[,   metric := "Sequence length"]

qc_basic_key <- rbindlist(list(dt_reads, dt_gc, dt_len), use.names = TRUE, fill = TRUE)
fwrite(qc_basic_key, file.path(project_dir, "qc", "fastqc_key_statistics.tsv"), sep = "\t")

p_basic <- ggplot(qc_basic_key, aes(x = stage, y = value)) +
  geom_boxplot() +
  facet_wrap(~ metric, scales = "free_y", ncol = 3) +
  labs(title = "FastQC basic statistics (raw vs clean)", x = NULL, y = NULL)

ggsave(file.path(project_dir, "qc", "fastqc_key_statistics_compare.png"),
       p_basic, width = 12, height = 4, dpi = 300)

## ----------------------------
## 10) Final messages
## ----------------------------
message("\n=== Completed ===")
message("Clean FASTQ directory: ", clean_fastq_dir)
message("FastQC (raw) output:  ", fastqc_raw_dir)
message("FastQC (clean) output:", fastqc_clean_dir)
message("MultiQC output:       ", multiqc_dir)
message("R QC tables/plots:    ", file.path(project_dir, "qc"))
message("Key plots: fastqc_fail_compare.png / fastqc_warn_compare.png / fastqc_key_statistics_compare.png")

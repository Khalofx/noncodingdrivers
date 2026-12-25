# Base R and sha256sum. Never fit a caller here.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
source(file.path(root, "bin", "adwgs_audit.R"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
m <- tempfile()
e <- tempfile()
pos <- seq_len(42) + 1000L
write.table(data.frame(chr = "chr10", pos1 = pos, pos2 = pos, ref = "A",
                       alt = "C", patient = paste0("demo", pos)),
            m, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines("chr10\t1001\t1003\tX", e)
reject <- function(mut, bed, hyper = 30, shard = 5000L) {
  err <- tryCatch(ad_frozen_inputs(mut, bed, hyper, shard), error = identity)
  stopifnot(inherits(err, "error"),
            identical(conditionMessage(err), "Unrecognized frozen audit configuration"))
}
reject(m, e)
# Verify the actual entry point stops before loading either package. Even
# setting the environment flag and matching the table shape is insufficient.
newdir <- tempfile()
out <- tempfile(fileext = ".tsv")
logfile <- tempfile()
rc <- system2(file.path(R.home("bin"), "Rscript"),
              c("--vanilla", shQuote(file.path(root, "bin", "run_activedriverwgs.R")),
                "--mutations", shQuote(m), "--elements", shQuote(e), "--out", shQuote(out),
                "--audit-dir", shQuote(newdir)),
              env = "D82_AUDIT=synthetic", stdout = logfile, stderr = logfile)
stopifnot(rc != 0L, !file.exists(newdir), !file.exists(out),
          any(grepl("Unrecognized frozen audit configuration", readLines(logfile), fixed = TRUE)))
cat("PASS fabricated 42-row fixture rejected by helper and wrapper before dispatch\n")

# Optional positive checks require a separately authorized private fixture root.
if (length(args)) {
  controls <- c("different_forward_shards", "different_forward_empty")
  arms <- c(as.vector(outer(c("different", "same", "single"),
                            c("forward", "reverse"), paste, sep = "_")))
  arms <- c(paste0(arms, "_30"), paste0(arms, "_Inf"), controls)
  for (arm in arms) {
    path <- file.path(args[1], arm)
    mut <- file.path(path, "mutations.tsv")
    bed <- file.path(path, "elements.bed")
    config <- read.delim(file.path(path, "arm.tsv"))
    frozen <- ad_frozen_inputs(mut, bed, config$hyper, config$shard_size)
    stopifnot(identical(frozen$mutations, read.delim(mut, stringsAsFactors = FALSE)),
              identical(frozen$elements, read.delim(bed, header = FALSE, stringsAsFactors = FALSE)))
  }
  first <- file.path(args[1], "different_forward_30")
  mut <- file.path(first, "mutations.tsv")
  bed <- file.path(first, "elements.bed")
  extended <- file.path(args[1], "different_forward_empty", "elements.bed")
  other <- file.path(args[1], "same_forward_30", "mutations.tsv")
  reject(other, extended)
  reject(other, bed, 30, 1L)
  reject(mut, extended, Inf)
  reject(mut, bed, 30, 2L)
  reject(mut, bed, 25)
  # Use copies. Confirm parsing never depends on reading the same path twice.
  stopifnot(file.copy(mut, m, overwrite = TRUE), file.copy(bed, e, overwrite = TRUE))
  before <- ad_frozen_inputs(m, e, 30, 5000L)
  lines <- readLines(mut)
  lines[c(30, 31)] <- lines[c(31, 30)]
  writeLines(lines, m)
  reject(m, bed)
  lines <- readLines(mut)
  lines[2] <- sub("[^\t]+$", "another_donor", lines[2])
  writeLines(lines, m)
  reject(m, bed)
  lines <- readLines(bed)
  lines[1] <- paste0(lines[1], "_changed")
  writeLines(lines, e)
  reject(mut, e)
  stopifnot(identical(before$mutations, read.delim(mut, stringsAsFactors = FALSE)),
            identical(before$elements, read.delim(bed, header = FALSE, stringsAsFactors = FALSE)))
  cat("PASS 14 frozen configurations, 8 pairing, parameter and content rejections, immutable reads\n")
}

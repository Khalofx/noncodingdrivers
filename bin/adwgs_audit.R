# Synthetic, single-worker diagnostic only. A replay never replaces a fit.
# All probabilities, including the wrapper's pooled values, come from the
# existing caller and wrapper. The parent process must check stderr and exit.
ad_write <- function(log, name, data, append = FALSE) {
  path <- file.path(log$dir, name)
  # Preserve binary double round-trip precision in sidecars. Do not touch the
  # caller's print options, which could influence downstream formatting.
  for (k in names(data)) {
    if (is.double(data[[k]])) data[[k]] <- sprintf("%.17g", data[[k]])
  }
  write.table(data, path, sep = "\t", append = append && file.exists(path), quote = FALSE,
              row.names = FALSE, col.names = !append || !file.exists(path))
}

ad_clean <- function(s) trimws(gsub("[\r\n\t]+", " ", paste(s, collapse = " ")))

ad_hash <- function(path) {
  ans <- system2("sha256sum", shQuote(path), stdout = TRUE)
  stopifnot(is.null(attr(ans, "status")), length(ans) == 1L)
  substr(ans, 1L, 64L)
}

ad_contig <- function(genome, chrom, n) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeChar(as.character(BSgenome::getSeq(genome, chrom, start = 1, end = n)),
            tmp, eos = NULL, useBytes = TRUE)
  ad_hash(tmp)
}

ad_audit_start <- function(dir) {
  if (!nzchar(dir) || file.exists(dir) || !dir.create(dir, mode = "0700"))
    stop("Require a new audit directory")
  log <- new.env(parent = emptyenv())
  log$dir <- dir
  log$seq <- 0L
  log$current <- NA_integer_
  log$phase <- "STARTUP"
  record <- function(cnd) {
    ad_write(log, "conditions.tsv", data.frame(
      attempt = log$current, phase = log$phase, kind = class(cnd)[1],
      call = ad_clean(deparse(conditionCall(cnd))), message = ad_clean(conditionMessage(cnd))
    ), append = TRUE)
    if (inherits(cnd, "warning") &&
        grepl("converg|singular|non-finite|fitted|stack imbalance|memory|corrupt",
              conditionMessage(cnd), ignore.case = TRUE))
      stop("Unsafe warning during synthetic replay")
  }
  globalCallingHandlers(warning = record, message = record, error = record)
  options(warn = 1)
  lock <- Sys.getenv("D82_GENOME_LOCK")
  stopifnot(file.exists(lock),
            ad_hash(lock) == "33ecd5e39d8ac173eb74e33e72d9a7663da159c5a756b610ef5b5ee0da88548f")
  dictionary <- read.delim(lock, stringsAsFactors = FALSE)
  stopifnot(identical(dictionary$contig, paste0("chr", 1:22)),
            all(dictionary$p14_sha256 == dictionary$BSgenome_1.4.5))
  if (any(c("BSgenome.Hsapiens.UCSC.hg38", "ActiveDriverWGS") %in% loadedNamespaces()))
    stop("A fresh R process is required")
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(ActiveDriverWGS)
  library(GenomicRanges)
  log$genome <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens
  stopifnot(packageVersion("ActiveDriverWGS") == "1.2.1",
            packageVersion("BSgenome.Hsapiens.UCSC.hg38") == "1.4.5",
            packageVersion("BSgenome") == "1.78.0",
            packageVersion("GenomicRanges") == "1.62.1",
            all(seqlengths(log$genome)[dictionary$contig] == dictionary$length))
  writeLines(capture.output(sessionInfo()), file.path(dir, "session.txt"))

  # Within an identical locked image a prior full digest receipt may be
  # reused for unexercised chromosomes only. Rehash chr10 on every launch.
  receipt <- Sys.getenv("D82_IDENTITY_RECEIPT")
  if (nzchar(receipt)) {
    stopifnot(file.exists(receipt))
    previous <- read.delim(receipt, stringsAsFactors = FALSE)
    stopifnot(identical(previous$contig, dictionary$contig),
              identical(previous$sha256, dictionary$p14_sha256),
              all(previous$source == "FRESH"))
  }
  log$phase <- "IDENTITY"
  for (i in seq_len(nrow(dictionary))) {
    chrom <- dictionary$contig[i]
    fresh <- !nzchar(receipt) || chrom == "chr10"
    sha <- if (fresh) ad_contig(log$genome, chrom, dictionary$length[i]) else previous$sha256[i]
    ad_write(log, "identity.tsv", data.frame(
      contig = chrom, sha256 = sha, source = if (fresh) "FRESH" else "PINNED"
    ), append = TRUE)
    stopifnot(sha == dictionary$p14_sha256[i])
  }
  log$phase <- "INPUT"
  log
}

ad_audit_input <- function(log, m, elements_file) {
  e <- read.delim(elements_file, header = FALSE, stringsAsFactors = FALSE)
  # This diagnostic has no production profile. Reject inputs outside the
  # locked SNV fixture, including unsupported duplicate or malformed rows.
  stopifnot(nrow(m) == 42L, !anyNA(m), !anyDuplicated(m), all(m$chr == "chr10"),
            all(m$pos1 == m$pos2), all(m$pos1 > 1),
            all(m$ref %in% c("A", "C", "G", "T")), all(m$ref != m$alt),
            all(m$alt %in% c("A", "C", "G", "T")),
            ncol(e) == 4L, !anyNA(e), !anyDuplicated(e), all(e[[1]] == "chr10"),
            all(e[[2]] > 1), all(e[[2]] <= e[[3]]))
  tri <- unname(as.character(BSgenome::getSeq(
    log$genome, m$chr, start = m$pos1 - 1L, end = m$pos1 + 1L
  )))
  stopifnot(all(grepl("^[ACGT]{3}$", tri)), all(substr(tri, 2, 2) == m$ref))
  ad_write(log, "inputs.tsv", data.frame(ordinal = seq_len(nrow(m)), m, trimer = tri))
  ad_write(log, "supplied.tsv", e)
}

ad_audit_prepare <- function(log, e, skipped, m, hyper) {
  ids <- c(unique(e$id), skipped)
  ad_write(log, "eligibility.tsv", data.frame(
    id = ids, state = ifelse(ids %in% skipped, "EMPTY_WINDOW", "ADMITTED")
  ))
  log$phase <- "FORMAT"
  a <- ActiveDriverWGS::format_muts(m, log$genome, filter_hyper_MB = hyper)
  stopifnot(nrow(m) == nrow(a), all(a$patient == m$patient), all(a$pos1 == m$pos1))
  ad_write(log, "formatted.tsv", a)
  log$maf <- GRanges(a$chr, IRanges(a$pos1, a$pos2), mcols = a[, c("patient", "tag")])
}

ad_begin <- function(log, ids, role, shard, parent = NA_integer_) {
  log$seq <- log$seq + 1L
  log$current <- log$seq
  log$phase <- role
  rows <- data.frame(attempt = log$current, parent = parent, shard = shard,
                     role = role, id = ids, state = "START", error = "")
  ad_write(log, "attempts.tsv", rows, TRUE)
  list(number = log$current, rows = rows, role = role)
}

ad_end <- function(log, call, result) {
  rows <- call$rows
  if (inherits(result, "adwgs_err")) {
    rows$state <- "ERROR"
    rows$error <- ad_clean(result$msg)
  } else {
    rows$state <- "OK"
    name <- if (call$role == "DIRECT") "raw.tsv" else "native.tsv"
    saveRDS(result, file.path(log$dir, sprintf("attempt-%d.rds", call$number)))
    stopifnot(is.data.frame(result), !anyDuplicated(result$id),
              setequal(rows$id, result$id))
    ad_write(log, name, data.frame(attempt = call$number, result), TRUE)
  }
  ad_write(log, "attempts.tsv", rows, TRUE)
  log$current <- NA_integer_
  log$phase <- "WRAPPER"
}

ad_direct <- function(log, e, shard, window) {
  el <- GRanges(e$chr, IRanges(e$start, e$end), mcols = e$id)
  for (id in unique(e$id)) {
    call <- ad_begin(log, id, "DIRECT", shard)
    result <- tryCatch(
      ActiveDriverWGS::ADWGS_test(
        id = id, gr_element_coords = el, gr_site_coords = GRanges(),
        gr_maf = log$maf, win_size = window, this_genome = log$genome
      ),
      error = function(e) structure(list(msg = conditionMessage(e)), class = "adwgs_err"))
    ad_end(log, call, result)
  }
}

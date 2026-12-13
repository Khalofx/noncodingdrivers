#!/usr/bin/env Rscript
# COMBINE_PVALUES: combine per-caller element p-values using published packages only.
#   EBM  : EmpiricalBrownsMethod (Poole et al. 2016). The covariance of each pair of combined
#          callers comes from calculateCovariances() on the p-values of the elements both callers
#          tested (per cohort, at least 3 elements); each multi-caller element is combined with
#          combinePValues() on the covariances of the callers that tested it; one-caller elements
#          pass through unchanged. A pair in which one caller's p-values are identical over the
#          shared elements has covariance 0. A pair that tested 1 or 2 elements in common has no
#          estimate: --method ebm stops, --method acat writes ebm_p = NA for the elements that
#          need the pair.
#   ACAT : ACAT package (Liu & Xie 2020; github.com/yaowuliu/ACAT @ e737d7d, GPL-3, installed
#          in the image, never vendored here). Inputs with p == 1 are removed before combining
#          (the authors' ACAT-V convention); an element whose inputs are all 1 gets acat_p = 1.
#   RRA  : RobustRankAggreg::rhoScores (Kolde et al. 2012) on per-caller normalised ranks.
#   BH   : stats::p.adjust(method = "BH"). --fdr-scope cohort: over all elements of the cohort.
#          --fdr-scope class (needs --classes, a table element_id, element_class): within each
#          element class of the cohort, for ebm_q, acat_q and rra_q, as PCAWG controlled the FDR
#          within each element type (Rheinbay et al. 2020, Supplementary Information section 8).
#          Without --fdr-scope the scope is class when --classes is given, else cohort; class scope
#          without a table falls back to cohort with a warning. Four columns close the table:
#          element_class (NA without a table), fdr_scope, n_class_tested (elements with a p-value
#          of the chosen combination in the element's Benjamini-Hochberg list) and
#          consensus_q_pooled (Benjamini-Hochberg of the chosen combination over all elements).
#          The callers' own q_<caller> columns are never changed.
#   votes: number of callers with their own q <= --fdr (descriptive only).
#   caller support: n_nominal_callers = combined callers with p < 0.05 on their own;
#          caller_support = all_callers | some_callers | one_caller | no_caller (descriptive
#          only, roadmap D5; read next to is_consensus: a consensus element with one_caller is
#          carried by a single caller, one with no_caller by the combination alone).
# The only in-house logic is argument parsing, column selection and output formatting.
#
# Usage: combine_pvalues.R --input matched.tsv --out consensus.tsv [--method ebm|acat]
#                          [--fdr 0.1] [--skip-acat] [--versions versions.tsv]
#                          [--callers activedriverwgs,oncodrivefml]
#                          [--classes element_classes.tsv] [--fdr-scope class|cohort]
# Input: tab-separated, one row per element, an element_id column, one p_<caller> column per
# caller and optional q_<caller> columns. Other columns are carried through.
# --callers names the callers whose p-values are combined (the pipeline's --consensus_callers).
# Without it every p_<caller> column is combined. A named caller without a column did not run
# and is skipped; p_/q_ columns of callers not named are carried through unchanged (callers
# reported alongside). Every combined quantity (EBM, ACAT, RRA, BH, n_tested_callers,
# vote_count, n_nominal_callers, caller_support) and the row set (elements tested by at least one combined caller) use the
# combined callers only, in the column order of the input table.

args <- commandArgs(trailingOnly = TRUE)
opt  <- list(input = NULL, out = NULL, method = "ebm", fdr = "0.1", skip_acat = FALSE,
             versions = "combinepvalues.versions.tsv", callers = NULL, classes = NULL, fdr_scope = NULL)
i <- 1
while (i <= length(args)) {
    key <- gsub("-", "_", sub("^--", "", args[i]))
    if (key == "skip_acat") { opt[["skip_acat"]] <- TRUE; i <- i + 1; next }
    opt[[key]] <- args[i + 1]
    i <- i + 2
}
fdr <- as.numeric(opt[["fdr"]])
if (is.null(opt[["input"]]) || is.null(opt[["out"]])) stop("--input and --out are required")
if (!opt[["method"]] %in% c("ebm", "acat")) stop("--method must be 'ebm' or 'acat'")
if (opt[["method"]] == "acat" && opt[["skip_acat"]]) stop("--method acat cannot be combined with --skip-acat")
scope <- opt[["fdr_scope"]]
if (is.null(scope)) scope <- if (is.null(opt[["classes"]])) "cohort" else "class"
if (!scope %in% c("class", "cohort")) stop("--fdr-scope must be 'class' or 'cohort'")

suppressPackageStartupMessages({
    library(EmpiricalBrownsMethod)
    library(RobustRankAggreg)
    if (!opt[["skip_acat"]]) library(ACAT)
})
pkgs <- c("EmpiricalBrownsMethod", "RobustRankAggreg", if (!opt[["skip_acat"]]) "ACAT")
writeLines(c(paste(pkgs, vapply(pkgs, function(p) as.character(packageVersion(p)), ""), sep = "\t"),
             if (opt[["skip_acat"]]) "ACAT\tnot used",
             paste("r-base", paste(R.version[["major"]], R.version[["minor"]], sep = "."), sep = "\t")),
           opt[["versions"]])

d <- read.delim(opt[["input"]], stringsAsFactors = FALSE, check.names = FALSE,
                na.strings = c("NA", ""), colClasses = c(element_id = "character"))
pcols <- grep("^p_", names(d), value = TRUE)
if (!is.null(opt[["callers"]])) {
    named <- strsplit(opt[["callers"]], ",", fixed = TRUE)[[1]]
    named <- named[nzchar(named)]
    if (length(named) == 0) stop("--callers is empty")
    # intersect() keeps the input column order, so the default set reproduces the run without --callers
    pcols <- intersect(pcols, paste0("p_", named))
    if (length(pcols) == 0) stop("none of the callers named by --callers (", opt[["callers"]], ") has a p_ column in ", opt[["input"]])
}
if (length(pcols) == 0) stop("no p_<caller> columns in ", opt[["input"]])
P <- as.matrix(d[, pcols, drop = FALSE])
storage.mode(P) <- "double"
tested <- rowSums(!is.na(P)) > 0
d <- d[tested, , drop = FALSE]
P <- P[tested, , drop = FALSE]
n_tested <- rowSums(!is.na(P))

# --- element classes and the scope of the Benjamini-Hochberg correction -------------------
element_class <- rep(NA_character_, nrow(d))
if (!is.null(opt[["classes"]])) {
    cl <- read.delim(opt[["classes"]], stringsAsFactors = FALSE, check.names = FALSE, quote = "",
                     colClasses = "character", na.strings = "")
    if (!all(c("element_id", "element_class") %in% names(cl))) {
        stop("the class table ", opt[["classes"]], " needs the columns element_id and element_class", call. = FALSE)
    }
    cl <- unique(cl[, c("element_id", "element_class")])
    if (anyNA(cl[["element_class"]])) stop("the class table ", opt[["classes"]], " has an empty element_class", call. = FALSE)
    odd <- unique(cl[["element_class"]][!grepl("^[A-Za-z0-9._@/+-]+$", cl[["element_class"]])])
    if (length(odd) > 0) {
        stop("class names may hold letters, digits and . _ @ / + - only; the class table ", opt[["classes"]], " has: ",
             paste(head(odd, 5), collapse = ", "), call. = FALSE)
    }
    twice <- unique(cl[["element_id"]][duplicated(cl[["element_id"]])])
    if (length(twice) > 0) {
        stop(sprintf("%d element(s) are listed with more than one class in %s (first: %s)", length(twice), opt[["classes"]],
                     paste(head(twice, 5), collapse = ", ")), call. = FALSE)
    }
    element_class <- cl[["element_class"]][match(d[["element_id"]], cl[["element_id"]])]
    missing_class <- d[["element_id"]][is.na(element_class)]
    if (scope == "class" && length(missing_class) > 0) {
        stop(sprintf(paste0("%d tested element(s) have no class in %s (first: %s). Add them to the table, or use ",
                            "--fdr-scope cohort (the pipeline's --fdr_scope cohort)."),
                     length(missing_class), opt[["classes"]], paste(head(missing_class, 5), collapse = ", ")), call. = FALSE)
    }
} else if (scope == "class") {
    message("WARNING: --fdr-scope class needs a class table (--classes). None was given: q-values are computed over all ",
            "elements of the cohort (fdr_scope = cohort).")
    scope <- "cohort"
}
# Benjamini-Hochberg in the chosen scope; NA p-values stay NA and are not counted (p.adjust)
bh_scope <- function(p) {
    if (scope == "cohort") return(p.adjust(p, method = "BH"))
    ave(p, element_class, FUN = function(x) p.adjust(x, method = "BH"))
}
first_p  <- apply(P, 1, function(v) v[!is.na(v)][1])
complete <- n_tested == ncol(P)
multi    <- n_tested > 1

# --- Empirical Brown ---------------------------------------------------------------------
# Covariance per pair of combined callers, from the elements both tested (at least min_shared).
ebm_p <- first_p
cv <- NULL
min_shared <- 3
if (ncol(P) > 1 && any(multi)) {
    caller <- sub("^p_", "", pcols)
    cv <- matrix(0, ncol(P), ncol(P), dimnames = list(pcols, pcols))
    unknown <- matrix(FALSE, ncol(P), ncol(P))
    no_estimate <- character(0)
    for (a in seq_len(ncol(P) - 1)) {
        for (b in (a + 1):ncol(P)) {
            both <- !is.na(P[, a]) & !is.na(P[, b])
            n_both <- sum(both)
            if (n_both == 0) next
            if (n_both < min_shared) {
                unknown[a, b] <- unknown[b, a] <- TRUE
                no_estimate <- c(no_estimate, sprintf("%s and %s (%d tested by both)", caller[a], caller[b], n_both))
                next
            }
            constant <- c(a, b)[c(length(unique(P[both, a])) == 1, length(unique(P[both, b])) == 1)]
            if (length(constant) > 0) {
                message(sprintf("NOTE: the p-values of %s are identical over the %d elements shared by %s and %s: covariance 0 for this pair.",
                                paste(caller[constant], collapse = " and "), n_both, caller[a], caller[b]))
                next
            }
            cv[a, b] <- cv[b, a] <- EmpiricalBrownsMethod:::calculateCovariances(rbind(P[both, a], P[both, b]))[1, 2]
        }
    }
    ebm_p[multi] <- vapply(which(multi), function(r) {
        k <- which(!is.na(P[r, ]))
        if (any(unknown[k, k])) return(NA_real_)
        EmpiricalBrownsMethod:::combinePValues(cv[k, k, drop = FALSE], P[r, k])
    }, 0)
    if (length(no_estimate) > 0) {
        msg <- paste0("Empirical Brown's method cannot estimate the dependence between ", paste(no_estimate, collapse = "; "),
                      ": at least ", min_shared, " elements tested by both callers are needed. Use --method acat (the pipeline's ",
                      "--combination_method acat), which needs no covariance estimate, or combine fewer callers (--consensus_callers).")
        if (opt[["method"]] == "ebm") stop(msg, call. = FALSE)
        message("WARNING: ", msg, " ebm_p and ebm_q are NA for ", sum(is.na(ebm_p)), " element(s).")
        cv <- NULL
    }
}

# --- ACAT (authors' package; p == 1 removed) ---------------------------------------------
acat_p <- rep(NA_real_, nrow(P))
if (!opt[["skip_acat"]]) {
    acat_p <- first_p
    acat_p[multi] <- vapply(which(multi), function(r) {
        v <- P[r, !is.na(P[r, ])]
        v <- v[v < 1]
        if (length(v) == 0) 1 else if (length(v) == 1) v else ACAT(v)
    }, 0)
}

# --- RRA ---------------------------------------------------------------------------------
norm_rank <- function(p) {
    r <- rep(NA_real_, length(p)); k <- !is.na(p)
    r[k] <- rank(p[k], ties.method = "average") / sum(k)
    r
}
R <- matrix(apply(P, 2, norm_rank), nrow = nrow(P), ncol = ncol(P))   # apply() drops the dimensions of a one-row or one-caller table
rra_score <- apply(R, 1, function(r) rhoScores(r[!is.na(r)]))

# --- BH, votes, selection ----------------------------------------------------------------
qcols <- intersect(sub("^p_", "q_", pcols), names(d))
votes <- if (length(qcols)) rowSums(as.matrix(d[, qcols, drop = FALSE]) <= fdr, na.rm = TRUE) else rep(0L, nrow(d))
# caller support (descriptive): combined callers nominally significant on their own; an untested
# caller (NA) is not nominal. With one combined caller the tiers are one_caller and no_caller.
nominal_p <- 0.05
n_nominal <- rowSums(P < nominal_p, na.rm = TRUE)
support   <- ifelse(n_nominal == 0, "no_caller",
             ifelse(n_nominal == 1, "one_caller",
             ifelse(n_nominal == ncol(P), "all_callers", "some_callers")))
out <- d
out[["n_tested_callers"]] <- n_tested
out[["ebm_p"]]     <- ebm_p
out[["ebm_q"]]     <- bh_scope(ebm_p)
out[["acat_p"]]    <- acat_p
out[["acat_q"]]    <- if (opt[["skip_acat"]]) NA_real_ else bh_scope(acat_p)
out[["rra_score"]] <- rra_score
out[["rra_q"]]     <- bh_scope(rra_score)
out[["vote_count"]] <- votes
sel_p <- if (opt[["method"]] == "ebm") out[["ebm_p"]] else out[["acat_p"]]
out[["combination_method"]] <- opt[["method"]]
out[["consensus_q"]]    <- if (opt[["method"]] == "ebm") out[["ebm_q"]] else out[["acat_q"]]
out[["consensus_rank"]] <- rank(sel_p, ties.method = "min")
out[["is_consensus"]]   <- ifelse(out[["consensus_q"]] < fdr, "True", "False")
out[["n_nominal_callers"]] <- n_nominal
out[["caller_support"]]    <- support
out[["element_class"]]     <- element_class
out[["fdr_scope"]]         <- scope
out[["n_class_tested"]]    <- if (scope == "cohort") sum(!is.na(sel_p)) else ave(as.integer(!is.na(sel_p)), element_class, FUN = sum)
out[["consensus_q_pooled"]] <- p.adjust(sel_p, method = "BH")
out <- out[order(out[["consensus_rank"]], out[["element_id"]]), , drop = FALSE]
write.table(out, opt[["out"]], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# EBM parameters per cohort, for MultiQC and the methods text
if (!is.null(cv)) {
    N <- ncol(P); Var <- 4 * N + 2 * sum(cv[lower.tri(cv)])
    cc <- Var / (4 * N); dfb <- 2 * (2 * N)^2 / Var
    if (dfb > 2 * N) { dfb <- 2 * N; cc <- 1 }
    params <- data.frame(callers = paste(pcols, collapse = ","), elements = nrow(P),
                         complete_elements = sum(complete), cov_offdiag_sum = sum(cv[lower.tri(cv)]),
                         brown_c = cc, brown_df = dfb)
    write.table(params, sub("\\.tsv$", ".ebm_parameters.tsv", opt[["out"]]), sep = "\t",
                quote = FALSE, row.names = FALSE)
}

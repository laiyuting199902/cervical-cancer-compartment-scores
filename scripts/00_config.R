#!/usr/bin/env Rscript
# Input paths, score construction and statistical helpers shared across analyses.

get_r6_paths <- function() {
  auto_root <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    f <- grep("^--file=", args, value = TRUE)
    if (length(f)) dirname(dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", f[1])), mustWork = FALSE))) else getwd()
  }, error = function(e) getwd())

  proj_r6 <- Sys.getenv("MTOR_R10_DIR", unset = Sys.getenv("MTOR_R9_DIR", unset = Sys.getenv("MTOR_R8_DIR", unset = Sys.getenv("MTOR_R7_DIR", unset = Sys.getenv("MTOR_R6_DIR", unset = Sys.getenv("MTOR_R5_DIR", unset = Sys.getenv("MTOR_R4_DIR", unset = "")))))))
  if (!nzchar(proj_r6)) {
    proj_r6 <- if (dir.exists(file.path(auto_root, "scripts"))) auto_root else getwd()
  }
  dl_root <- Sys.getenv("MTOR_DATA_ROOT", unset = Sys.getenv("MTOR_DATA_DOWNLOADS_DIR", unset = ""))
  if (!nzchar(dl_root) || !dir.exists(dl_root)) {
    stop("MTOR_DATA_ROOT (or MTOR_DATA_DOWNLOADS_DIR) must be set to an existing directory containing the public raw datasets.")
  }

  r1        <- file.path(dl_root, "cesc_specific_candidate_reboot_2026-07-28")
  r2        <- file.path(dl_root, "cesc_crt_mitoxy_2026-07-28")
  orth_path <- file.path(dl_root, "stad_sc_reboot_2026-07-27/candidate_discovery_v1/patient_level_lineage_screen/GSE235046_human_ortholog_evidence.tsv.gz")
  five_path <- file.path(r1, "data/frozen_inputs/gse235046_all_gene_evidence__GSE235046_all_genes_five_contrast_evidence.tsv.gz")

  for (d in c("results", "logs", "figures", "figures/qa", "cache", "ref_data",
              "submission_Human_Genomics/Figures",
              "submission_Human_Genomics/Graphical_Abstract",
              "submission_Human_Genomics/Additional_files")) {
    dir.create(file.path(proj_r6, d), showWarnings = FALSE, recursive = TRUE)
  }

  list(
    proj_r10  = proj_r6,
    proj_r9   = proj_r6,
    proj_r8   = proj_r6,
    proj_r7   = proj_r6,
    proj_r6   = proj_r6,
    proj_r5   = proj_r6,
    proj_r4   = proj_r6,
    dl_root   = dl_root,
    r1        = r1,
    r2        = r2,
    orth_path = orth_path,
    five_path = five_path,
    cache_dir = file.path(proj_r6, "cache"),
    ref_dir   = file.path(proj_r6, "ref_data"),
    res_dir   = file.path(proj_r6, "results"),
    fig_dir   = file.path(proj_r6, "figures"),
    log_dir   = file.path(proj_r6, "logs"),
    sub_dir   = file.path(proj_r6, "submission_Human_Genomics")
  )
}
get_r10_paths <- get_r6_paths
get_r9_paths <- get_r6_paths
get_r8_paths <- get_r6_paths
get_r7_paths <- get_r6_paths
get_r5_paths <- get_r6_paths
get_r4_paths <- get_r6_paths

norm_logcpm <- function(counts) {
  libs <- Matrix::colSums(counts)
  keep <- libs > 0
  counts <- counts[, keep, drop = FALSE]
  libs <- libs[keep]
  log2(sweep(as.matrix(counts), 2, libs, "/") * 1e6 + 1)
}

# Deduplicate HGNC alias pairs when both or either symbol is present
resolve_module_genes <- function(expr_rownames, genes, drop_pkm_alias_if_present = TRUE) {
  u <- unique(genes)
  if (drop_pkm_alias_if_present && ("PKM" %in% u) && ("PKM2" %in% u)) {
    if ("PKM" %in% expr_rownames) u <- setdiff(u, "PKM2")
    else if ("PKM2" %in% expr_rownames) u <- setdiff(u, "PKM")
  }
  intersect(u, expr_rownames)
}

score_raw <- function(expr_mat, mlist) {
  out <- matrix(NA_real_, nrow = ncol(expr_mat), ncol = length(mlist),
                dimnames = list(colnames(expr_mat), names(mlist)))
  for (m in names(mlist)) {
    g <- resolve_module_genes(rownames(expr_mat), mlist[[m]])
    if (length(g) < 2) next
    out[, m] <- colMeans(expr_mat[g, , drop = FALSE], na.rm = TRUE)
  }
  data.table::as.data.table(out, keep.rownames = "sample_id")
}

score_z <- function(expr_mat, mlist) {
  out <- matrix(NA_real_, nrow = ncol(expr_mat), ncol = length(mlist),
                dimnames = list(colnames(expr_mat), names(mlist)))
  for (m in names(mlist)) {
    g <- resolve_module_genes(rownames(expr_mat), mlist[[m]])
    if (length(g) < 2) next
    sub <- expr_mat[g, , drop = FALSE]
    sds <- apply(sub, 1, sd, na.rm = TRUE)
    sub <- sub[sds > 1e-8 & !is.na(sds), , drop = FALSE]
    if (nrow(sub) < 2) next
    out[, m] <- colMeans(t(scale(t(sub))), na.rm = TRUE)
  }
  data.table::as.data.table(out, keep.rownames = "sample_id")
}

# Exact two-sided mean sign-flip permutation test via meet-in-the-middle O(2^(n/2) log 2^(n/2))
# Exact for all n <= 30 (e.g., n = 25 evaluates all 33,554,432 states; NEVER falls back to Wilcoxon).
exact_signflip_p <- function(d, B_mc = 100000L, seed = 20261218L) {
  d <- as.numeric(d[!is.na(d)])
  n <- length(d)
  if (n == 0L) return(NA_real_)
  obs <- abs(sum(d))
  if (obs == 0) return(1.0)
  tol <- max(1e-11, obs * 1e-12)
  thresh <- obs - tol
  if (n <= 30L) {
    n1 <- floor(n / 2L)
    n2 <- n - n1
    s1 <- if (n1 > 0L) as.numeric(as.matrix(expand.grid(rep(list(c(-1, 1)), n1))) %*% d[1:n1]) else 0
    s2 <- sort(as.numeric(as.matrix(expand.grid(rep(list(c(-1, 1)), n2))) %*% d[(n1 + 1L):n]))
    n_ge <- length(s2) - findInterval(thresh - s1, s2, left.open = TRUE)
    n_le <- findInterval(-thresh - s1, s2, left.open = FALSE)
    return((sum(n_ge) + sum(n_le)) / (2^n))
  }
  set.seed(seed)
  signs <- matrix(sample(c(-1, 1), n * B_mc, replace = TRUE), nrow = B_mc, ncol = n)
  (sum(abs(as.numeric(signs %*% d)) >= thresh) + 1) / (B_mc + 1)
}

wilcox_signedrank_p <- function(d) {
  d <- as.numeric(d[!is.na(d)])
  if (length(d) < 2L) return(NA_real_)
  suppressWarnings(wilcox.test(d)$p.value)
}

sign_binom_p <- function(d) {
  d <- as.numeric(d[!is.na(d) & d != 0])
  if (length(d) == 0L) return(1.0)
  binom.test(sum(d > 0), length(d), p = 0.5)$p.value
}

capture_r_environment <- function(out_path) {
  pkgs <- c("data.table", "Matrix", "survival", "pROC", "timeROC", "ggplot2", "gridExtra", "ragg", "viridisLite", "RColorBrewer", "Rcpp")
  installed <- pkgs[sapply(pkgs, requireNamespace, quietly = TRUE)]
  dt <- data.table::data.table(
    component = c("R_version", "Platform", installed),
    version = c(R.version.string, R.version$platform, sapply(installed, function(p) as.character(packageVersion(p))))
  )
  data.table::fwrite(dt, out_path, sep = "\t")
}

print_runtime_footer <- function(script_label) {
  cat(sprintf("\n[%s] Completed at %s\n", script_label, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
  cat("R version:", R.version.string, "\n")
  pkgs <- intersect(c("data.table", "Matrix", "survival", "pROC", "timeROC", "ggplot2", "gridExtra", "ragg", "viridisLite", "RColorBrewer", "Rcpp"), loadedNamespaces())
  if (length(pkgs) > 0) {
    ver_str <- paste(sapply(pkgs, function(p) paste0(p, "=", as.character(packageVersion(p)))), collapse = ", ")
    cat("Loaded packages:", ver_str, "\n")
  }
}

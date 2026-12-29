#!/usr/bin/env Rscript
# Check longitudinal evaluability, cell-type composition and synthetic bulk decomposition.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

auto_proj <- tryCatch({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) dirname(dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", fa[1])), mustWork = FALSE))) else getwd()
}, error = function(e) getwd())
args <- commandArgs(trailingOnly = TRUE)
DATA_ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("MTOR_DATA_ROOT")
OUT_DIR   <- if (length(args) >= 2) args[2] else file.path(auto_proj, "independent_validation")
R7_ROOT   <- if (length(args) >= 3) args[3] else auto_proj
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

r1 <- file.path(DATA_ROOT, "cesc_specific_candidate_reboot_2026-07-28")
r2 <- file.path(DATA_ROOT, "cesc_crt_mitoxy_2026-07-28")

af1_p <- file.path(R7_ROOT, "submission_Human_Genomics/Additional_files/Additional_file_1_Frozen_Gene_Modules.csv")
if (file.exists(af1_p)) {
  af1 <- fread(af1_p)
  get_mod <- function(m) unique(af1[record_type == "Module_Registry" & module_or_screen == m, human_symbol])
} else {
  af1 <- fread(file.path(R7_ROOT, "results/01_frozen_gene_modules.tsv"))
  get_mod <- function(m) unique(af1[module == m, human_symbol])
}
core_mods <- list(
  A = setdiff(get_mod("mTORC1_MetabCore"), "PKM2"),
  M = get_mod("Mtx_Mac"),
  K = get_mod("Mac_Marker"),
  E = get_mod("Mtx_Epi")
)

exact_signflip_p <- function(v) {
  v <- as.numeric(v[!is.na(v)])
  t_dist <- 0
  for (x in v) t_dist <- c(t_dist + x, t_dist - x)
  mean(abs(t_dist) >= abs(sum(v)) - 1e-10)
}

logcpm_mat <- function(cnt) {
  cs <- colSums(cnt); cs[cs == 0] <- NA_real_
  log2(1 + sweep(as.matrix(cnt), 2, cs, "/") * 1e6)
}

score_pb <- function(cnt, mods = core_mods) {
  lc <- logcpm_mat(cnt)
  res <- data.table(pb_id = colnames(lc))
  for (nm in names(mods)) {
    gs <- intersect(mods[[nm]], rownames(lc))
    res[[nm]] <- colMeans(lc[gs, , drop = FALSE], na.rm = TRUE)
  }
  res
}

# 1. GSE297041 12-visit composition from cell-level minimal metadata
cells29 <- fread(file.path(r1, "preprocessing/GSE297041/GSE297041_cell_metadata_minimal.tsv.gz"),
                 select = c("patient_id", "timepoint", "broad_lineage"))
cells29[, patient_id := as.character(patient_id)]
held4 <- c("322", "323", "326", "331")

comp12 <- cells29[patient_id %in% held4, .(
  total_qc_cells = .N,
  n_epi  = sum(broad_lineage == "epithelial_tumor_candidate"),
  n_mye  = sum(broad_lineage == "myeloid"),
  n_neut = sum(broad_lineage == "neutrophil")
), by = .(patient_id, timepoint)][order(patient_id, match(timepoint, c("pre_RT", "on_RT_1", "on_RT_2")))]
comp12[, `:=`(
  pct_epi  = 100 * n_epi / total_qc_cells,
  pct_mye  = 100 * n_mye / total_qc_cells,
  pct_neut = 100 * n_neut / total_qc_cells,
  dual_ge20 = (n_epi >= 20L) & (n_mye >= 20L)
)]
fwrite(comp12, file.path(OUT_DIR, "iv04_gse297041_12visit_composition.tsv"), sep = "\t")

comp_sens <- rbindlist(lapply(c("All_4_Donors_ZeroPadded", "Omit_150Cell_Visit_322_onRT1", "Fixed_3_Donors_Exclude_322"), function(rl) {
  sub_c <- switch(rl,
    All_4_Donors_ZeroPadded = comp12,
    Omit_150Cell_Visit_322_onRT1 = comp12[dual_ge20 == TRUE],
    Fixed_3_Donors_Exclude_322 = comp12[patient_id != "322"]
  )
  sub_c[, .(scheme = rl, n_visits = .N,
            mean_pct_epi = mean(pct_epi), mean_pct_mye = mean(pct_mye), mean_pct_neut = mean(pct_neut),
            pooled_pct_epi = 100 * sum(n_epi) / sum(total_qc_cells)), by = timepoint]
}))
fwrite(comp_sens, file.path(OUT_DIR, "iv04_gse297041_composition_sensitivity.tsv"), sep = "\t")
cat("[iv04] GSE297041 composition sensitivity:\n")
print(comp_sens)

# 2. Longitudinal Pseudobulk Contrasts Across All 12 Donors (4 GSE297041 + 3 GSE236738 + 5 OMIX)
g29 <- readRDS(file.path(r1, "preprocessing/GSE297041/GSE297041_patient_time_lineage_pseudobulk_counts.rds"))
g29$metadata[, patient_id := as.character(patient_id)]
g23 <- readRDS(file.path(r2, "preprocessing/GSE236738/GSE236738_patient_treatment_lineage_pseudobulk_counts.rds"))

# Reconstruct OMIX Pre/Post-RCT 5 donors (Adv1-5 vs CC4.1-CC8.1) directly from raw matrices!
marker_sets <- list(
  Epi     = c("EPCAM", "KRT5", "KRT8", "KRT18", "KRT19", "CDH1"),
  Myeloid = c("CD68", "CD14", "CSF1R", "FCER1G", "TYROBP", "C1QA", "C1QB", "LYZ"),
  T_NK    = c("CD3D", "CD3E", "CD2", "TRAC", "NKG7", "GNLY"),
  Fibro   = c("COL1A1", "COL1A2", "DCN", "LUM", "FN1"),
  Endo    = c("PECAM1", "VWF", "CDH5", "CLDN5")
)
read_omix_any <- function(fp, is_post = FALSE) {
  if (!is_post) {
    hdr <- strsplit(readLines(fp, n = 1L), "\t", fixed = TRUE)[[1]]
    dt  <- fread(fp, skip = 1L, header = FALSE, sep = "\t", showProgress = FALSE)
    mat <- t(as.matrix(dt[, -1, with = FALSE]))
    rownames(mat) <- hdr
  } else {
    dt  <- fread(fp, skip = 1L, header = FALSE, sep = "\t", showProgress = FALSE)
    g   <- make.unique(as.character(dt[[1]]))
    mat <- as.matrix(dt[, -1, with = FALSE])
    rownames(mat) <- g
  }
  lib <- colSums(mat); nfeat <- colSums(mat > 0)
  mt_pct <- 100 * colSums(mat[grepl("^MT-", rownames(mat)), , drop = FALSE]) / pmax(lib, 1)
  qc <- (lib >= 500) & (nfeat >= 200) & (nfeat <= 6500) & (mt_pct <= 25)
  sc <- vapply(marker_sets, function(gs) {
    subm <- mat[intersect(gs, rownames(mat)), , drop = FALSE]
    colMeans(log2(1 + sweep(subm, 2, pmax(lib, 1), "/") * 1e4))
  }, numeric(length(lib)))
  win <- max.col(sc, ties.method = "first"); topv <- sc[cbind(seq_along(win), win)]
  sc[cbind(seq_along(win), win)] <- -Inf; secv <- apply(sc, 1, max)
  good <- qc & (topv >= 0.8) & ((topv - secv) >= 0.3)
  idx_e <- good & (win == 1L); idx_m <- good & (win == 2L)
  cnt <- cbind(as.numeric(mat %*% (idx_e * 1.0)), as.numeric(mat %*% (idx_m * 1.0)))
  rownames(cnt) <- rownames(mat); colnames(cnt) <- c("Epi", "Myeloid")
  sc_out <- score_pb(cnt)
  list(nE = sum(idx_e), nM = sum(idx_m),
       A_epi = sc_out[1, A], E_epi = sc_out[1, E], M_mye = sc_out[2, M], K_mye = sc_out[2, K])
}

om_pairs <- rbindlist(lapply(1:5, function(i) {
  f_pre  <- file.path(r1, "progression_ecology/raw/OMIX001005/extracted", sprintf("CESC-Adv%d.count.txt", i))
  f_post <- file.path(r1, "progression_ecology/raw/OMIX002494/extracted", sprintf("CC%d.1.txt", i + 3L))
  pre <- read_omix_any(f_pre, FALSE); post <- read_omix_any(f_post, TRUE)
  invisible(gc())
  data.table(cohort = "OMIX", donor = sprintf("P%d", i + 3L), code = sprintf("O%02d", i),
             timepoint = "week3_postRCT", is_latest = TRUE,
             nE0 = pre$nE, nM0 = pre$nM, nE1 = post$nE, nM1 = post$nM,
             dA = post$A_epi - pre$A_epi, dM = post$M_mye - pre$M_mye, dK = post$K_mye - pre$K_mye)
}))

# GSE297041 all held-out contrasts (without pre-filtering >=20 so we can test cutoffs 5..100!)
sc29_all <- merge(copy(g29$metadata)[patient_id %in% held4], score_pb(g29$counts[, g29$metadata[patient_id %in% held4, pseudobulk_id]]),
                  by.x = "pseudobulk_id", by.y = "pb_id")
g29_pairs <- rbindlist(lapply(seq_along(held4), function(k) {
  pt <- held4[k]
  sub <- sc29_all[patient_id == pt]
  e0 <- sub[timepoint == "pre_RT" & broad_lineage == "epithelial_tumor_candidate"]
  m0 <- sub[timepoint == "pre_RT" & broad_lineage == "myeloid"]
  rbindlist(lapply(c("on_RT_1", "on_RT_2"), function(tp) {
    e1 <- sub[timepoint == tp & broad_lineage == "epithelial_tumor_candidate"]
    m1 <- sub[timepoint == tp & broad_lineage == "myeloid"]
    data.table(cohort = "GSE297041", donor = pt, code = sprintf("L%02d", k),
               timepoint = tp, is_latest = (tp == "on_RT_2"),
               nE0 = e0$n_cells, nM0 = m0$n_cells, nE1 = e1$n_cells, nM1 = m1$n_cells,
               dA = e1$A - e0$A, dM = m1$M - m0$M, dK = m1$K - m0$K)
  }))
}))

# GSE236738 all 3 donors
sc23_all <- merge(copy(g23$metadata), score_pb(g23$counts), by.x = "pseudobulk_id", by.y = "pb_id")
pats23 <- sort(unique(sc23_all$patient))
g23_pairs <- rbindlist(lapply(seq_along(pats23), function(k) {
  pt <- pats23[k]
  sub <- sc23_all[patient == pt]
  e0 <- sub[treatment == "TN"   & lineage == "epithelial_tumor_candidate"]
  m0 <- sub[treatment == "TN"   & lineage == "myeloid_total"]
  e1 <- sub[treatment == "CCRT" & lineage == "epithelial_tumor_candidate"]
  m1 <- sub[treatment == "CCRT" & lineage == "myeloid_total"]
  data.table(cohort = "GSE236738", donor = pt, code = sprintf("C%02d", k),
             timepoint = "CCRT", is_latest = TRUE,
             nE0 = e0$n_cells, nM0 = m0$n_cells, nE1 = e1$n_cells, nM1 = m1$n_cells,
             dA = e1$A - e0$A, dM = m1$M - m0$M, dK = m1$K - m0$K)
}))

all16 <- rbindlist(list(g29_pairs, g23_pairs, om_pairs))
all16[, `:=`(dD = dA - dM, dH = dA - dK, dD_minus_dH = (dA - dM) - (dA - dK),
             min_cells_4box = pmin(nE0, nM0, nE1, nM1))]
fwrite(all16, file.path(OUT_DIR, "iv04_longitudinal_all16_contrasts.tsv"), sep = "\t")

# Latest-visit 12 donors: 7 eligible (>=20 cells) vs 5 excluded low-epithelial donors
lat12 <- all16[is_latest == TRUE]
stopifnot(nrow(lat12) == 12L)
lat12[, eligible_ge20 := min_cells_4box >= 20L]
sel_audit <- lat12[, .(
  n_donors = .N,
  mean_nE1 = mean(nE1), min_nE1 = min(nE1), max_nE1 = max(nE1),
  n_myeloid_ge20 = sum(nM0 >= 20L & nM1 >= 20L),
  mean_dM_myeloid_ge20 = mean(dM[nM0 >= 20L & nM1 >= 20L]),
  mean_dA = mean(dA), mean_dD = mean(dD)
), by = eligible_ge20]
fwrite(sel_audit, file.path(OUT_DIR, "iv04_latest12_selection_bias_audit.tsv"), sep = "\t")
cat("\n[iv04] Selection audit across 12 latest-visit donors (7 eligible vs 5 excluded):\n")
print(sel_audit)

# Latest-visit 7 eligible donors component-wise stats
lat7 <- lat12[eligible_ge20 == TRUE]
stopifnot(nrow(lat7) == 7L)
lat7_stats <- rbindlist(lapply(c("dA", "dM", "dK", "dD", "dH", "dD_minus_dH"), function(col) {
  v <- lat7[[col]]
  tt <- t.test(v)
  data.table(
    metric = col, n_donors = nrow(lat7),
    mean_delta = mean(v), sd_delta = sd(v),
    t_lo95 = tt$conf.int[1], t_hi95 = tt$conf.int[2],
    n_pos = sum(v > 0), n_neg = sum(v < 0),
    exact_signflip_p = exact_signflip_p(v)
  )
}))
lat7_stats[, q6_BH := p.adjust(exact_signflip_p, method = "BH")]
fwrite(lat7_stats, file.path(OUT_DIR, "iv04_latest7_component_stats.tsv"), sep = "\t")
cat("\n[iv04] Latest-visit 7 unique donors component breakdown:\n")
print(lat7_stats)

# Cell threshold sensitivity (5, 10, 20, 50, 100) on latest visit
thresh_dt <- rbindlist(lapply(c(5L, 10L, 20L, 50L, 100L), function(ct) {
  sub_t <- lat12[min_cells_4box >= ct]
  data.table(min_cell_cutoff = ct, n_donors = nrow(sub_t),
             n_D_down = sum(sub_t$dD < 0), min_abs_dD = min(abs(sub_t$dD)),
             mean_dD = mean(sub_t$dD), mean_dA = mean(sub_t$dA), mean_dM = mean(sub_t$dM),
             exact_signflip_p_D = exact_signflip_p(sub_t$dD))
}))
fwrite(thresh_dt, file.path(OUT_DIR, "iv04_latest_cell_cutoff_sensitivity.tsv"), sep = "\t")
print(thresh_dt)

# Neutrophil-inclusive myeloid sensitivity in GSE297041 (myeloid + neutrophil raw counts summed)
neut29 <- rbindlist(lapply(seq_along(held4), function(k) {
  pt <- held4[k]
  sub_m <- g29$metadata[patient_id == pt]
  get_arm <- function(tp, lins) {
    ids <- sub_m[timepoint == tp & broad_lineage %in% lins, pseudobulk_id]
    nc  <- sum(sub_m[timepoint == tp & broad_lineage %in% lins, n_cells])
    cnt <- rowSums(as.matrix(g29$counts[, ids, drop = FALSE]))
    lc  <- log2(1 + cnt / sum(cnt) * 1e6)
    list(n = nc, A = mean(lc[intersect(core_mods$A, names(lc))]),
         M = mean(lc[intersect(core_mods$M, names(lc))]))
  }
  e0 <- get_arm("pre_RT", "epithelial_tumor_candidate")
  m0 <- get_arm("pre_RT", c("myeloid", "neutrophil"))
  e1 <- get_arm("on_RT_2", "epithelial_tumor_candidate")
  m1 <- get_arm("on_RT_2", c("myeloid", "neutrophil"))
  data.table(donor = pt, nE0 = e0$n, nMN0 = m0$n, nE1 = e1$n, nMN1 = m1$n,
             dA = e1$A - e0$A, dM_plus_neut = m1$M - m0$M, dD_plus_neut = (e1$A - e0$A) - (m1$M - m0$M))
}))
fwrite(neut29, file.path(OUT_DIR, "iv04_gse297041_neutrophil_inclusive_sensitivity.tsv"), sep = "\t")

# 3. Matched-Subcluster Longitudinal Myeloid Comparison (Pre vs On-treatment >=20 cells)
sub_long <- list()
for (lin in c("macrophage", "monocyte", "dendritic", "neutrophil")) {
  s0 <- sc23_all[treatment == "TN"   & lineage == lin & n_cells >= 20]
  s1 <- sc23_all[treatment == "CCRT" & lineage == lin & n_cells >= 20]
  mm <- merge(s0, s1, by = "patient", suffixes = c("_0", "_1"))
  if (nrow(mm) > 0) {
    sub_long[[length(sub_long) + 1L]] <- data.table(
      cohort = "GSE236738", subtype = lin, n_paired_donors = nrow(mm),
      mean_dM = mean(mm$M_1 - mm$M_0), n_M_up = sum(mm$M_1 > mm$M_0),
      mean_dK = mean(mm$K_1 - mm$K_0), n_K_up = sum(mm$K_1 > mm$K_0)
    )
  }
}
g29c <- readRDS(file.path(r1, "preprocessing/GSE297041/GSE297041_patient_time_cluster_pseudobulk_counts.rds"))
g29c$metadata[, patient_id := as.character(patient_id)]
sc29c <- merge(copy(g29c$metadata)[patient_id %in% held4 & n_cells >= 20],
               score_pb(g29c$counts[, g29c$metadata[patient_id %in% held4 & n_cells >= 20, pseudobulk_id]]),
               by.x = "pseudobulk_id", by.y = "pb_id")
for (cl_id in sort(unique(sc29c[grepl("Mac|Mono|Neut|DC|myeloid|MRC1|FCN1|CCL3", fine_annotation, ignore.case = TRUE), cluster]))) {
  s0 <- sc29c[timepoint == "pre_RT"  & cluster == cl_id]
  s1 <- sc29c[timepoint == "on_RT_2" & cluster == cl_id]
  mm <- merge(s0, s1, by = "patient_id", suffixes = c("_0", "_1"))
  if (nrow(mm) >= 2L) {
    sub_long[[length(sub_long) + 1L]] <- data.table(
      cohort = "GSE297041_onRT2_vs_preRT", subtype = sprintf("Cluster%d_%s", cl_id, mm$fine_annotation_0[1]),
      n_paired_donors = nrow(mm),
      mean_dM = mean(mm$M_1 - mm$M_0), n_M_up = sum(mm$M_1 > mm$M_0),
      mean_dK = mean(mm$K_1 - mm$K_0), n_K_up = sum(mm$K_1 > mm$K_0)
    )
  }
}
sub_long_dt <- rbindlist(sub_long)
fwrite(sub_long_dt, file.path(OUT_DIR, "iv04_same_myeloid_subtype_longitudinal.tsv"), sep = "\t")
cat("\n[iv04] Same myeloid subtype longitudinal M & K changes:\n")
print(sub_long_dt)

# 4. Mutually Exclusive Synthetic Bulk: 3-Term Reference vs Symmetric Shapley 2-Term
overlap23 <- c("B_plasma", "T_CD4_candidate", "T_CD8_candidate", "myeloid_total", "stromal_total")
synth_decomp <- function(cnt_mat, meta_dt, pcol, tcol, lcol, t0, t1, coh_tag) {
  lib <- Matrix::colSums(cnt_mat)
  g_u <- intersect(rownames(cnt_mat), unique(unlist(core_mods)))
  cpm <- 1e6 * sweep(as.matrix(cnt_mat[g_u, , drop = FALSE]), 2, lib, "/")
  eval_d <- function(pids, w) {
    wn <- w / sum(w)
    y  <- setNames(log2(1 + drop(cpm[, pids, drop = FALSE] %*% wn)), g_u)
    c(D = mean(y[intersect(core_mods$A, g_u)]) - mean(y[intersect(core_mods$M, g_u)]),
      H = mean(y[intersect(core_mods$A, g_u)]) - mean(y[intersect(core_mods$K, g_u)]))
  }
  pats <- sort(intersect(unique(meta_dt[get(tcol) == t0][[pcol]]), unique(meta_dt[get(tcol) == t1][[pcol]])))
  rbindlist(lapply(pats, function(p) {
    pre <- meta_dt[get(pcol) == p & get(tcol) == t0]
    on  <- meta_dt[get(pcol) == p & get(tcol) == t1]
    com <- merge(pre, on, by = lcol, suffixes = c("_0", "_1"))
    f00 <- eval_d(com$pseudobulk_id_0, com$n_cells_0)
    f11 <- eval_d(com$pseudobulk_id_1, com$n_cells_1)
    f10 <- eval_d(com$pseudobulk_id_1, com$n_cells_0) # post profile, base weights
    f01 <- eval_d(com$pseudobulk_id_0, com$n_cells_1) # base profile, post weights
    tot <- f11 - f00
    intr_base <- f10 - f00
    comp_base <- f01 - f00
    inter     <- tot - intr_base - comp_base
    # Symmetric Shapley / midpoint allocation splits interaction 50/50!
    shap_intr <- 0.5 * ((f10 - f00) + (f11 - f01))
    shap_comp <- 0.5 * ((f01 - f00) + (f11 - f10))
    data.table(
      cohort = coh_tag, patient = as.character(p), metric = names(tot),
      total_common = tot,
      term_intrinsic_baseW = intr_base,
      term_composition_baseP = comp_base,
      term_interaction = inter,
      shapley_intrinsic = shap_intr,
      shapley_composition = shap_comp,
      identity_err_3term = abs(tot - (intr_base + comp_base + inter)),
      identity_err_shapley = abs(tot - (shap_intr + shap_comp))
    )
  }))
}

syn_dt <- rbind(
  synth_decomp(g29$counts, copy(g29$metadata)[n_cells >= 20 & patient_id %in% held4], "patient_id", "timepoint", "broad_lineage", "pre_RT", "on_RT_2", "GSE297041_n4"),
  synth_decomp(g23$counts, copy(g23$metadata)[n_cells >= 20 & !(lineage %in% overlap23)], "patient", "treatment", "lineage", "TN", "CCRT", "GSE236738_n3")
)
stopifnot(max(syn_dt$identity_err_3term) < 1e-13, max(syn_dt$identity_err_shapley) < 1e-13)
syn_means <- syn_dt[, .(
  n_patients = .N,
  mean_total = mean(total_common),
  mean_intrinsic_baseW = mean(term_intrinsic_baseW),
  mean_composition_baseP = mean(term_composition_baseP),
  mean_interaction = mean(term_interaction),
  mean_shapley_intrinsic = mean(shapley_intrinsic),
  mean_shapley_composition = mean(shapley_composition)
), by = .(cohort, metric)]
fwrite(syn_means, file.path(OUT_DIR, "iv04_synthetic_bulk_3term_and_shapley.tsv"), sep = "\t")
cat("\n[iv04] Synthetic bulk 3-term vs symmetric Shapley decomposition:\n")
print(syn_means)
cat("[iv04] DONE.\n")

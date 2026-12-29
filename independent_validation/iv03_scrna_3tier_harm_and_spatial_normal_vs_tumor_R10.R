#!/usr/bin/env Rscript
# Compare cell annotation schemes and separate invasive and normal spatial regions.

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
stopifnot(lengths(core_mods) == c(13L, 46L, 13L, 31L))

exact_signflip_p <- function(v) {
  v <- as.numeric(v[!is.na(v)])
  n <- length(v)
  t_dist <- 0
  for (x in v) t_dist <- c(t_dist + x, t_dist - x)
  mean(abs(t_dist) >= abs(sum(v)) - 1e-10)
}

logcpm_mat <- function(cnt) {
  cs <- colSums(cnt)
  cs[cs == 0] <- NA_real_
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

# 1A. Tier 1 & Tier 2 from upstream pseudobulk count objects (+ baseline 25/22/24)
pb_emtab <- readRDS(file.path(r2, "preprocessing/E-MTAB-11948/E_MTAB_11948_patient_tissue_lineage_pseudobulk_counts.rds"))
# Verify E-MTAB myeloid_total == macrophage + neutrophil exact integer sum
for (smp in unique(pb_emtab$metadata$sample)) {
  sub_m <- pb_emtab$metadata[sample == smp]
  id_tot <- sub_m[lineage == "myeloid_total", pseudobulk_id]
  id_parts <- sub_m[lineage %in% c("macrophage", "neutrophil"), pseudobulk_id]
  stopifnot(identical(as.numeric(pb_emtab$counts[, id_tot]), as.numeric(rowSums(pb_emtab$counts[, id_parts, drop = FALSE]))))
}

# Reconstruct GSE208653 (9 baseline samples) and OMIX001005 (13 baseline samples) + E-MTAB (3 tumor + 3 adj) from raw matrices!
marker_sets <- list(
  Epi     = c("EPCAM", "KRT5", "KRT8", "KRT18", "KRT19", "CDH1"),
  Myeloid = c("CD68", "CD14", "CSF1R", "FCER1G", "TYROBP", "C1QA", "C1QB", "LYZ"),
  T_NK    = c("CD3D", "CD3E", "CD2", "TRAC", "NKG7", "GNLY"),
  Fibro   = c("COL1A1", "COL1A2", "DCN", "LUM", "FN1"),
  Endo    = c("PECAM1", "VWF", "CDH5", "CLDN5")
)

# Verify marker overlap with K vs M
cat(sprintf("[iv03] Auto Myeloid marker overlap: K=%d/8, M=%d/8\n",
            length(intersect(marker_sets$Myeloid, core_mods$K)),
            length(intersect(marker_sets$Myeloid, core_mods$M))))

classify_raw_matrix <- function(mat, sample_tag, is_omix = FALSE) {
  lib <- colSums(mat)
  nfeat <- if (inherits(mat, "sparseMatrix")) diff(mat@p) else colSums(mat > 0)
  mt_rows <- grepl("^MT-", rownames(mat))
  mt_pct <- 100 * colSums(mat[mt_rows, , drop = FALSE]) / pmax(lib, 1)

  sc <- vapply(marker_sets, function(gs) {
    g_in <- intersect(gs, rownames(mat))
    subm <- as.matrix(mat[g_in, , drop = FALSE])
    colMeans(log2(1 + sweep(subm, 2, pmax(lib, 1), "/") * 1e4))
  }, numeric(length(lib)))

  top_idx <- max.col(sc, ties.method = "first")
  top_val <- sc[cbind(seq_along(top_idx), top_idx)]
  sc[cbind(seq_along(top_idx), top_idx)] <- -Inf
  sec_val <- apply(sc, 1, max)
  confident <- (top_val >= 0.8) & ((top_val - sec_val) >= 0.3)

  qc_strict <- (lib >= 1000) & (nfeat >= 300) & (nfeat <= 6000) & (mt_pct <= 20)
  qc_orig   <- if (is_omix) ((lib >= 500) & (nfeat >= 200) & (nfeat <= 6500) & (mt_pct <= 25)) else qc_strict

  agg_for <- function(qmask, qname) {
    idx_epi <- qmask & confident & (top_idx == 1L)
    idx_mye <- qmask & confident & (top_idx == 2L)
    cnt <- cbind(as.numeric(mat %*% (idx_epi * 1.0)), as.numeric(mat %*% (idx_mye * 1.0)))
    rownames(cnt) <- rownames(mat)
    colnames(cnt) <- paste(sample_tag, qname, c("Epi", "Myeloid"), sep = "__")
    list(
      counts = cnt,
      meta = data.table(sample_tag = sample_tag, qc_mode = qname,
                        n_total_qc = sum(qmask), n_epi = sum(idx_epi), n_mye = sum(idx_mye))
    )
  }
  list(orig = agg_for(qc_orig, "orig"), strict = agg_for(qc_strict, "strict"))
}

read_10x_mtx <- function(mtx_path) {
  m <- as(readMM(mtx_path), "CsparseMatrix")
  feat <- fread(sub("matrix\\.mtx\\.gz$", "features.tsv.gz", mtx_path), header = FALSE)
  rownames(m) <- make.unique(as.character(feat[[2]]))
  m
}

read_omix_txt <- function(txt_path) {
  hdr <- strsplit(readLines(txt_path, n = 1L), "\t", fixed = TRUE)[[1]]
  dt <- fread(txt_path, skip = 1L, header = FALSE, sep = "\t", showProgress = FALSE)
  mat <- t(as.matrix(dt[, -1, with = FALSE]))
  stopifnot(nrow(mat) == length(hdr))
  rownames(mat) <- hdr
  mat
}

cat("[iv03] Re-annotating raw single-cell matrices across E-MTAB-11948, GSE208653, and OMIX001005...\n")
raw_res <- list()
# E-MTAB-11948 3 invasive tumors: sample1, sample2, sample3
for (i in 1:3) {
  tg <- sprintf("EMTAB_T%d", i)
  fp <- file.path(r2, "raw/E-MTAB-11948", sprintf("sample%dmatrix.mtx.gz", i))
  raw_res[[tg]] <- c(classify_raw_matrix(read_10x_mtx(fp), tg, FALSE), list(cohort = "E-MTAB-11948", is_cancer14 = TRUE, is_norm = FALSE))
}
# GSE208653 all 9 samples (4 NO, 2 HSIL, 3 SCC/ADC Cancer)
g208_files <- sort(list.files(file.path(r1, "progression_ecology/raw/GSE208653/extracted"), pattern = "matrix\\.mtx\\.gz$", full.names = TRUE))
stopifnot(length(g208_files) == 9L)
for (fp in g208_files) {
  bn <- sub("_matrix\\.mtx\\.gz$", "", basename(fp))
  is_ca <- grepl("_(SCC|ADC)_", bn)
  tg <- paste0("G208_", bn)
  raw_res[[tg]] <- c(classify_raw_matrix(read_10x_mtx(fp), tg, FALSE), list(cohort = "GSE208653", is_cancer14 = is_ca, is_norm = FALSE))
}
# OMIX001005 all 13 baseline samples (NC1-3, CIN1-2, Early1-3, Adv1-5)
omix_dir <- file.path(r1, "progression_ecology/raw/OMIX001005/extracted")
omix_files <- c(
  sprintf("NC%d.count.txt", 1:3),
  sprintf("CIN%d.count.txt", 1:2),
  sprintf("CESC-Early%d.count.txt", 1:3),
  sprintf("CESC-Adv%d.count.txt", 1:5)
)
for (fn in omix_files) {
  bn <- sub("\\.count\\.txt$", "", fn)
  tg <- paste0("OMIX_", bn)
  is_ca <- grepl("^CESC-", bn)
  is_nm <- grepl("^NC", bn)
  raw_res[[tg]] <- c(classify_raw_matrix(read_omix_txt(file.path(omix_dir, fn)), tg, TRUE),
                     list(cohort = "OMIX001005", is_cancer14 = is_ca, is_norm = is_nm))
  invisible(gc())
}

# Common gene intersection across the 14 invasive cancer raw matrices
ca14_tags <- names(Filter(function(x) x$is_cancer14, raw_res))
stopifnot(length(ca14_tags) == 14L)
common_genes_14 <- Reduce(intersect, lapply(ca14_tags, function(tg) rownames(raw_res[[tg]]$strict$counts)))
cat(sprintf("[iv03] Common genes across 14 external invasive cancer raw matrices: %d\n", length(common_genes_14)))

# Build per-donor Myeloid - Epithelial differences across all 3 tiers for the 14 invasive cancers
sc_emtab_pb <- merge(pb_emtab$metadata, score_pb(pb_emtab$counts), by.x = "pseudobulk_id", by.y = "pb_id")

build_14_tier <- function(tier_name) {
  rows <- list()
  if (tier_name %in% c("Tier1_Submitted_Mixed", "Tier2_BroadMyeloid_EMTAB")) {
    em_lin <- if (tier_name == "Tier1_Submitted_Mixed") "macrophage" else "myeloid_total"
    em_t <- sc_emtab_pb[tissue == "tumor"]
    for (pt in sort(unique(em_t$patient))) {
      m_row <- em_t[patient == pt & lineage == em_lin & n_cells >= 20]
      e_row <- em_t[patient == pt & lineage == "epithelial" & n_cells >= 20]
      rows[[length(rows) + 1L]] <- data.table(
        tier = tier_name, cohort = "E-MTAB-11948", donor = pt,
        n_epi = e_row$n_cells, n_mye = m_row$n_cells,
        dA = m_row$A - e_row$A, dM = m_row$M - e_row$M, dK = m_row$K - e_row$K, dE = m_row$E - e_row$E
      )
    }
    for (tg in ca14_tags[!startsWith(ca14_tags, "EMTAB_")]) {
      obj <- raw_res[[tg]]$orig
      stopifnot(obj$meta$n_epi >= 20, obj$meta$n_mye >= 20)
      sc <- score_pb(obj$counts)
      rows[[length(rows) + 1L]] <- data.table(
        tier = tier_name, cohort = raw_res[[tg]]$cohort, donor = tg,
        n_epi = obj$meta$n_epi, n_mye = obj$meta$n_mye,
        dA = sc[2, A] - sc[1, A], dM = sc[2, M] - sc[1, M], dK = sc[2, K] - sc[1, K], dE = sc[2, E] - sc[1, E]
      )
    }
  } else if (tier_name == "Tier3_Unified_Marker_QC_CommonGenes") {
    for (tg in ca14_tags) {
      obj <- raw_res[[tg]]$strict
      stopifnot(obj$meta$n_epi >= 20, obj$meta$n_mye >= 20)
      sc <- score_pb(obj$counts[common_genes_14, , drop = FALSE])
      rows[[length(rows) + 1L]] <- data.table(
        tier = tier_name, cohort = raw_res[[tg]]$cohort, donor = tg,
        n_epi = obj$meta$n_epi, n_mye = obj$meta$n_mye,
        dA = sc[2, A] - sc[1, A], dM = sc[2, M] - sc[1, M], dK = sc[2, K] - sc[1, K], dE = sc[2, E] - sc[1, E]
      )
    }
  }
  rbindlist(rows)
}

tier14_donors <- rbindlist(lapply(c("Tier1_Submitted_Mixed", "Tier2_BroadMyeloid_EMTAB", "Tier3_Unified_Marker_QC_CommonGenes"), build_14_tier))
fwrite(tier14_donors, file.path(OUT_DIR, "iv03_14cancer_3tier_donor_values.tsv"), sep = "\t")

# Cohort-stratified 20,000-draw bootstrap CIs + exact sign-flip P
set.seed(20260803)
tier14_summary <- rbindlist(lapply(unique(tier14_donors$tier), function(tr) {
  d <- tier14_donors[tier == tr]
  idx_by_coh <- split(seq_len(nrow(d)), d$cohort)
  rbindlist(lapply(c("dM", "dE", "dA", "dK"), function(col) {
    v <- d[[col]]
    boots <- replicate(20000L, {
      ii <- unlist(lapply(idx_by_coh, function(ix) ix[sample.int(length(ix), replace = TRUE)]), use.names = FALSE)
      mean(v[ii])
    })
    data.table(
      tier = tr, module = sub("^d", "", col), n_donors = nrow(d),
      n_common_genes = if (tr == "Tier3_Unified_Marker_QC_CommonGenes") length(common_genes_14) else NA_integer_,
      mean_Myel_minus_Epi = mean(v),
      boot_lo95 = quantile(boots, 0.025),
      boot_hi95 = quantile(boots, 0.975),
      n_pos = sum(v > 0), n_neg = sum(v < 0),
      exact_signflip_p = exact_signflip_p(v)
    )
  }))
}))
fwrite(tier14_summary, file.path(OUT_DIR, "iv03_14cancer_3tier_summary.tsv"), sep = "\t")
cat("\n[iv03] 14 external invasive cancers across 3 harmonization tiers:\n")
print(tier14_summary[, .(tier, module, n_common_genes, round(mean_Myel_minus_Epi, 3), round(boot_lo95, 3), round(boot_hi95, 3), n_pos, n_neg, signif(exact_signflip_p, 4))])

# 1B. All 25 / 22 (no OMIX normals) / 24 (pairwise-merged OMIX normals) baseline tissues under Tier1 vs Tier2 (BroadMyeloid E-MTAB)
build_25_samples <- function(use_broad_emtab = FALSE) {
  em_lin <- if (use_broad_emtab) "myeloid_total" else "macrophage"
  rows <- list()
  for (tis in c("tumor", "normal")) {
    em_s <- sc_emtab_pb[tissue == tis]
    for (pt in sort(unique(em_s$patient))) {
      m_r <- em_s[patient == pt & lineage == em_lin & n_cells >= 20]
      e_r <- em_s[patient == pt & lineage == "epithelial" & n_cells >= 20]
      if (nrow(m_r) == 1L && nrow(e_r) == 1L) {
        rows[[length(rows) + 1L]] <- data.table(sample_id = paste0("EMTAB_", pt, "_", tis), is_omix_norm = FALSE,
          dA = m_r$A - e_r$A, dM = m_r$M - e_r$M, dK = m_r$K - e_r$K, dE = m_r$E - e_r$E)
      }
    }
  }
  for (tg in names(raw_res)[!startsWith(names(raw_res), "EMTAB_")]) {
    obj <- raw_res[[tg]]$orig
    if (obj$meta$n_epi >= 20 && obj$meta$n_mye >= 20) {
      sc <- score_pb(obj$counts)
      rows[[length(rows) + 1L]] <- data.table(sample_id = tg, is_omix_norm = raw_res[[tg]]$is_norm,
        dA = sc[2, A] - sc[1, A], dM = sc[2, M] - sc[1, M], dK = sc[2, K] - sc[1, K], dE = sc[2, E] - sc[1, E])
    }
  }
  rbindlist(rows)
}

base25_audit <- rbindlist(lapply(c(FALSE, TRUE), function(br) {
  d25 <- build_25_samples(br)
  stopifnot(nrow(d25) == 25L, sum(d25$is_omix_norm) == 3L)
  d22 <- d25[is_omix_norm == FALSE]
  # Three pairwise-merged n=24 OMIX normal scenarios
  norms <- d25[is_omix_norm == TRUE]
  non_norms <- d25[is_omix_norm == FALSE]
  pairs_idx <- list(c(1,2,3), c(1,3,2), c(2,3,1))
  scens <- c(
    list(All25 = d25, OmitOMIXNorm22 = d22),
    setNames(lapply(pairs_idx, function(ix) {
      merged_row <- norms[ix[1:2], .(sample_id = "Merged_NC", is_omix_norm = TRUE,
                                     dA = mean(dA), dM = mean(dM), dK = mean(dK), dE = mean(dE))]
      rbind(non_norms, merged_row, norms[ix[3]])
    }), c("Merge_NC1_NC2_24", "Merge_NC1_NC3_24", "Merge_NC2_NC3_24"))
  )
  rbindlist(lapply(names(scens), function(snm) {
    dd <- scens[[snm]]
    rbindlist(lapply(c("dM", "dE", "dA", "dK"), function(col) {
      v <- dd[[col]]
      data.table(emtab_def = if (br) "BroadMyeloid" else "Macrophage",
                 scope = snm, module = sub("^d", "", col), n = nrow(dd),
                 mean_diff = mean(v), n_pos = sum(v > 0), n_neg = sum(v < 0),
                 exact_signflip_p = exact_signflip_p(v))
    }))
  }))
}))
fwrite(base25_audit, file.path(OUT_DIR, "iv03_baseline_25_22_24_harmonization_audit.tsv"), sep = "\t")

# 2. GSE316098 GeoMx Raw Linear Counts Rebuild: All 93 Pairs vs 68 Invasive Silva A/B/C vs 25 Normal Pairs
geo_base <- file.path(r1, "spatial_ecology/GSE316098_locked_axes_v1")
geo_raw  <- fread(file.path(geo_base, "data/raw/GSE316098_raw.counts.linear.formatted.csv.gz"))
geo_meta <- fread(file.path(geo_base, "tables/GSE316098_sample_metadata.tsv"))

gmat <- as.matrix(geo_raw[, -1, with = FALSE]); rownames(gmat) <- geo_raw[[1]]
q75  <- apply(gmat, 2, quantile, probs = 0.75)
geo_mean_q75 <- exp(mean(log(q75)))
g_logq3 <- log2(1 + sweep(gmat, 2, q75, "/") * geo_mean_q75)
stopifnot(ncol(g_logq3) == 186L, uniqueN(geo_meta$patient_id) == 6L, uniqueN(geo_meta$caseid) == 7L)

panels_19 <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
               "mTORC1_Machinery","mTORC1_Spec","mTORC2_Core","Mtx_Strict_Up54",
               "Mtx_Strict_NonISR","Mtx_Strict_ISR14","ISR11_NoOverlap","Mtx_Strict_Down43",
               "Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core","Hypoxia_NoOverlap")

geo_sc <- copy(geo_meta)
for (pm in panels_19) {
  gs <- intersect(setdiff(get_mod(pm), "PKM2"), rownames(g_logq3))
  geo_sc[[pm]] <- colMeans(g_logq3[gs, geo_sc$matrix_sample_id, drop = FALSE])
}

roi_pairs <- geo_sc[, c(
  list(n_seg = .N),
  lapply(.SD, function(v) v[compartment == "epi"] - v[compartment == "stroma"])
), by = .(patient_id, caseid, roi_id, silva_pattern), .SDcols = panels_19]
stopifnot(nrow(roi_pairs) == 93L, sum(roi_pairs$silva_pattern %in% c("A","B","C")) == 68L, sum(roi_pairs$silva_pattern == "normal") == 25L)

geomx_donor_dt <- rbindlist(lapply(c("All_93_Pairs", "Tumor_SilvaABC_68_Pairs", "Normal_25_Pairs"), function(sc_nm) {
  sub_r <- switch(sc_nm,
    All_93_Pairs = roi_pairs,
    Tumor_SilvaABC_68_Pairs = roi_pairs[silva_pattern %in% c("A", "B", "C")],
    Normal_25_Pairs = roi_pairs[silva_pattern == "normal"]
  )
  sub_r[, c(list(scope = sc_nm, n_roi_pairs = .N), lapply(.SD, mean)), by = patient_id, .SDcols = panels_19]
}))
fwrite(geomx_donor_dt, file.path(OUT_DIR, "iv03_geomx_patient_means_by_region_type.tsv"), sep = "\t")

geomx_tests_dt <- rbindlist(lapply(unique(geomx_donor_dt$scope), function(sc_nm) {
  sub_d <- geomx_donor_dt[scope == sc_nm]
  res <- rbindlist(lapply(panels_19, function(pm) {
    v <- sub_d[[pm]]
    tt <- t.test(v)
    data.table(
      scope = sc_nm, module = pm, n_patients = nrow(sub_d), total_roi_pairs = sum(sub_d$n_roi_pairs),
      mean_Epi_minus_Stroma = mean(v), t_lo95 = tt$conf.int[1], t_hi95 = tt$conf.int[2],
      n_pos = sum(v > 0), n_neg = sum(v < 0), exact_signflip_p = exact_signflip_p(v)
    )
  }))
  res[, q19_BH := p.adjust(exact_signflip_p, method = "BH")]
  res
}))
fwrite(geomx_tests_dt, file.path(OUT_DIR, "iv03_geomx_normal_vs_tumor_tests.tsv"), sep = "\t")
cat("\n[iv03] GeoMx GSE316098 All (93) vs Invasive Silva A/B/C (68) vs Normal (25) patient-level tests:\n")
print(geomx_tests_dt[module %in% c("mTORC1_MetabCore", "Mtx_Mac", "Mtx_Epi", "Mac_Marker"),
                     .(scope, module, n_patients, total_roi_pairs, round(mean_Epi_minus_Stroma, 3),
                       round(t_lo95, 3), round(t_hi95, 3), n_pos, n_neg, signif(exact_signflip_p, 4), round(q19_BH, 4))])

# 3. Visium GSE208654 File/Coordinate Audit
vis_dir <- file.path(r1, "progression_ecology/raw/GSE208654/extracted")
vis_files <- sort(list.files(vis_dir))
has_coords <- any(grepl("position|spatial|scalefactor", vis_files, ignore.case = TRUE))
vis_audit <- data.table(
  n_extracted_files = length(vis_files),
  has_spatial_coordinates = has_coords,
  files_present = paste(vis_files, collapse = "; ")
)
fwrite(vis_audit, file.path(OUT_DIR, "iv03_visium_coordinate_audit.tsv"), sep = "\t")
cat(sprintf("\n[iv03] Visium GSE208654 extracted files = %d, has_spatial_coordinates = %s\n", length(vis_files), has_coords))
cat("[iv03] DONE.\n")

#!/usr/bin/env Rscript
# Score and annotate single-cell cohorts, then compare disease stages and spatial compartments.
# Adjust the two overlapping families of stage tests separately.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Rcpp)
})

script_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f)) dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", f[1])), mustWork = FALSE)) else getwd()
})
source(file.path(script_dir, "00_config.R"))
P <- get_r6_paths()

mods <- readRDS(file.path(P$res_dir, "01_discovery_modules.rds"))
core_names <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
                "mTORC1_Machinery","mTORC1_Spec","mTORC2_Core",
                "Mtx_Strict_Up54","Mtx_Strict_NonISR","Mtx_Strict_ISR14","ISR11_NoOverlap","Mtx_Strict_Down43",
                "Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core","Hypoxia_NoOverlap")

# 1. GSE197461 & E-MTAB-11948
g19  <- readRDS(file.path(P$r1, "immune_ecology/GSE197461_locked_axes_v1/preprocessing/GSE197461_patient_lineage_pseudobulk_singlet_counts.rds"))
m19  <- copy(g19$metadata)[n_cells >= 20]
e19  <- norm_logcpm(g19$counts[, m19$pseudobulk_id, drop = FALSE])
dt19 <- merge(m19, score_raw(e19, mods[core_names]), by.x = "pseudobulk_id", by.y = "sample_id")
fwrite(dt19, file.path(P$res_dir, "02_gse197461_lineage_scores.tsv"), sep = "\t")

seg_mods <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mac_Marker","Epi_Marker")
make_seg_row <- function(coh_lbl, scope_lbl, ctr_lbl, mod_nm, d_vec) {
  data.table(
    cohort = coh_lbl, tissue_scope = scope_lbl, contrast = ctr_lbl, module = mod_nm,
    n_pairs = length(d_vec), mean_diff = mean(d_vec), median_diff = median(d_vec),
    n_myeloid_higher = sum(d_vec > 0), n_epi_higher = sum(d_vec < 0),
    exact_signflip_p = exact_signflip_p(d_vec),
    wilcox_signedrank_p = wilcox_signedrank_p(d_vec),
    sign_binom_p = sign_binom_p(d_vec)
  )
}

pats19 <- intersect(dt19[lineage == "myeloid"]$patient, dt19[lineage == "epithelial"]$patient)
comp19 <- rbindlist(lapply(seg_mods, function(v) {
  d <- sapply(pats19, function(p) dt19[patient == p & lineage == "myeloid"][[v]][1] - dt19[patient == p & lineage == "epithelial"][[v]][1])
  make_seg_row("GSE197461_Discovery_InvasiveCancer8", "Invasive_Cancer", "Myeloid_minus_Epithelial", v, d)
}))

g11  <- readRDS(file.path(P$r2, "preprocessing/E-MTAB-11948/E_MTAB_11948_patient_tissue_lineage_pseudobulk_counts.rds"))
m11  <- copy(g11$metadata)[n_cells >= 20]
e11  <- norm_logcpm(g11$counts[, m11$pseudobulk_id, drop = FALSE])
dt11 <- merge(m11, score_raw(e11, mods[core_names]), by.x = "pseudobulk_id", by.y = "sample_id")
fwrite(dt11, file.path(P$res_dir, "02_emtab11948_lineage_scores.tsv"), sep = "\t")

pats11 <- intersect(dt11[tissue == "tumor" & lineage == "macrophage"]$patient, dt11[tissue == "tumor" & lineage == "epithelial"]$patient)
comp11 <- rbindlist(lapply(seg_mods, function(v) {
  d <- sapply(pats11, function(p) dt11[tissue == "tumor" & patient == p & lineage == "macrophage"][[v]][1] - dt11[tissue == "tumor" & patient == p & lineage == "epithelial"][[v]][1])
  make_seg_row("E-MTAB-11948_External_Tumor3", "Invasive_Cancer", "Macrophage_minus_Epithelial", v, d)
}))

# Dynamic donor-joined E-MTAB-11948 CNA paired audit (ZERO hardcoded donor literal!)
e11_all <- norm_logcpm(g11$counts)
cna_mods <- c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mtx_Epi","mTORC1_Spec","mTORC2_Core","Hypoxia_NoOverlap","Prolif_Core")
cna_ep <- merge(
  copy(g11$metadata)[lineage %in% c("epithelial", "epithelial_CNA_high", "epithelial_CNA_low")],
  score_raw(e11_all, mods[cna_mods]), by.x = "pseudobulk_id", by.y = "sample_id"
)
cna_ep[, `:=`(
  passes_20cell_gate = n_cells >= 20,
  cna_annotation_source = "Li_et_al_CommunBiol2022_scRNA_inferred_overall_CNA_subclusters_C1_C4_vs_C5_C7 (20,547 author epithelial cells; no DNA-seq or focal 3q26 call)"
)]
fwrite(cna_ep[order(patient, tissue, lineage)], file.path(P$res_dir, "02_emtab11948_cna_epithelial_audit.tsv"), sep = "\t")

cna_hi_t <- cna_ep[tissue == "tumor" & lineage == "epithelial_CNA_high" & passes_20cell_gate == TRUE]
cna_lo_a <- cna_ep[tissue == "adjacent" & lineage == "epithelial_CNA_low" & passes_20cell_gate == TRUE]
cna_pair <- merge(cna_hi_t, cna_lo_a, by = "patient", suffixes = c("_tumor", "_adjacent"))
ep_tu2   <- cna_ep[tissue == "tumor" & lineage == "epithelial" & passes_20cell_gate == TRUE]
ep_ad2   <- cna_ep[tissue == "adjacent" & lineage == "epithelial" & passes_20cell_gate == TRUE]
ep_pair2 <- merge(ep_tu2, ep_ad2, by = "patient", suffixes = c("_tumor", "_adjacent"))

cna_pair_sum <- rbindlist(lapply(cna_mods, function(vm) {
  rbind(
    data.table(comparison = "CNA_high_Tumor_minus_CNA_low_Adjacent_ge20cells (Descriptive_ConfoundedWithTissue)",
               eligible_paired_donors = nrow(cna_pair), donor_ids = paste(cna_pair$patient, collapse = ","), module = vm,
               mean_delta = mean(cna_pair[[paste0(vm, "_tumor")]] - cna_pair[[paste0(vm, "_adjacent")]])),
    data.table(comparison = "All_Epithelial_Tumor_minus_Adjacent_ge20cells (Descriptive_TwoDonors)",
               eligible_paired_donors = nrow(ep_pair2), donor_ids = paste(ep_pair2$patient, collapse = ","), module = vm,
               mean_delta = mean(ep_pair2[[paste0(vm, "_tumor")]] - ep_pair2[[paste0(vm, "_adjacent")]]))
  )
}))
fwrite(cna_pair_sum, file.path(P$res_dir, "02_emtab11948_cna_paired_summary.tsv"), sep = "\t")

# 2. Self-Contained Builder/Loader for GSE208653 & OMIX001005/002494 + Auto-Marker Overlap Disclosure
epi_g <- c("EPCAM","KRT5","KRT8","KRT18","KRT19","CDH1")
mye_g <- c("CD68","CD14","CSF1R","FCER1G","TYROBP","C1QA","C1QB","LYZ")
t_g   <- c("CD3D","CD3E","CD2","TRAC","NKG7","GNLY")
caf_g <- c("COL1A1","COL1A2","DCN","LUM","FN1")
end_g <- c("PECAM1","VWF","CDH5","CLDN5")

auto_overlap_dt <- data.table(
  panel = c("Epi_auto_markers", "Myeloid_auto_markers"),
  markers = c(paste(epi_g, collapse = ","), paste(mye_g, collapse = ",")),
  n_markers = c(length(epi_g), length(mye_g)),
  overlap_with_Mac_Marker_K = c(paste(intersect(epi_g, mods$Mac_Marker), collapse = ","),
                                paste(intersect(mye_g, mods$Mac_Marker), collapse = ",")),
  n_overlap_K = c(length(intersect(epi_g, mods$Mac_Marker)), length(intersect(mye_g, mods$Mac_Marker))),
  overlap_with_Mtx_Mac_M = c(paste(intersect(epi_g, mods$Mtx_Mac), collapse = ","),
                             paste(intersect(mye_g, mods$Mtx_Mac), collapse = ",")),
  n_overlap_M = c(length(intersect(epi_g, mods$Mtx_Mac)), length(intersect(mye_g, mods$Mtx_Mac))),
  overlap_with_mTORC1_A = c(paste(intersect(epi_g, mods$mTORC1_MetabCore), collapse = ","),
                            paste(intersect(mye_g, mods$mTORC1_MetabCore), collapse = ",")),
  n_overlap_A = c(length(intersect(epi_g, mods$mTORC1_MetabCore)), length(intersect(mye_g, mods$mTORC1_MetabCore)))
)
fwrite(auto_overlap_dt, file.path(P$res_dir, "02_auto_lineage_marker_overlap_disclosure.tsv"), sep = "\t")

assign_lineages <- function(sc_l) {
  max_lin <- colnames(sc_l)[max.col(sc_l, ties.method = "first")]
  max_val <- apply(sc_l, 1, max)
  sorted_v <- t(apply(sc_l, 1, sort, decreasing = TRUE))
  ifelse(max_val >= 0.8 & (sorted_v[, 1] - sorted_v[, 2]) >= 0.3, max_lin, "Ambiguous")
}

cache208 <- file.path(P$cache_dir, "gse208653_lineage_pseudobulk.rds")
if (!file.exists(cache208)) {
  gdir <- file.path(P$r1, "progression_ecology/raw/GSE208653/extracted")
  mtx_files <- sort(list.files(gdir, pattern = "\\.matrix\\.mtx\\.gz$", full.names = TRUE))
  pb208_list <- list(); meta208_list <- list()
  for (mf in mtx_files) {
    pfx <- sub("\\.matrix\\.mtx\\.gz$", "", mf); sname <- basename(pfx)
    mtx <- as(readMM(mf), "CsparseMatrix")
    feat <- fread(paste0(pfx, ".features.tsv.gz"), header = FALSE)
    bc <- fread(paste0(pfx, ".barcodes.tsv.gz"), header = FALSE)
    rownames(mtx) <- make.unique(feat$V2); colnames(mtx) <- bc$V1
    umi <- colSums(mtx); nfeat <- diff(mtx@p)
    mt_g <- grep("^MT-", rownames(mtx), value = TRUE)
    pct_mt <- if (length(mt_g) > 0) colSums(mtx[mt_g, , drop = FALSE]) / pmax(umi, 1) * 100 else rep(0, ncol(mtx))
    keep <- umi >= 1000 & nfeat >= 300 & nfeat <= 6000 & pct_mt <= 20
    mtx <- mtx[, keep, drop = FALSE]; libs <- colSums(mtx)
    lc_idx <- function(gs) {
      gs2 <- intersect(gs, rownames(mtx))
      if (length(gs2) == 0) return(rep(0, ncol(mtx)))
      colMeans(log2(sweep(as.matrix(mtx[gs2, , drop = FALSE]), 2, libs, "/") * 1e4 + 1))
    }
    assign_lin <- assign_lineages(cbind(Epi = lc_idx(epi_g), Myeloid = lc_idx(mye_g), T_NK = lc_idx(t_g), Fibro = lc_idx(caf_g), Endo = lc_idx(end_g)))
    stage <- fifelse(grepl("N_HPV_NEG", sname), "Normal_HPVneg", fifelse(grepl("N_1|N_2", sname), "Normal_HPVpos", fifelse(grepl("HSIL", sname), "HSIL", "Cancer")))
    tab_l <- table(assign_lin)
    for (lin in names(tab_l)) {
      if (lin == "Ambiguous" || tab_l[[lin]] < 20) next
      idx <- which(assign_lin == lin); id_pb <- paste0(sname, "__", lin)
      pb208_list[[id_pb]] <- rowSums(mtx[, idx, drop = FALSE])
      meta208_list[[id_pb]] <- data.table(sample_id = id_pb, sample = sname, stage = stage, lineage = lin,
                                          n_cells = length(idx), total_qc_cells = ncol(mtx), cell_fraction = length(idx) / ncol(mtx))
    }
  }
  saveRDS(list(counts = do.call(cbind, pb208_list), metadata = rbindlist(meta208_list)), cache208)
}
obj208 <- readRDS(cache208)
e208   <- norm_logcpm(obj208$counts)
dt208  <- merge(obj208$metadata, score_raw(e208, mods[core_names]), by = "sample_id")
fwrite(dt208, file.path(P$res_dir, "02_gse208653_progression_scores.tsv"), sep = "\t")

pats208 <- intersect(dt208[lineage == "Myeloid"]$sample, dt208[lineage == "Epi"]$sample)
comp208 <- rbindlist(lapply(seg_mods, function(v) {
  d <- sapply(pats208, function(p) dt208[sample == p & lineage == "Myeloid"][[v]][1] - dt208[sample == p & lineage == "Epi"][[v]][1])
  make_seg_row("GSE208653_External_All9", "Normal4_HSIL2_Cancer3", "Myeloid_minus_Epithelial", v, d)
}))

om1_samples <- data.table(
  file = c("NC1.count.txt","NC2.count.txt","NC3.count.txt","CIN1.count.txt","CIN2.count.txt",
           "CESC-Early1.count.txt","CESC-Early2.count.txt","CESC-Early3.count.txt",
           "CESC-Adv1.count.txt","CESC-Adv2.count.txt","CESC-Adv3.count.txt","CESC-Adv4.count.txt","CESC-Adv5.count.txt"),
  sample = c("NC1","NC2","NC3","CIN1","CIN2","Early1","Early2","Early3","Adv1_P4","Adv2_P5","Adv3_P6","Adv4_P7","Adv5_P8"),
  stage = c(rep("Normal", 3), rep("CIN", 2), rep("Early_CESC", 3), rep("Adv_PreRCT", 5)),
  pair_id = c(rep(NA_character_, 8), "P4","P5","P6","P7","P8")
)
om2_samples <- data.table(
  file = c("CC4.1.txt","CC5.1.txt","CC6.1.txt","CC7.1.txt","CC8.1.txt"),
  sample = c("Post_P4","Post_P5","Post_P6","Post_P7","Post_P8"),
  stage = rep("Adv_PostRCT", 5), pair_id = c("P4","P5","P6","P7","P8")
)

cache_om <- file.path(P$cache_dir, "omix_progression_rct_pseudobulk.rds")
if (!file.exists(cache_om)) {
  om1_dir <- file.path(P$r1, "progression_ecology/raw/OMIX001005/extracted")
  om2_dir <- file.path(P$r1, "progression_ecology/raw/OMIX002494/extracted")
  om_pb <- list(); om_meta <- list()
  for (i in seq_len(nrow(om1_samples))) {
    fp_om <- file.path(om1_dir, om1_samples$file[i])
    l2 <- readLines(fp_om, n = 2)
    h1 <- strsplit(l2[1], "\t")[[1]]; r2 <- strsplit(l2[2], "\t")[[1]]
    if (length(r2) == length(h1) + 1L) h1 <- c("cell_barcode", h1)
    dt <- fread(fp_om, skip = 1, header = FALSE, showProgress = FALSE); setnames(dt, h1)
    mat_cg <- as.matrix(dt[, -1, with = FALSE]); genes <- colnames(mat_cg)
    umi <- rowSums(mat_cg); nfeat <- rowSums(mat_cg > 0)
    mt_idx <- grep("^MT-", genes)
    pct_mt <- if (length(mt_idx) > 0) rowSums(mat_cg[, mt_idx, drop = FALSE]) / pmax(umi, 1) * 100 else rep(0, nrow(mat_cg))
    keep <- umi >= 500 & nfeat >= 200 & nfeat <= 6500 & pct_mt <= 25
    mat_cg <- mat_cg[keep, , drop = FALSE]; libs <- rowSums(mat_cg)
    lc_idx <- function(gs) {
      gs2 <- intersect(gs, genes); if (length(gs2) == 0) return(rep(0, nrow(mat_cg)))
      rowMeans(log2(mat_cg[, gs2, drop = FALSE] / libs * 1e4 + 1))
    }
    assign_lin <- assign_lineages(cbind(Epi = lc_idx(epi_g), Myeloid = lc_idx(mye_g), T_NK = lc_idx(t_g), Fibro = lc_idx(caf_g), Endo = lc_idx(end_g)))
    tab_l <- table(assign_lin); sname <- om1_samples$sample[i]
    for (lin in names(tab_l)) {
      if (lin == "Ambiguous" || tab_l[[lin]] < 20) next
      idx <- which(assign_lin == lin); id_pb <- paste0(sname, "__", lin)
      om_pb[[id_pb]] <- colSums(mat_cg[idx, , drop = FALSE])
      om_meta[[id_pb]] <- data.table(sample_id = id_pb, sample = sname, stage = om1_samples$stage[i],
                                     pair_id = om1_samples$pair_id[i], lineage = lin,
                                     n_cells = length(idx), total_qc_cells = nrow(mat_cg), cell_fraction = length(idx) / nrow(mat_cg))
    }
    rm(dt, mat_cg); gc(FALSE)
  }
  for (i in seq_len(nrow(om2_samples))) {
    om2_file <- file.path(om2_dir, om2_samples$file[i])
    hdr2 <- strsplit(readLines(om2_file, n = 1L), "\t", fixed = TRUE)[[1]]
    dt <- fread(om2_file, skip = 1L, header = FALSE, sep = "\t", showProgress = FALSE)
    stopifnot(ncol(dt) == length(hdr2) + 1L)
    setnames(dt, c("gene_id", hdr2))
    genes <- make.unique(as.character(dt[[1]])); mat_gc <- as.matrix(dt[, -1, with = FALSE]); rownames(mat_gc) <- genes
    umi <- colSums(mat_gc); nfeat <- colSums(mat_gc > 0)
    mt_idx <- grep("^MT-", genes)
    pct_mt <- if (length(mt_idx) > 0) colSums(mat_gc[mt_idx, , drop = FALSE]) / pmax(umi, 1) * 100 else rep(0, ncol(mat_gc))
    keep <- umi >= 500 & nfeat >= 200 & nfeat <= 6500 & pct_mt <= 25
    mat_gc <- mat_gc[, keep, drop = FALSE]; libs <- colSums(mat_gc)
    lc_idx <- function(gs) {
      gs2 <- intersect(gs, genes); if (length(gs2) == 0) return(rep(0, ncol(mat_gc)))
      colMeans(log2(sweep(mat_gc[gs2, , drop = FALSE], 2, libs, "/") * 1e4 + 1))
    }
    assign_lin <- assign_lineages(cbind(Epi = lc_idx(epi_g), Myeloid = lc_idx(mye_g), T_NK = lc_idx(t_g), Fibro = lc_idx(caf_g), Endo = lc_idx(end_g)))
    tab_l <- table(assign_lin); sname <- om2_samples$sample[i]
    for (lin in names(tab_l)) {
      if (lin == "Ambiguous" || tab_l[[lin]] < 20) next
      idx <- which(assign_lin == lin); id_pb <- paste0(sname, "__", lin)
      om_pb[[id_pb]] <- rowSums(mat_gc[, idx, drop = FALSE])
      om_meta[[id_pb]] <- data.table(sample_id = id_pb, sample = sname, stage = om2_samples$stage[i],
                                     pair_id = om2_samples$pair_id[i], lineage = lin,
                                     n_cells = length(idx), total_qc_cells = ncol(mat_gc), cell_fraction = length(idx) / ncol(mat_gc))
    }
    rm(dt, mat_gc); gc(FALSE)
  }
  common_g <- Reduce(intersect, lapply(om_pb, names))
  saveRDS(list(counts = do.call(cbind, lapply(om_pb, function(v) v[common_g])), metadata = rbindlist(om_meta)), cache_om)
}
obj_om <- readRDS(cache_om)
e_om   <- norm_logcpm(obj_om$counts)
dt_om  <- merge(obj_om$metadata, score_raw(e_om, mods[core_names]), by = "sample_id")
fwrite(dt_om, file.path(P$res_dir, "02_omix_progression_lineage_scores.tsv"), sep = "\t")

om_xwalk <- rbind(om1_samples[, .(repository = "OMIX001005", raw_file = file, sample, stage, pair_id,
                                  source_note = fifelse(stage == "Normal", "Byte-identical to OMIX002494 N1-N3; Ref[5]=3 endometrial ca donors vs Ref[6]=2 CIN donors (conflict disclosed)", "Ref[5] baseline sample"))],
                  om2_samples[, .(repository = "OMIX002494", raw_file = file, sample, stage, pair_id,
                                  source_note = "Post-RCT = Week 3 on-treatment per Ref[6]")])
om_counts_sum <- dt_om[, .(lineages_ge20 = paste(paste0(lineage, ":", n_cells), collapse = "; "), total_qc_cells = total_qc_cells[1]), by = sample]
fwrite(merge(om_xwalk, om_counts_sum, by = "sample", all.x = TRUE, sort = FALSE),
       file.path(P$res_dir, "02_omix_sample_crosswalk.tsv"), sep = "\t")

pats_om <- intersect(dt_om[stage != "Adv_PostRCT" & lineage == "Myeloid"]$sample,
                     dt_om[stage != "Adv_PostRCT" & lineage == "Epi"]$sample)
comp_om <- rbindlist(lapply(seg_mods, function(v) {
  d <- sapply(pats_om, function(p) dt_om[sample == p & lineage == "Myeloid"][[v]][1] - dt_om[sample == p & lineage == "Epi"][[v]][1])
  make_seg_row("OMIX001005_External_Baseline13", "Normal3_CIN2_Cancer8", "Myeloid_minus_Epithelial", v, d)
}))

pats208_ca <- dt208[stage == "Cancer" & lineage == "Myeloid" & sample %in% pats208, sample]
pats_om_ca <- dt_om[stage %in% c("Early_CESC", "Adv_PreRCT") & lineage == "Myeloid" & sample %in% pats_om, sample]
pats208_nm <- setdiff(pats208, pats208_ca); pats_om_nm <- setdiff(pats_om, pats_om_ca)
stopifnot(length(pats11) + length(pats208_ca) + length(pats_om_ca) == 14L,
          length(pats208_nm) + length(pats_om_nm) == 11L)

make_pooled <- function(label, scope_lbl, p11_use, p208_use, pom_use) {
  rbindlist(lapply(seg_mods, function(v) {
    d11 <- if (length(p11_use)) sapply(p11_use, function(p) dt11[tissue == "tumor" & patient == p & lineage == "macrophage"][[v]][1] - dt11[tissue == "tumor" & patient == p & lineage == "epithelial"][[v]][1]) else numeric()
    d20 <- if (length(p208_use)) sapply(p208_use, function(p) dt208[sample == p & lineage == "Myeloid"][[v]][1] - dt208[sample == p & lineage == "Epi"][[v]][1]) else numeric()
    dom <- if (length(pom_use)) sapply(pom_use, function(p) dt_om[sample == p & lineage == "Myeloid"][[v]][1] - dt_om[sample == p & lineage == "Epi"][[v]][1]) else numeric()
    make_seg_row(label, scope_lbl, "Myeloid_minus_Epithelial", v, c(d11, d20, dom))
  }))
}
nc3_om <- c("NC1", "NC2", "NC3")
make_pooled_avg <- function(label, scope_lbl, avg_pair) {
  rbindlist(lapply(seg_mods, function(v) {
    d11 <- sapply(pats11, function(p) dt11[tissue == "tumor" & patient == p & lineage == "macrophage"][[v]][1] - dt11[tissue == "tumor" & patient == p & lineage == "epithelial"][[v]][1])
    d20 <- sapply(pats208, function(p) dt208[sample == p & lineage == "Myeloid"][[v]][1] - dt208[sample == p & lineage == "Epi"][[v]][1])
    dom <- sapply(pats_om, function(p) dt_om[sample == p & lineage == "Myeloid"][[v]][1] - dt_om[sample == p & lineage == "Epi"][[v]][1])
    names(dom) <- pats_om
    dom_adj <- c(dom[!(names(dom) %in% avg_pair)], mean(dom[avg_pair]))
    make_seg_row(label, scope_lbl, "Myeloid_minus_Epithelial", v, c(d11, d20, dom_adj))
  }))
}
sc_comp <- rbindlist(list(
  comp19, comp11, comp208, comp_om,
  make_pooled("HeldOut_External_InvasiveCancer14", "Invasive_Cancer_Only (3+3+8)", pats11, pats208_ca, pats_om_ca),
  make_pooled("HeldOut_External_NormalPrecancer11", "Normal7_plus_HSIL_CIN4", character(), pats208_nm, pats_om_nm),
  make_pooled("HeldOut_External_AllBaseline25", "Normal7_Precancer4_InvasiveCancer14 (Ref[5] sample-level)", pats11, pats208, pats_om),
  make_pooled("HeldOut_External_OmitOMIXNormals22", "Sensitivity_Excl_NC1_NC2_NC3 (n=22)", pats11, pats208, setdiff(pats_om, nc3_om)),
  make_pooled("HeldOut_External_OmitOMIXNormCIN20", "Sensitivity_Excl_NC1_NC2_NC3_CIN1_CIN2 (n=20)", pats11, pats208, setdiff(pats_om, c(nc3_om, "CIN1", "CIN2"))),
  make_pooled_avg("HeldOut_External_AvgNC1_NC2_24", "Sensitivity_Merge_NC1_NC2 (n=24)", c("NC1", "NC2")),
  make_pooled_avg("HeldOut_External_AvgNC1_NC3_24", "Sensitivity_Merge_NC1_NC3 (n=24)", c("NC1", "NC3")),
  make_pooled_avg("HeldOut_External_AvgNC2_NC3_24", "Sensitivity_Merge_NC2_NC3 (n=24)", c("NC2", "NC3"))
))
sc_comp[, `:=`(fdr_exact_signflip = p.adjust(exact_signflip_p, method = "BH"),
               fdr_sign_binom     = p.adjust(sign_binom_p, method = "BH")), by = cohort]
fwrite(sc_comp, file.path(P$res_dir, "02_scrna_compartment_segregation.tsv"), sep = "\t")

dt208_ep <- dt208[lineage == "Epi"][, stage_rank := match(stage, c("Normal_HPVneg","Normal_HPVpos","HSIL","Cancer"))]
dt208_my <- dt208[lineage == "Myeloid"][, stage_rank := match(stage, c("Normal_HPVneg","Normal_HPVpos","HSIL","Cancer"))]
dtom_ep  <- dt_om[stage != "Adv_PostRCT" & lineage == "Epi"][, stage_rank := match(stage, c("Normal","CIN","Early_CESC","Adv_PreRCT"))]
dtom_my  <- dt_om[stage != "Adv_PostRCT" & lineage == "Myeloid"][, stage_rank := match(stage, c("Normal","CIN","Early_CESC","Adv_PreRCT"))]

# Exact tied-stage Spearman permutation test via C++/Rcpp (conditional on exchangeability)
Rcpp::cppFunction('
NumericVector exact_tied_perm_r6(IntegerVector x, IntegerVector y) {
  int n = x.size();
  long long obs = 0, hits = 0, nt = 0;
  for (int j = 0; j < n; ++j) obs += (long long)x[j] * (long long)y[j];
  long long aobs = std::llabs(obs);
  std::sort(y.begin(), y.end());
  do {
    long long val = 0;
    for (int j = 0; j < n; ++j) val += (long long)x[j] * (long long)y[j];
    if (std::llabs(val) >= aobs) hits++;
    nt++;
  } while (std::next_permutation(y.begin(), y.end()));
  return NumericVector::create((double)hits, (double)nt, (double)hits / (double)nt);
}
')
rr_int <- function(x) as.integer(2 * rank(x) - length(x) - 1)

prog_trends <- rbindlist(lapply(c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mtx_Epi","Mtx_Mac","Mac_Marker"), function(v) {
  c1 <- suppressWarnings(cor.test(dt208_ep[[v]], dt208_ep$stage_rank, method = "spearman"))
  c2 <- suppressWarnings(cor.test(dt208_my[[v]], dt208_my$stage_rank, method = "spearman"))
  c3 <- suppressWarnings(cor.test(dtom_ep[[v]],  dtom_ep$stage_rank,  method = "spearman"))
  c4 <- suppressWarnings(cor.test(dtom_my[[v]],  dtom_my$stage_rank,  method = "spearman"))
  p1 <- exact_tied_perm_r6(rr_int(dt208_ep[[v]]), rr_int(dt208_ep$stage_rank))
  p2 <- exact_tied_perm_r6(rr_int(dt208_my[[v]]), rr_int(dt208_my$stage_rank))
  p3 <- exact_tied_perm_r6(rr_int(dtom_ep[[v]]),  rr_int(dtom_ep$stage_rank))
  p4 <- exact_tied_perm_r6(rr_int(dtom_my[[v]]),  rr_int(dtom_my$stage_rank))
  rbind(
    data.table(cohort = "GSE208653", lineage = "Epithelial", n = nrow(dt208_ep), module = v, spearman_rho = as.numeric(c1$estimate), p_value = c1$p.value, exact_tied_perm_hits = p1[1], exact_tied_perm_total = p1[2], exact_tied_perm_p = p1[3]),
    data.table(cohort = "GSE208653", lineage = "Myeloid",    n = nrow(dt208_my), module = v, spearman_rho = as.numeric(c2$estimate), p_value = c2$p.value, exact_tied_perm_hits = p2[1], exact_tied_perm_total = p2[2], exact_tied_perm_p = p2[3]),
    data.table(cohort = "OMIX001005_baseline", lineage = "Epithelial", n = nrow(dtom_ep), module = v, spearman_rho = as.numeric(c3$estimate), p_value = c3$p.value, exact_tied_perm_hits = p3[1], exact_tied_perm_total = p3[2], exact_tied_perm_p = p3[3]),
    data.table(cohort = "OMIX001005_baseline", lineage = "Myeloid",    n = nrow(dtom_my), module = v, spearman_rho = as.numeric(c4$estimate), p_value = c4$p.value, exact_tied_perm_hits = p4[1], exact_tied_perm_total = p4[2], exact_tied_perm_p = p4[3])
  )
}))
prog_trends[, fdr_within_stratum6 := p.adjust(p_value, method = "BH"), by = .(cohort, lineage)]
prog_trends[, `:=`(
  fdr_all24_exploratory = p.adjust(p_value, method = "BH"),
  q24_primary_OM13_family = p.adjust(p_value, method = "BH"),
  q24_exact_perm_within_family = p.adjust(exact_tied_perm_p, method = "BH"),
  bh_family_id = "Primary_24Test_GSE208653_plus_OMIX13"
)]
# Sensitivity: exclude NC1-NC3 from OMIX001005 stage correlation (separate 24-test family)
dtom_ep10 <- dtom_ep[!(sample %in% nc3_om)]
dtom_my10 <- dtom_my[!(sample %in% nc3_om)]
prog_trends_noN <- rbindlist(lapply(c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mtx_Epi","Mtx_Mac","Mac_Marker"), function(v) {
  c1 <- suppressWarnings(cor.test(dt208_ep[[v]], dt208_ep$stage_rank, method = "spearman"))
  c2 <- suppressWarnings(cor.test(dt208_my[[v]], dt208_my$stage_rank, method = "spearman"))
  c3 <- suppressWarnings(cor.test(dtom_ep10[[v]], dtom_ep10$stage_rank, method = "spearman"))
  c4 <- suppressWarnings(cor.test(dtom_my10[[v]], dtom_my10$stage_rank, method = "spearman"))
  p1 <- exact_tied_perm_r6(rr_int(dt208_ep[[v]]), rr_int(dt208_ep$stage_rank))
  p2 <- exact_tied_perm_r6(rr_int(dt208_my[[v]]), rr_int(dt208_my$stage_rank))
  p3 <- exact_tied_perm_r6(rr_int(dtom_ep10[[v]]), dtom_ep10$stage_rank |> rr_int())
  p4 <- exact_tied_perm_r6(rr_int(dtom_my10[[v]]), dtom_my10$stage_rank |> rr_int())
  rbind(
    data.table(cohort = "GSE208653", lineage = "Epithelial", n = nrow(dt208_ep), module = v, spearman_rho = as.numeric(c1$estimate), p_value = c1$p.value, exact_tied_perm_hits = p1[1], exact_tied_perm_total = p1[2], exact_tied_perm_p = p1[3]),
    data.table(cohort = "GSE208653", lineage = "Myeloid",    n = nrow(dt208_my), module = v, spearman_rho = as.numeric(c2$estimate), p_value = c2$p.value, exact_tied_perm_hits = p2[1], exact_tied_perm_total = p2[2], exact_tied_perm_p = p2[3]),
    data.table(cohort = "OMIX001005_NoNormals10", lineage = "Epithelial", n = nrow(dtom_ep10), module = v, spearman_rho = as.numeric(c3$estimate), p_value = c3$p.value, exact_tied_perm_hits = p3[1], exact_tied_perm_total = p3[2], exact_tied_perm_p = p3[3]),
    data.table(cohort = "OMIX001005_NoNormals10", lineage = "Myeloid",    n = nrow(dtom_my10), module = v, spearman_rho = as.numeric(c4$estimate), p_value = c4$p.value, exact_tied_perm_hits = p4[1], exact_tied_perm_total = p4[2], exact_tied_perm_p = p4[3])
  )
}))
prog_trends_noN[, fdr_within_stratum6 := p.adjust(p_value, method = "BH"), by = .(cohort, lineage)]
prog_trends_noN[, `:=`(
  fdr_all24_exploratory = p.adjust(p_value, method = "BH"),
  q24_sensitivity_OM10_family = p.adjust(p_value, method = "BH"),
  q24_exact_perm_within_family = p.adjust(exact_tied_perm_p, method = "BH"),
  bh_family_id = "Sensitivity_24Test_GSE208653_plus_OMIX10_NoNormals"
)]
# Attach sensitivity q24_OM10 onto shared GSE208653 rows for explicit transparency!
prog_trends[, q24_sensitivity_OM10_family := NA_real_]
g208_noN <- prog_trends_noN[cohort == "GSE208653", .(cohort, lineage, module, q24_sens = q24_sensitivity_OM10_family)]
prog_trends[g208_noN, on = .(cohort, lineage, module), q24_sensitivity_OM10_family := i.q24_sens]
om10_rows <- prog_trends_noN[cohort == "OMIX001005_NoNormals10"][, q24_primary_OM13_family := NA_real_]
prog_all36 <- rbind(prog_trends, om10_rows, use.names = TRUE)
# Carry both exact-P adjustments for all 12 GSE208653 rows shared by the two families.
stopifnot(sum(!is.na(prog_all36$q24_primary_OM13_family)) == 24L,
          sum(!is.na(prog_all36$q24_sensitivity_OM10_family)) == 24L)
prog_all36[!is.na(q24_primary_OM13_family), q24_exact_OM13 := p.adjust(exact_tied_perm_p, "BH")]
prog_all36[!is.na(q24_sensitivity_OM10_family), q24_exact_OM10 := p.adjust(exact_tied_perm_p, "BH")]
prog_all36[, `:=`(q36_union_all_rows = p.adjust(p_value, method = "BH"),
                  q36_union_exact_perm = p.adjust(exact_tied_perm_p, method = "BH"))]
fwrite(prog_all36, file.path(P$res_dir, "02_scrna_progression_trends.tsv"), sep = "\t")

# Sample & Donor Disposition Inventory (explicitly removes unconditional "45Unique" claim)
donor_inv <- data.table(
  cohort = c("GSE197461", "GSE297041_discovery", "GSE297041_longitudinal_heldout", "GSE297041_excluded_no_baseline",
             "E-MTAB-11948", "GSE208653", "OMIX001005_OMIX002494", "GSE236738"),
  baseline_or_analyzed_tissue_samples = c(8L, 5L, 4L, 0L, 3L, 9L, 13L, 3L),
  total_samples_profiled = c(8L, 5L, 12L, 1L, 6L, 9L, 18L, 6L),
  dual_compartment_ge20_samples = c(8L, 5L, 11L, 0L, 5L, 9L, 14L, 5L),
  confirmed_independent_donors_min = c(8L, 5L, 4L, 0L, 3L, 9L, 12L, 3L),
  confirmed_independent_donors_max = c(8L, 5L, 4L, 0L, 3L, 9L, 13L, 3L),
  donor_provenance_and_assumption_note = c(
    "Stage 1 discovery & Stage 2 reference (5 ADC, 3 SCC; untreated invasive cancer)",
    "Stage 1 pre-RT-only discovery donors (324,325,327,330,332; 32,557 cells in UMAP)",
    "Stage 3 paired CCRT donors (322,323,326,331; 47,708 cells across 12 visits; 322_on_RT_1 has 150 cells [4 Epi, 1 Myeloid] -> 11 dual >=20 visits & 7 paired D_cross contrasts)",
    "Donor 321 (on_RT_2 only; 1,155 cells in UMAP) excluded from paired analyses due to absent pre_RT baseline",
    "Stage 2 external invasive tumors (n=3) + adjacent normal (6 samples; 20,547 author epithelial cells; n=1 paired CNA_high vs CNA_low & n=2 all-epi pairs)",
    "Stage 2 external progression cross-section (4 Normal, 2 HSIL, 3 Cancer; auto myeloid markers share 4/8 w/ K, 0/8 w/ M)",
    "13 baseline tissue samples (NC1-3 byte-identical to N1-3, not double-counted). Ref[5] Sci Adv reports 3 endometrial cancer donors (total 45 across 6 cohorts); Ref[6] STTT reports 2 CIN donors for 3 normals (total 44, assuming no unrecorded overlap w/ CIN lesion samples). 18 profiled samples incl. P4-P8 Week-3 Post-RCT.",
    "Stage 3 external paired TN vs On-CCRT donors (3 unique patients, 6 samples; 2 retain >=20 epithelial cells on CCRT)"
  )
)
fwrite(donor_inv, file.path(P$res_dir, "02_scrna_sample_and_donor_inventory.tsv"), sep = "\t")

# 3. Real 81,420-Cell UMAP Manifold (10 donors, 18 visits, 351 donor-visit-clusters)
cells29 <- fread(file.path(P$r1, "preprocessing/GSE297041/GSE297041_cell_metadata_minimal.tsv.gz"))
cells29[, patient_id := as.character(patient_id)]
g29c <- readRDS(file.path(P$r1, "preprocessing/GSE297041/GSE297041_patient_time_cluster_pseudobulk_counts.rds"))
g29c$metadata[, patient_id := as.character(patient_id)]
e29c_all <- norm_logcpm(g29c$counts)
umap_mods <- mods[c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mtx_Mac","Mtx_Epi","Mac_Marker","Epi_Marker")]
sc29c_all <- merge(g29c$metadata[, .(pseudobulk_id, patient_id, timepoint, cluster, fine_annotation, broad_lineage, n_cells_pb = n_cells)],
                   score_raw(e29c_all, umap_mods), by.x = "pseudobulk_id", by.y = "sample_id")
cells29_mapped <- merge(
  cells29[, .(cell_id, patient_id, timepoint, cluster, fine_annotation, broad_lineage, UMAP_1, UMAP_2)],
  sc29c_all[, .(patient_id, timepoint, cluster, mTORC1_MetabCore, Mtx_Mac, Mtx_Epi, Mac_Marker, Epi_Marker, n_cells_pb)],
  by = c("patient_id", "timepoint", "cluster"), all.x = TRUE, sort = FALSE
)
cells29_mapped[, donor_role := fifelse(patient_id %in% c("324","325","327","330","332"), "Discovery_PreRT5",
                                fifelse(patient_id %in% c("322","323","326","331"), "HeldOut_Longitudinal4", "Excluded_NoBaseline1"))]
stopifnot(nrow(cells29_mapped) == 81420L, uniqueN(cells29_mapped$patient_id) == 10L,
          uniqueN(cells29_mapped[, .(patient_id, timepoint)]) == 18L,
          uniqueN(cells29_mapped[, .(patient_id, timepoint, cluster)]) == 351L)
fwrite(cells29_mapped, file.path(P$res_dir, "02_gse297041_umap_cells_81420.tsv.gz"), sep = "\t")

umap_centroids <- cells29_mapped[, .(
  n_cells = .N, UMAP_1_med = median(UMAP_1), UMAP_2_med = median(UMAP_2),
  mean_mTORC1_MetabCore = mean(mTORC1_MetabCore, na.rm = TRUE), mean_Mtx_Mac = mean(Mtx_Mac, na.rm = TRUE),
  mean_Mtx_Epi = mean(Mtx_Epi, na.rm = TRUE), mean_Mac_Marker = mean(Mac_Marker, na.rm = TRUE)
), by = .(broad_lineage)][order(-n_cells)]
fwrite(umap_centroids, file.path(P$res_dir, "02_gse297041_umap_lineage_centroids.tsv"), sep = "\t")

# 4. GeoMx DSP (186 segments / 93 paired ROIs / 6 patients) & Visium (4,175 spots)
sp   <- readRDS(file.path(P$r1, "spatial_ecology/GSE316098_locked_axes_v1/data/processed/GSE316098_spatial_preprocessed.rds"))
dtsp <- merge(sp$metadata, score_raw(sp$log2_q3, mods[core_names]), by.x = "matrix_sample_id", by.y = "sample_id")
stopifnot(nrow(dtsp) == 186L, sum(dtsp$compartment == "epi") == 93L, sum(dtsp$compartment == "stroma") == 93L, uniqueN(dtsp$patient_id) == 6L)
fwrite(dtsp, file.path(P$res_dir, "02_gse316098_geomx_roi_scores.tsv"), sep = "\t")

pat_sp <- dtsp[, lapply(.SD, mean), by = .(patient_id, compartment), .SDcols = core_names]
wsp    <- dcast(pat_sp, patient_id ~ compartment, value.var = core_names)
geomx_comp <- rbindlist(lapply(core_names, function(v) {
  d <- wsp[[paste0(v, "_epi")]] - wsp[[paste0(v, "_stroma")]]
  data.table(module = v, n_patients = length(d), n_paired_rois = 93L, n_segments = 186L,
             mean_epi_minus_stroma = mean(d), median_diff = median(d), n_pos_epi = sum(d > 0),
             exact_signflip_p = exact_signflip_p(d), wilcox_signedrank_p = wilcox_signedrank_p(d))
}))
geomx_comp[, fdr_19modules := p.adjust(exact_signflip_p, method = "BH")]
fwrite(geomx_comp, file.path(P$res_dir, "02_gse316098_paired_compartment_tests.tsv"), sep = "\t")

dtsp_silva <- dtsp[silva_pattern %in% c("A","B","C") & within_case_pattern_role %in% c("lower","higher"),
                   lapply(.SD, mean), by = .(patient_id, compartment, within_case_pattern_role), .SDcols = core_names]
wsil <- dcast(dtsp_silva, patient_id + compartment ~ within_case_pattern_role, value.var = core_names)
silva_tests <- rbindlist(lapply(c("epi","stroma"), function(cmp) {
  sub <- wsil[compartment == cmp]
  rbindlist(lapply(c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","Mac_Marker","CAF_Marker"), function(v) {
    d <- na.omit(sub[[paste0(v, "_higher")]] - sub[[paste0(v, "_lower")]])
    data.table(compartment = cmp, module = v, n_patients = length(d), mean_higher_minus_lower = mean(d),
               n_pos = sum(d > 0), exact_signflip_p = exact_signflip_p(d))
  }))
}))
fwrite(silva_tests, file.path(P$res_dir, "02_gse316098_silva_progression.tsv"), sep = "\t")

vdir <- file.path(P$r1, "progression_ecology/raw/GSE208654/extracted")
sections <- list(Normal = "GSM6360689_N", HSIL = "GSM6360690_HSIL", SCC = "GSM6360691_SCC", ADC = "GSM6360692_ADC")
vis <- rbindlist(lapply(names(sections), function(sec) {
  pfx <- file.path(vdir, sections[[sec]])
  mtx <- as(readMM(paste0(pfx, ".matrix.mtx.gz")), "CsparseMatrix")
  feat <- fread(paste0(pfx, ".features.tsv.gz"), header = FALSE); bc <- fread(paste0(pfx, ".barcodes.tsv.gz"), header = FALSE)
  rownames(mtx) <- make.unique(feat$V2); colnames(mtx) <- paste0(sec, "_", bc$V1)
  umi <- colSums(mtx); keep <- umi >= 1000; mtx <- mtx[, keep, drop = FALSE]; libs <- colSums(mtx)
  lcpm <- log2(sweep(as.matrix(mtx), 2, libs, "/") * 1e4 + 1)
  sr <- score_raw(lcpm, mods[c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mac_Marker","Epi_Marker")])
  sr[, `:=`(section = sec, umi = umi[keep])]; sr
}))
fwrite(vis, file.path(P$res_dir, "02_gse208654_visium_spot_scores.tsv.gz"), sep = "\t")
vis_sum <- vis[, .(n_spots = .N, med_umi = median(umi),
                   Mtx_Mac = mean(Mtx_Mac), Mtx_Epi = mean(Mtx_Epi), mTORC1_MetabCore = mean(mTORC1_MetabCore),
                   Mac_Marker = mean(Mac_Marker), Epi_Marker = mean(Epi_Marker),
                   rho_MtxMac_Mac = cor(Mtx_Mac, Mac_Marker, method = "spearman"), rho_MtxMac_Epi = cor(Mtx_Mac, Epi_Marker, method = "spearman"),
                   rho_MtxEpi_Epi = cor(Mtx_Epi, Epi_Marker, method = "spearman"), rho_MtxEpi_Mac = cor(Mtx_Epi, Mac_Marker, method = "spearman"),
                   rho_MtxEpi_mTORMetab = cor(Mtx_Epi, mTORC1_MetabCore, method = "spearman"), rho_mTORMetab_Epi = cor(mTORC1_MetabCore, Epi_Marker, method = "spearman")), by = section]
fwrite(vis_sum, file.path(P$res_dir, "02_gse208654_visium_summary.tsv"), sep = "\t")

# ==========================================================
# 5. Sensitivity analyses:
#    (a) 14 External Invasive Cancers Across 3 Harmonization Tiers (Raw Matrix Re-annotation,
#        Unified 5-Lineage Marker Classifier + Strict QC + 16,800 Common Genes, 20,000 Stratified Bootstraps)
#    (b) 25 / 22 / 24 Baseline Tissue Harmonization Sensitivity (E-MTAB BroadMyeloid vs Macrophage)
#    (c) GeoMx GSE316098 Invasive Silva A/B/C (68 pairs) vs Normal (25 pairs) Patient-Level Separation
#    (d) Visium GSE208654 Coordinate Availability Audit
# ==========================================================
# Verify E-MTAB myeloid_total == macrophage + neutrophil exact count sum
em_raw_pb <- readRDS(file.path(P$r2, "preprocessing/E-MTAB-11948/E_MTAB_11948_patient_tissue_lineage_pseudobulk_counts.rds"))
for (smp_i in unique(em_raw_pb$metadata$sample)) {
  sm_i <- em_raw_pb$metadata[sample == smp_i]
  stopifnot(identical(as.numeric(em_raw_pb$counts[, sm_i[lineage == "myeloid_total", pseudobulk_id]]),
                      as.numeric(rowSums(em_raw_pb$counts[, sm_i[lineage %in% c("macrophage", "neutrophil"), pseudobulk_id], drop = FALSE]))))
}

cache_u14 <- file.path(P$cache_dir, "external14_unified_raw_strict_pseudobulk.rds")
if (!file.exists(cache_u14)) {
  mk_sets <- list(Epi = epi_g, Myeloid = mye_g, T_NK = t_g, Fibro = caf_g, Endo = end_g)
  agg_strict_raw <- function(mat, d_code, coh_nm) {
    lib <- colSums(mat)
    nfeat <- if (inherits(mat, "sparseMatrix")) diff(mat@p) else colSums(mat > 0)
    mt_pct <- 100 * colSums(mat[grepl("^MT-", rownames(mat)), , drop = FALSE]) / pmax(lib, 1)
    keep <- (lib >= 1000) & (nfeat >= 300) & (nfeat <= 6000) & (mt_pct <= 20)
    mat <- mat[, keep, drop = FALSE]; lib <- lib[keep]
    sc_m <- vapply(mk_sets, function(gs) {
      subm <- as.matrix(mat[intersect(gs, rownames(mat)), , drop = FALSE])
      colMeans(log2(1 + sweep(subm, 2, pmax(lib, 1), "/") * 1e4))
    }, numeric(length(lib)))
    win <- max.col(sc_m, ties.method = "first"); topv <- sc_m[cbind(seq_along(win), win)]
    sc_m[cbind(seq_along(win), win)] <- -Inf; secv <- apply(sc_m, 1, max)
    good <- (topv >= 0.8) & ((topv - secv) >= 0.3)
    ie <- good & (win == 1L); im <- good & (win == 2L)
    cnt <- cbind(as.numeric(mat %*% (ie * 1.0)), as.numeric(mat %*% (im * 1.0)))
    rownames(cnt) <- rownames(mat); colnames(cnt) <- paste0(d_code, c("__Epi", "__Myeloid"))
    list(counts = cnt, meta = data.table(donor_code = d_code, cohort = coh_nm, n_qc = ncol(mat), n_epi = sum(ie), n_mye = sum(im)))
  }
  u14_list <- list()
  for (k in 1:3) {
    fp <- file.path(P$r2, "raw/E-MTAB-11948", sprintf("sample%dmatrix.mtx.gz", k))
    m <- as(readMM(fp), "CsparseMatrix")
    ft <- fread(sub("matrix\\.mtx\\.gz$", "features.tsv.gz", fp), header = FALSE)
    rownames(m) <- make.unique(as.character(ft[[2]]))
    u14_list[[sprintf("E%02d", k)]] <- agg_strict_raw(m, sprintf("E%02d", k), "E-MTAB-11948")
  }
  g208_ca <- sort(list.files(file.path(P$r1, "progression_ecology/raw/GSE208653/extracted"), pattern = "_(SCC|ADC)_.*matrix\\.mtx\\.gz$", full.names = TRUE))
  for (k in seq_along(g208_ca)) {
    fp <- g208_ca[k]; m <- as(readMM(fp), "CsparseMatrix")
    ft <- fread(sub("matrix\\.mtx\\.gz$", "features.tsv.gz", fp), header = FALSE)
    rownames(m) <- make.unique(as.character(ft[[2]]))
    u14_list[[sprintf("G%02d", k)]] <- agg_strict_raw(m, sprintf("G%02d", k), "GSE208653")
  }
  om_ca_files <- c(sprintf("CESC-Adv%d.count.txt", 1:5), sprintf("CESC-Early%d.count.txt", 1:3))
  for (k in seq_along(om_ca_files)) {
    fp <- file.path(P$r1, "progression_ecology/raw/OMIX001005/extracted", om_ca_files[k])
    hdr <- strsplit(readLines(fp, n = 1L), "\t", fixed = TRUE)[[1]]
    dt_o <- fread(fp, skip = 1L, header = FALSE, sep = "\t", showProgress = FALSE)
    m <- t(as.matrix(dt_o[, -1, with = FALSE])); rownames(m) <- hdr
    u14_list[[sprintf("O%02d", k)]] <- agg_strict_raw(m, sprintf("O%02d", k), "OMIX001005")
    rm(dt_o, m); gc(FALSE)
  }
  common14 <- Reduce(intersect, lapply(u14_list, function(x) rownames(x$counts)))
  saveRDS(list(
    common_genes = common14,
    counts = do.call(cbind, lapply(u14_list, function(x) x$counts[common14, , drop = FALSE])),
    meta = rbindlist(lapply(u14_list, `[[`, "meta"))
  ), cache_u14)
}
u14_obj <- readRDS(cache_u14)
stopifnot(length(u14_obj$common_genes) == 16800L, nrow(u14_obj$meta) == 14L)
sc_u14 <- score_raw(norm_logcpm(u14_obj$counts), mods[c("mTORC1_MetabCore", "Mtx_Mac", "Mac_Marker", "Mtx_Epi")])

# Build 3-tier 14-donor table
mk_t12 <- function(tier_lbl, em_lin) {
  em_sub <- dt11[tissue == "tumor"]
  em_p <- sort(unique(em_sub$patient))
  r_em <- rbindlist(lapply(seq_along(em_p), function(k) {
    pt <- em_p[k]; mr <- em_sub[patient == pt & lineage == em_lin]; er <- em_sub[patient == pt & lineage == "epithelial"]
    data.table(tier = tier_lbl, cohort = "E-MTAB-11948", donor_code = sprintf("E%02d", k), donor_id = pt,
               n_epi = er$n_cells, n_mye = mr$n_cells,
               A_mye_minus_epi = mr$mTORC1_MetabCore - er$mTORC1_MetabCore,
               M_mye_minus_epi = mr$Mtx_Mac - er$Mtx_Mac,
               K_mye_minus_epi = mr$Mac_Marker - er$Mac_Marker,
               E_mye_minus_epi = mr$Mtx_Epi - er$Mtx_Epi)
  }))
  g_sub <- dt208[stage == "Cancer"]; g_p <- sort(unique(g_sub$sample))
  r_g <- rbindlist(lapply(seq_along(g_p), function(k) {
    pt <- g_p[k]; mr <- g_sub[sample == pt & lineage == "Myeloid"]; er <- g_sub[sample == pt & lineage == "Epi"]
    data.table(tier = tier_lbl, cohort = "GSE208653", donor_code = sprintf("G%02d", k), donor_id = pt,
               n_epi = er$n_cells, n_mye = mr$n_cells,
               A_mye_minus_epi = mr$mTORC1_MetabCore - er$mTORC1_MetabCore,
               M_mye_minus_epi = mr$Mtx_Mac - er$Mtx_Mac,
               K_mye_minus_epi = mr$Mac_Marker - er$Mac_Marker,
               E_mye_minus_epi = mr$Mtx_Epi - er$Mtx_Epi)
  }))
  o_sub <- dt_om[stage %in% c("Adv_PreRCT", "Early_CESC")]
  o_ord <- c(paste0("Adv", 1:5, "_P", 4:8), paste0("Early", 1:3))
  r_o <- rbindlist(lapply(seq_along(o_ord), function(k) {
    pt <- o_ord[k]; mr <- o_sub[sample == pt & lineage == "Myeloid"]; er <- o_sub[sample == pt & lineage == "Epi"]
    data.table(tier = tier_lbl, cohort = "OMIX001005", donor_code = sprintf("O%02d", k), donor_id = pt,
               n_epi = er$n_cells, n_mye = mr$n_cells,
               A_mye_minus_epi = mr$mTORC1_MetabCore - er$mTORC1_MetabCore,
               M_mye_minus_epi = mr$Mtx_Mac - er$Mtx_Mac,
               K_mye_minus_epi = mr$Mac_Marker - er$Mac_Marker,
               E_mye_minus_epi = mr$Mtx_Epi - er$Mtx_Epi)
  }))
  rbindlist(list(r_em, r_g, r_o))
}

r_t3 <- rbindlist(lapply(seq_len(nrow(u14_obj$meta)), function(i) {
  dc <- u14_obj$meta$donor_code[i]
  er <- sc_u14[sample_id == paste0(dc, "__Epi")]
  mr <- sc_u14[sample_id == paste0(dc, "__Myeloid")]
  data.table(tier = "Tier3_Unified_Marker_QC_16800CommonGenes", cohort = u14_obj$meta$cohort[i],
             donor_code = dc, donor_id = dc, n_epi = u14_obj$meta$n_epi[i], n_mye = u14_obj$meta$n_mye[i],
             A_mye_minus_epi = mr$mTORC1_MetabCore - er$mTORC1_MetabCore,
             M_mye_minus_epi = mr$Mtx_Mac - er$Mtx_Mac,
             K_mye_minus_epi = mr$Mac_Marker - er$Mac_Marker,
             E_mye_minus_epi = mr$Mtx_Epi - er$Mtx_Epi)
}))

ext14_3tier_donors <- rbindlist(list(
  mk_t12("Tier1_Original_Mixed_AuthorLabels", "macrophage"),
  mk_t12("Tier2_BroadMyeloid_EMTAB", "myeloid_total"),
  r_t3
))
fwrite(ext14_3tier_donors, file.path(P$res_dir, "02_external14_3tier_donor_scores.tsv"), sep = "\t", na = "NA")

set.seed(20260802L)
ext14_3tier_sum <- rbindlist(lapply(unique(ext14_3tier_donors$tier), function(tr) {
  d <- ext14_3tier_donors[tier == tr]
  by_c <- split(seq_len(nrow(d)), d$cohort)
  rbindlist(lapply(c("M_mye_minus_epi", "E_mye_minus_epi", "A_mye_minus_epi", "K_mye_minus_epi"), function(mc) {
    v <- d[[mc]]
    b <- replicate(20000L, mean(v[unlist(lapply(by_c, function(ix) ix[sample.int(length(ix), replace = TRUE)]), use.names = FALSE)]))
    mn <- switch(mc, M_mye_minus_epi = "Mtx_Mac", E_mye_minus_epi = "Mtx_Epi", A_mye_minus_epi = "mTORC1_MetabCore", K_mye_minus_epi = "Mac_Marker")
    data.table(tier = tr, module = mn, n_donors = nrow(d),
               n_common_genes = if (grepl("16800", tr)) length(u14_obj$common_genes) else NA_integer_,
               mean_myeloid_minus_epithelial = mean(v),
               boot20k_ci_low = quantile(b, 0.025), boot20k_ci_high = quantile(b, 0.975),
               n_pos = sum(v > 0), n_neg = sum(v < 0), exact_signflip_p = exact_signflip_p(v))
  }))
}))
fwrite(ext14_3tier_sum, file.path(P$res_dir, "02_external14_3tier_summary.tsv"), sep = "\t", na = "NA")

# GeoMx GSE316098 stratified by region histology: All 93 pairs vs 68 invasive Silva A/B/C pairs vs 25 normal pairs
roi_delta <- dtsp[, c(
  list(n_seg = .N),
  lapply(.SD, function(v) v[compartment == "epi"] - v[compartment == "stroma"])
), by = .(patient_id, caseid, roi_id, silva_pattern), .SDcols = core_names]
stopifnot(nrow(roi_delta) == 93L, sum(roi_delta$silva_pattern %in% c("A","B","C")) == 68L, sum(roi_delta$silva_pattern == "normal") == 25L)

geomx_pat_strat <- rbindlist(lapply(c("All_93_Pairs", "Invasive_SilvaABC_68_Pairs", "Normal_25_Pairs"), function(sc_tag) {
  sub_r <- switch(sc_tag, All_93_Pairs = roi_delta,
                  Invasive_SilvaABC_68_Pairs = roi_delta[silva_pattern %in% c("A","B","C")],
                  Normal_25_Pairs = roi_delta[silva_pattern == "normal"])
  sub_r[, c(list(region_scope = sc_tag, n_roi_pairs = .N), lapply(.SD, mean)), by = patient_id, .SDcols = core_names]
}))
geomx_pat_strat[, patient_code := sprintf("P%02d", match(patient_id, sort(unique(patient_id))))]
fwrite(geomx_pat_strat, file.path(P$res_dir, "02_gse316098_normal_vs_tumor_patient_means.tsv"), sep = "\t", na = "NA")

geomx_strat_tests <- rbindlist(lapply(unique(geomx_pat_strat$region_scope), function(sc_tag) {
  sd_sub <- geomx_pat_strat[region_scope == sc_tag]
  out <- rbindlist(lapply(core_names, function(v) {
    d <- sd_sub[[v]]; tt <- t.test(d)
    data.table(region_scope = sc_tag, module = v, n_patients = length(d), n_paired_rois = sum(sd_sub$n_roi_pairs),
               mean_epi_minus_stroma = mean(d), t_ci_low = tt$conf.int[1], t_ci_high = tt$conf.int[2],
               n_pos_epi = sum(d > 0), exact_signflip_p = exact_signflip_p(d), wilcox_signedrank_p = wilcox_signedrank_p(d))
  }))
  out[, fdr_19modules := p.adjust(exact_signflip_p, method = "BH")]
  out
}))
fwrite(geomx_strat_tests, file.path(P$res_dir, "02_gse316098_normal_vs_tumor_tests.tsv"), sep = "\t", na = "NA")

# Visium coordinate availability disclosure table
vis_files_all <- sort(list.files(vdir))
fwrite(data.table(
  accession = "GSE208654", n_extracted_files = length(vis_files_all),
  has_spot_pixel_coordinates = any(grepl("position|spatial|scalefactor", vis_files_all, ignore.case = TRUE)),
  note = "Deposit provides 10x barcodes/features/matrix and H&E JPGs for 4 sections without Space Ranger tissue_positions or scale factors; spot overlay prohibited."
), file.path(P$res_dir, "02_visium_archive_coordinate_audit.tsv"), sep = "\t", na = "NA")

fwrite(data.table(
  tier = "Tier3_Unified_Marker_QC_16800CommonGenes",
  n_donors = nrow(r_t3),
  min_umi = 1000L, min_genes = 300L, max_genes = 6000L, max_mt_pct = 20.0,
  n_common_genes = length(u14_obj$common_genes),
  total_epi_cells = sum(r_t3$n_epi),
  total_mye_cells = sum(r_t3$n_mye)
), file.path(P$res_dir, "02_external14_tier3_cell_totals.tsv"), sep = "\t", na = "NA")

cat("=== R10 SCRIPT 02 SUMMARY ===\n")
print(ext14_3tier_sum[module %in% c("Mtx_Mac", "Mtx_Epi", "mTORC1_MetabCore")])
print(geomx_strat_tests[module %in% c("mTORC1_MetabCore", "Mtx_Mac", "Mtx_Epi")])
print_runtime_footer("02_scrna_umaps_spatial_and_cna_R10.R")

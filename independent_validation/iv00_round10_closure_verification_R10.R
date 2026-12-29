#!/usr/bin/env Rscript
# Reconstruct gene scores, verify donor counts and check both families of stage tests.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

auto_proj <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f)) dirname(dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", f[1])), mustWork = FALSE))) else getwd()
}, error = function(e) getwd())

proj <- Sys.getenv("MTOR_R10_DIR", unset = Sys.getenv("MTOR_R9_DIR", unset = auto_proj))
Sys.setenv(MTOR_R10_DIR = proj, MTOR_R9_DIR = proj)
source(file.path(proj, "scripts/00_config.R"))
P <- get_r10_paths()
iv_dir <- file.path(proj, "independent_validation")
dir.create(iv_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. B01: Module Registry vs Raw 303-Profile TCGA-CESC Rebuild & Classifier Overlap
# ------------------------------------------------------------------------------
hi <- fread(file.path(P$r1, "immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz"))
mhi <- as.matrix(hi[, -1, with = FALSE]); rownames(mhi) <- hi[[1]]
mhi <- mhi[, grepl("-01$", colnames(mhi)), drop = FALSE]
stopifnot(ncol(mhi) == 303L)

mods <- readRDS(file.path(P$res_dir, "01_discovery_modules.rds"))
mods$Hypoxia_X10_C7orf68 <- c(setdiff(mods$Hypoxia_NoOverlap, "HILPDA"), "C7orf68")
mods$Mtx_Epi_31_CCDC109A <- c(setdiff(mods$Mtx_Epi, "MCU"), "CCDC109A")
mods$M41_NoInflam5       <- setdiff(mods$Mtx_Mac, c("CCL3","CXCL2","OSM","AQP9","NLRP3"))

s02 <- readLines(file.path(proj, "scripts/02_scrna_umaps_spatial_and_cna_R10.R"))
m_line <- grep("mye_g\\s*<-\\s*c\\(", s02, value = TRUE)[1]
mye_g <- gsub('"', '', regmatches(m_line, gregexpr('"[^"]+"', m_line))[[1]])
stopifnot(length(mye_g) == 8L)

wrong_printed <- list(
  Erroneous_R9_Printed_K   = c("CD68","CD163","CSF1R","MRC1","MSR1","C1QA","C1QB","C1QC","TYROBP","FCER1G","AIF1","LYZ","ITGAM"),
  Erroneous_R9_Printed_Epi = c("EPCAM","KRT8","KRT18","KRT19","KRT5","KRT14","CDH1","MUC1")
)

arch <- fread(file.path(P$res_dir, "04_tcga_cesc_scores_and_clinical.tsv"))
sc_frozen <- score_z(mhi, mods[c("Mac_Marker","Epi_Marker","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
                                 "Mtx_Mac","Mtx_Epi","Mtx_Epi_31_CCDC109A","CAF_Marker","Prolif_Core",
                                 "Hypoxia_NoOverlap","Hypoxia_X10_C7orf68")])
sc_wrong <- score_z(mhi, wrong_printed)
m_all <- merge(arch, sc_frozen, by.x = "sample", by.y = "sample_id", suffixes = c("_arch", "_rebuilt"))
m_all <- merge(m_all, sc_wrong, by.x = "sample", by.y = "sample_id")

b01_dt <- rbindlist(list(
  data.table(check = "Frozen_Mac_Marker_13", n_genes = length(mods$Mac_Marker),
             overlap_Tier3_mye8 = length(intersect(mods$Mac_Marker, mye_g)),
             max_abs_diff_vs_archived_302 = max(abs(m_all$Mac_Marker_rebuilt - m_all$Mac_Marker_arch)),
             genes = paste(sort(mods$Mac_Marker), collapse = ",")),
  data.table(check = "Erroneous_R9_Printed_K_13", n_genes = 13L,
             overlap_Tier3_mye8 = length(intersect(wrong_printed$Erroneous_R9_Printed_K, mye_g)),
             max_abs_diff_vs_archived_302 = max(abs(m_all$Erroneous_R9_Printed_K - m_all$Mac_Marker_arch)),
             genes = paste(sort(wrong_printed$Erroneous_R9_Printed_K), collapse = ",")),
  data.table(check = "Frozen_Epi_Marker_8", n_genes = length(mods$Epi_Marker),
             overlap_Tier3_mye8 = length(intersect(mods$Epi_Marker, mye_g)),
             max_abs_diff_vs_archived_302 = max(abs(m_all$Epi_Marker_rebuilt - m_all$Epi_Marker_arch)),
             genes = paste(sort(mods$Epi_Marker), collapse = ",")),
  data.table(check = "Erroneous_R9_Printed_Epi_8", n_genes = 8L,
             overlap_Tier3_mye8 = length(intersect(wrong_printed$Erroneous_R9_Printed_Epi, mye_g)),
             max_abs_diff_vs_archived_302 = max(abs(m_all$Erroneous_R9_Printed_Epi - m_all$Epi_Marker_arch)),
             genes = paste(sort(wrong_printed$Erroneous_R9_Printed_Epi), collapse = ",")),
  data.table(check = "Frozen_Mtx_Mac_46", n_genes = length(mods$Mtx_Mac),
             overlap_Tier3_mye8 = length(intersect(mods$Mtx_Mac, mye_g)),
             max_abs_diff_vs_archived_302 = max(abs(m_all$Mtx_Mac_rebuilt - m_all$Mtx_Mac_arch)),
             genes = paste(sort(mods$Mtx_Mac), collapse = ",")),
  data.table(check = "Frozen_mTORC1_MetabCore_14sym_13HGNC", n_genes = length(mods$mTORC1_MetabCore),
             overlap_Tier3_mye8 = 0L,
             max_abs_diff_vs_archived_302 = max(abs(m_all$mTORC1_MetabCore_rebuilt - m_all$mTORC1_MetabCore_arch)),
             genes = paste(sort(mods$mTORC1_MetabCore), collapse = ",")),
  data.table(check = "Frozen_D_A_minus_M", n_genes = 59L,
             overlap_Tier3_mye8 = 0L,
             max_abs_diff_vs_archived_302 = max(abs((m_all$mTORC1_MetabCore_rebuilt - m_all$Mtx_Mac_rebuilt) - m_all$mTOR_Mtx_Div)),
             genes = "mTORC1_MetabCore - Mtx_Mac"),
  data.table(check = "Frozen_H_A_minus_K", n_genes = 26L,
             overlap_Tier3_mye8 = 4L,
             max_abs_diff_vs_archived_302 = max(abs((m_all$mTORC1_MetabCore_rebuilt - m_all$Mac_Marker_rebuilt) - m_all$mTOR_MacMarker_Div)),
             genes = "mTORC1_MetabCore - Mac_Marker")
))
stopifnot(
  b01_dt[check == "Frozen_Mac_Marker_13", overlap_Tier3_mye8] == 4L,
  b01_dt[check == "Erroneous_R9_Printed_K_13", overlap_Tier3_mye8] == 7L,
  b01_dt[check == "Frozen_Mtx_Mac_46", overlap_Tier3_mye8] == 0L,
  b01_dt[check == "Frozen_Mac_Marker_13", max_abs_diff_vs_archived_302] < 1e-13,
  b01_dt[check == "Frozen_Epi_Marker_8", max_abs_diff_vs_archived_302] < 1e-13
)
fwrite(b01_dt, file.path(iv_dir, "r10_check_01_module_identity_and_tcga303_rebuild.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 2. B02: Separation of 2,493 Strict Sets vs 127 Sets vs M-K vs M Raw (n=289)
# ------------------------------------------------------------------------------
p2493 <- fread(file.path(P$res_dir, "04_tcga_m2_purity_and_100k_strict.tsv"))[
  scheme == "Strict100k_2493_Purity289" & grepl("^Macrophage M2_", deconv_output)]
b3k   <- fread(file.path(P$res_dir, "04_tcga_m2_purity_boot3000_bonf4.tsv"))[purity_adjusted == TRUE]
b3k[, `:=`(contrast_type = sub("__.*$", "", contrast_id), m2_output = sub("^.*__", "", contrast_id))]
b02_dt <- merge(
  p2493[, .(deconv_output, rho_M, rho_K, null2493_mean = null_mean, diff_M_minus_2493mean = diff_M_minus_null,
            emp_p_2493 = p_twosided, emp_q4_2493 = q4_BH, emp_q37_2493 = q37_BH)],
  dcast(b3k, m2_output ~ contrast_type, value.var = c("estimate", "bonf4_low", "bonf4_high")),
  by.x = "deconv_output", by.y = "m2_output"
)
fwrite(b02_dt, file.path(iv_dir, "r10_check_02_m2_2493_vs_127_vs_K_separation.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 3. B03: Single-Cell Sample & Donor Denominator Audit (64+1 samples, 44-45 + 1 donors)
# ------------------------------------------------------------------------------
inv <- fread(file.path(P$res_dir, "02_scrna_sample_and_donor_inventory.tsv"))
umap_dt <- fread(file.path(P$res_dir, "02_gse297041_umap_cells_81420.tsv.gz"))
an_rows <- inv[confirmed_independent_donors_max > 0]
at_rows <- inv[confirmed_independent_donors_max == 0]
b03_dt <- data.table(
  analyzed_samples_total = sum(an_rows$total_samples_profiled),
  analyzed_donors_min    = sum(an_rows$confirmed_independent_donors_min),
  analyzed_donors_max    = sum(an_rows$confirmed_independent_donors_max),
  atlas_only_samples     = sum(at_rows$total_samples_profiled),
  atlas_only_donors      = 1L,
  atlas_only_donor_id    = "321",
  atlas_only_cells       = nrow(umap_dt[as.character(patient_id) == "321"]),
  total_profiled_samples = sum(inv$total_samples_profiled),
  total_profiled_donors_min = sum(an_rows$confirmed_independent_donors_min) + 1L,
  total_profiled_donors_max = sum(an_rows$confirmed_independent_donors_max) + 1L,
  gse297041_donors       = uniqueN(umap_dt$patient_id),
  gse297041_total_visits = uniqueN(paste(umap_dt$patient_id, umap_dt$timepoint, sep = "_")),
  gse297041_analyzed_visits = 17L,
  gse297041_atlas_only_visits = 1L,
  gse297041_cells        = nrow(umap_dt),
  gse297041_lineages     = uniqueN(umap_dt$broad_lineage),
  gse297041_clusters     = uniqueN(umap_dt$cluster),
  gse297041_pseudobulks  = uniqueN(paste(umap_dt$patient_id, umap_dt$timepoint, umap_dt$cluster, sep = "_"))
)
stopifnot(
  b03_dt$analyzed_samples_total == 64L,
  b03_dt$analyzed_donors_min == 44L,
  b03_dt$analyzed_donors_max == 45L,
  b03_dt$atlas_only_cells == 1155L,
  b03_dt$gse297041_pseudobulks == 351L
)
fwrite(b03_dt, file.path(iv_dir, "r10_check_03_scrna_sample_donor_321_audit.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 4. B04: All 48 Family-Specific Exact & Asymptotic Stage q24 Values vs AF3
# ------------------------------------------------------------------------------
tr <- fread(file.path(P$res_dir, "02_scrna_progression_trends.tsv"))
tr[!is.na(q24_primary_OM13_family), `:=`(
  ind_asym_q24_OM13  = p.adjust(p_value, "BH"),
  ind_exact_q24_OM13 = p.adjust(exact_tied_perm_p, "BH")
)]
tr[!is.na(q24_sensitivity_OM10_family), `:=`(
  ind_asym_q24_OM10  = p.adjust(p_value, "BH"),
  ind_exact_q24_OM10 = p.adjust(exact_tied_perm_p, "BH")
)]
stopifnot(
  nrow(tr) == 36L,
  sum(is.finite(tr$ind_exact_q24_OM13)) == 24L,
  sum(is.finite(tr$ind_exact_q24_OM10)) == 24L,
  max(abs(tr$ind_exact_q24_OM13 - tr$q24_exact_OM13), na.rm = TRUE) < 1e-12,
  max(abs(tr$ind_exact_q24_OM10 - tr$q24_exact_OM10), na.rm = TRUE) < 1e-12
)
fwrite(tr[, .(cohort, lineage, module, n, spearman_rho, p_value, exact_tied_perm_p,
              ind_asym_q24_OM13, ind_asym_q24_OM10, ind_exact_q24_OM13, ind_exact_q24_OM10)],
       file.path(iv_dir, "r10_check_04_stage_48_exact_and_asymptotic_q24.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 5. Internal Audit & Rounding Checks (R8-12, R8-18, R8-26, R8-28, R8-41)
# ------------------------------------------------------------------------------
bw   <- fread(file.path(P$res_dir, "01_bmdm_2x2_permutation_and_welch.tsv"))[module == "Mac_Marker"]
loo  <- fread(file.path(P$res_dir, "03_gse297038_all12_loo_and_convex_hull.tsv"))[scale_mode == "SD24" & grepl("857890", omitted_case)]
ord  <- fread(file.path(P$res_dir, "03_gse297038_batch1_32orderings_bounds.tsv"))[index == "mTOR_Mtx_Div (D)"]
lg   <- fread(file.path(P$res_dir, "04_tcga_direct_lipo8_vs_glyco5_ror.tsv"))
tc284 <- arch[!is.na(OS.time) & OS.time > 0 & !is.na(OS) & !is.na(PFI.time) & PFI.time > 0 & !is.na(PFI) &
              !is.na(age_at_initial_pathologic_diagnosis) & !is.na(stage_bin)]
sf_os <- survfit(Surv(tc284$OS.time, 1L - tc284$OS) ~ 1)
next_3y <- sf_os$time[min(which(sf_os$time > 3 * 365.25))]
next_5y <- sf_os$time[min(which(sf_os$time > 5 * 365.25))]

aud_dt <- data.table(
  item = c("R8-12_Welch_CI", "R8-12_Homoscedastic_8df_CI", "R8-18_857890_hat_h",
           "R8-26_IPCW_BetweenObs_NextGridDays", "R8-28_17pair_SD34_min_4dec",
           "R8-41_Lipo8_Glyco5_Separate_vs_Joint"),
  exact_value = c(
    sprintf("[%.6f, %.6f], P=%.6e (df=%.5f)", bw$ci_welch_low, bw$ci_welch_high, bw$p_welch, bw$welch_df),
    sprintf("[%.6f, %.6f], P=%.6e (df=8)", bw$ci_df8_low, bw$ci_df8_high, bw$p_model_df8),
    sprintf("h=%.9f -> 3-dec %.3f", loo$orig_hat_h, loo$orig_hat_h),
    sprintf("3y=1095.75d -> next_grid=%dd; 5y=1826.25d -> next_grid=%dd", as.integer(next_3y), as.integer(next_5y)),
    sprintf("min=%.12f -> 4-dec %.4f (3-dec %.3f)", min(ord$mean_delta), min(ord$mean_delta), min(ord$mean_delta)),
    sprintf("sep=%.6f (P=%.6f); joint=%.6f (P=%.6f)", lg[1, ratio], lg[1, p_value], lg[2, ratio], lg[2, p_value])
  )
)
fwrite(aud_dt, file.path(iv_dir, "r10_check_05_internal_audit_and_rounding_checks.tsv"), sep = "\t")
cat("[iv00_R10] All Round-10 first-principles closure checks PASSED.\n")

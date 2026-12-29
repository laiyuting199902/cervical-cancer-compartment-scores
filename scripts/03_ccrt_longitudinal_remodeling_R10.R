#!/usr/bin/env Rscript
# Estimate longitudinal changes during chemoradiotherapy.
# Restrict paired comparisons to eligible donors and check sensitivity to influential pairs.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

script_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f)) dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", f[1])), mustWork = FALSE)) else getwd()
})
source(file.path(script_dir, "00_config.R"))
P <- get_r4_paths()

mods <- readRDS(file.path(P$res_dir, "01_discovery_modules.rds"))
eval_names <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
                "mTORC1_Machinery","mTORC1_Spec","mTORC2_Core",
                "Mtx_Strict_Up54","Mtx_Strict_NonISR","Mtx_Strict_ISR14","ISR11_NoOverlap","Mtx_Strict_Down43",
                "Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core","Hypoxia_NoOverlap")

# 1. Longitudinal scRNA cohorts
g29 <- readRDS(file.path(P$r1, "preprocessing/GSE297041/GSE297041_patient_time_lineage_pseudobulk_counts.rds"))
g29$metadata[, patient_id := as.character(patient_id)]
hold_pats29 <- c("322","323","326","331")
m29h <- copy(g29$metadata)[n_cells >= 20 & patient_id %in% hold_pats29]
e29h <- norm_logcpm(g29$counts[, m29h$pseudobulk_id, drop = FALSE])
dt29h <- merge(m29h, score_raw(e29h, mods[eval_names]), by.x = "pseudobulk_id", by.y = "sample_id")
dt29h[, `:=`(mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac, mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker)]
fwrite(dt29h, file.path(P$res_dir, "03_gse297041_heldout_longitudinal_scores.tsv"), sep = "\t")

g29_comp <- as.data.table(read.table(file.path(P$r1, "tables/GSE297041_patient_time_cell_composition.tsv"), header = TRUE, sep = "\t"))
g29_comp[, patient_id := as.character(patient_id)]
h_comp_raw <- g29_comp[patient_id %in% hold_pats29,
                       .(n_cells = sum(n_cells), cell_fraction = sum(cell_fraction), sample_total_cells = sample_total_cells[1]),
                       by = .(patient_id, timepoint, broad_lineage)]
visits12 <- unique(h_comp_raw[, .(patient_id, timepoint, sample_total_cells)])
stopifnot(nrow(visits12) == 12L)
all_lins29 <- sort(unique(g29_comp$broad_lineage))
h_comp_padded <- CJ(patient_id = hold_pats29, timepoint = c("pre_RT", "on_RT_1", "on_RT_2"), broad_lineage = all_lins29)
h_comp_padded <- merge(h_comp_padded, visits12, by = c("patient_id", "timepoint"))
h_comp_padded <- merge(h_comp_padded, h_comp_raw[, .(patient_id, timepoint, broad_lineage, n_cells, cell_fraction)],
                       by = c("patient_id", "timepoint", "broad_lineage"), all.x = TRUE)
h_comp_padded[is.na(n_cells), `:=`(n_cells = 0L, cell_fraction = 0.0)]
fwrite(h_comp_padded, file.path(P$res_dir, "03_gse297041_heldout_composition.tsv"), sep = "\t")

h_comp_summary <- h_comp_padded[, .(
  n_profiled_donors = .N, n_donors_present = sum(n_cells > 0),
  mean_fraction = mean(cell_fraction), mean_pct = 100 * mean(cell_fraction),
  sd_pct = 100 * sd(cell_fraction), se_pct = 100 * sd(cell_fraction) / sqrt(.N)
), by = .(timepoint, broad_lineage)]
fwrite(h_comp_summary, file.path(P$res_dir, "03_gse297041_heldout_composition_summary.tsv"), sep = "\t")

om_obj <- readRDS(file.path(P$cache_dir, "omix_progression_rct_pseudobulk.rds"))
m_om <- copy(om_obj$metadata)[!is.na(pair_id)]
e_om <- norm_logcpm(om_obj$counts[, m_om$sample_id, drop = FALSE])
dt_om <- merge(m_om, score_raw(e_om, mods[eval_names]), by = "sample_id")
dt_om[, `:=`(mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac, mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker)]
fwrite(dt_om, file.path(P$res_dir, "03_omix_paired_rct_scores.tsv"), sep = "\t")

g23 <- readRDS(file.path(P$r2, "preprocessing/GSE236738/GSE236738_patient_treatment_lineage_pseudobulk_counts.rds"))
m23 <- copy(g23$metadata)[n_cells >= 20]
e23 <- norm_logcpm(g23$counts[, m23$pseudobulk_id, drop = FALSE])
dt23 <- merge(m23, score_raw(e23, mods[eval_names]), by.x = "pseudobulk_id", by.y = "sample_id")
dt23[, `:=`(mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac, mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker)]
fwrite(dt23, file.path(P$res_dir, "03_gse236738_ccrt_scores.tsv"), sep = "\t")

sc29_deltas <- rbindlist(lapply(c("myeloid","epithelial_tumor_candidate","CAF_candidate","T_cell","T_NK_cytotoxic"), function(lin) {
  sub <- dt29h[broad_lineage == lin]
  w <- dcast(sub, patient_id ~ timepoint, value.var = c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mac_Marker","mTOR_Mtx_Div","mTOR_MacMarker_Div"))
  rbindlist(lapply(c("on_RT_1","on_RT_2"), function(tp) {
    rbindlist(lapply(c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mac_Marker","mTOR_Mtx_Div","mTOR_MacMarker_Div"), function(v) {
      c1 <- paste0(v, "_", tp); c0 <- paste0(v, "_pre_RT")
      if (!(c1 %in% names(w)) || !(c0 %in% names(w))) return(NULL)
      d <- na.omit(w[[c1]] - w[[c0]]); if (length(d) < 2) return(NULL)
      data.table(cohort = "GSE297041_heldout", lineage = lin, contrast = paste0(tp, "_minus_preRT"), module = v,
                 n_pairs = length(d), mean_delta = mean(d), median_delta = median(d), n_pos = sum(d > 0), n_neg = sum(d < 0))
    }))
  }))
}))
om_deltas <- rbindlist(lapply(c("Myeloid","Epi","T_NK","Fibro"), function(lin) {
  sub <- dt_om[lineage == lin]
  w <- dcast(sub, pair_id ~ stage, value.var = c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","Mac_Marker","mTOR_Mtx_Div","cell_fraction"))
  rbindlist(lapply(c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","Mac_Marker","mTOR_Mtx_Div","cell_fraction"), function(v) {
    c1 <- paste0(v, "_Adv_PostRCT"); c0 <- paste0(v, "_Adv_PreRCT")
    if (!(c1 %in% names(w)) || !(c0 %in% names(w))) return(NULL)
    d <- na.omit(w[[c1]] - w[[c0]]); if (length(d) < 1) return(NULL)
    data.table(cohort = "OMIX_paired_RCT", lineage = lin, contrast = "PostRCT_minus_PreRCT", module = v,
               n_pairs = length(d), mean_delta = mean(d), median_delta = median(d), n_pos = sum(d > 0), n_neg = sum(d < 0))
  }))
}))
g23_deltas <- rbindlist(lapply(c("macrophage","monocyte","neutrophil","dendritic","myeloid_total","epithelial_tumor_candidate","T","fibroblast"), function(lin) {
  sub <- dt23[lineage == lin]
  w <- dcast(sub, patient ~ treatment, value.var = c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","Mac_Marker","mTOR_Mtx_Div","cell_fraction_all_qc"))
  rbindlist(lapply(c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","Mac_Marker","mTOR_Mtx_Div","cell_fraction_all_qc"), function(v) {
    c1 <- paste0(v, "_CCRT"); c0 <- paste0(v, "_TN")
    if (!(c1 %in% names(w)) || !(c0 %in% names(w))) return(NULL)
    d <- na.omit(w[[c1]] - w[[c0]]); if (length(d) < 1) return(NULL)
    data.table(cohort = "GSE236738_CCRT", lineage = lin, contrast = "CCRT_minus_TN", module = v,
               n_pairs = length(d), mean_delta = mean(d), median_delta = median(d), n_pos = sum(d > 0), n_neg = sum(d < 0))
  }))
}))
fwrite(rbindlist(list(sc29_deltas, om_deltas, g23_deltas), fill = TRUE), file.path(P$res_dir, "03_scrna_ccrt_paired_deltas.tsv"), sep = "\t")

# 2. Same-donor cross-compartment contrasts
pair_cross <- function(dt, coh, id_col, tp_col, lin_col, ep_nm, my_nm, t0, t1_vec) {
  ep <- dt[get(lin_col) == ep_nm, .(donor = as.character(get(id_col)), tp = get(tp_col),
                                    A_epi = mTORC1_MetabCore, E_epi = Mtx_Epi, Glyco5_epi = mTOR_Glyco5, Lipo8_epi = mTOR_Lipo8, ep_cells = n_cells)]
  my <- dt[get(lin_col) == my_nm, .(donor = as.character(get(id_col)), tp = get(tp_col),
                                    M_my = Mtx_Mac, K_my = Mac_Marker, my_cells = n_cells)]
  both <- merge(ep, my, by = c("donor", "tp"))
  both[, `:=`(D_cross = A_epi - M_my, H_cross = A_epi - K_my)]
  w <- merge(both[tp == t0], both[tp %in% t1_vec], by = "donor", suffixes = c("_pre", "_on"))
  w[, `:=`(cohort = coh, visit_order = match(tp_on, t1_vec), contrast = paste0(tp_on, "_minus_", t0),
           d_A_epi = A_epi_on - A_epi_pre, d_M_my = M_my_on - M_my_pre, d_K_my = K_my_on - K_my_pre,
           d_D_cross = D_cross_on - D_cross_pre, d_H_cross = H_cross_on - H_cross_pre)]
  w
}
cr_pairs <- rbindlist(list(
  pair_cross(dt29h, "GSE297041_heldout", "patient_id", "timepoint", "broad_lineage", "epithelial_tumor_candidate", "myeloid", "pre_RT", c("on_RT_1", "on_RT_2")),
  pair_cross(dt23,  "GSE236738_CCRT",    "patient",    "treatment", "lineage",       "epithelial_tumor_candidate", "myeloid_total", "TN", "CCRT"),
  pair_cross(dt_om, "OMIX_paired_RCT",   "pair_id",    "stage",     "lineage",       "Epi",                        "Myeloid", "Adv_PreRCT", "Adv_PostRCT")
), fill = TRUE)
cr_pairs[, unique_donor_key := paste0(cohort, ":", donor)]
stopifnot(nrow(cr_pairs) == 10L, uniqueN(cr_pairs$unique_donor_key) == 7L)
fwrite(cr_pairs, file.path(P$res_dir, "03_scrna_cross_compartment_individual_contrasts.tsv"), sep = "\t")

cross_sum <- rbindlist(lapply(c("d_D_cross", "d_H_cross", "d_A_epi", "d_M_my", "d_K_my"), function(mcol) {
  mname <- sub("^d_", "", mcol)
  by_vis <- cr_pairs[, .(summary_level = "By_Cohort_Visit", cohort_or_rule = paste0(cohort, "::", contrast), metric = mname,
                         n_contrasts = .N, n_unique_donors = uniqueN(unique_donor_key), mean_delta = mean(get(mcol)),
                         median_delta = median(get(mcol)), n_pos = sum(get(mcol) > 0), n_neg = sum(get(mcol) < 0),
                         donors = paste(donor, collapse = ",")), by = .(cohort, contrast)][, -c("cohort", "contrast")]
  all10 <- cr_pairs[, .(summary_level = "Pooled_All10_Contrasts_Includes3RepeatDonors", cohort_or_rule = "All_10_Contrasts_Across_7_Donors",
                        metric = mname, n_contrasts = .N, n_unique_donors = uniqueN(unique_donor_key), mean_delta = mean(get(mcol)),
                        median_delta = median(get(mcol)), n_pos = sum(get(mcol) > 0), n_neg = sum(get(mcol) < 0),
                        donors = paste(unique(unique_donor_key), collapse = ";"))]
  lat7  <- cr_pairs[, .SD[which.max(visit_order)], by = unique_donor_key][, .(summary_level = "Unique_Donors_Latest_Visit",
           cohort_or_rule = "One_Contrast_Per_Donor_Latest (n=7)", metric = mname, n_contrasts = .N, n_unique_donors = .N,
           mean_delta = mean(get(mcol)), median_delta = median(get(mcol)), n_pos = sum(get(mcol) > 0), n_neg = sum(get(mcol) < 0),
           donors = paste(unique_donor_key, collapse = ";"))]
  ear7  <- cr_pairs[, .SD[which.min(visit_order)], by = unique_donor_key][, .(summary_level = "Unique_Donors_Earliest_Visit",
           cohort_or_rule = "One_Contrast_Per_Donor_Earliest (n=7)", metric = mname, n_contrasts = .N, n_unique_donors = .N,
           mean_delta = mean(get(mcol)), median_delta = median(get(mcol)), n_pos = sum(get(mcol) > 0), n_neg = sum(get(mcol) < 0),
           donors = paste(unique_donor_key, collapse = ";"))]
  avg7  <- cr_pairs[, .(val = mean(get(mcol))), by = unique_donor_key][, .(summary_level = "Unique_Donors_WithinDonor_Mean",
           cohort_or_rule = "Within_Donor_Mean (n=7)", metric = mname, n_contrasts = .N, n_unique_donors = .N,
           mean_delta = mean(val), median_delta = median(val), n_pos = sum(val > 0), n_neg = sum(val < 0),
           donors = paste(unique_donor_key, collapse = ";"))]
  rbindlist(list(by_vis, all10, lat7, ear7, avg7))
}))
fwrite(cross_sum, file.path(P$res_dir, "03_scrna_cross_compartment_deltas.tsv"), sep = "\t")

donor_rules <- list(
  Latest_Visit_n7   = cr_pairs[, .SD[which.max(visit_order)], by = unique_donor_key],
  Earliest_Visit_n7 = cr_pairs[, .SD[which.min(visit_order)], by = unique_donor_key],
  Donor_Mean_n7     = cr_pairs[, .(d_D_cross = mean(d_D_cross), d_H_cross = mean(d_H_cross)), by = unique_donor_key]
)
dh_cmp <- rbindlist(lapply(names(donor_rules), function(rl) {
  z <- donor_rules[[rl]]; b <- sum(z$d_D_cross < 0 & z$d_H_cross >= 0); c0 <- sum(z$d_H_cross < 0 & z$d_D_cross >= 0)
  data.table(rule = rl, n_unique_donors = nrow(z), D_down = sum(z$d_D_cross < 0), H_down = sum(z$d_H_cross < 0),
             D_only_down = b, H_only_down = c0, exact_McNemar_p = if (b + c0 > 0) binom.test(b, b + c0)$p.value else 1.0,
             mean_D_cross = mean(z$d_D_cross), mean_H_cross = mean(z$d_H_cross),
             mean_D_minus_H = mean(z$d_D_cross - z$d_H_cross), paired_signflip_p = exact_signflip_p(z$d_D_cross - z$d_H_cross))
}))
fwrite(dh_cmp, file.path(P$res_dir, "03_scrna_Dcross_vs_Hcross_donor_tests.tsv"), sep = "\t")

# 3. Mutually exclusive 3-term synthetic bulk decomposition
overlap_labels_23 <- c("B_plasma", "T_CD4_candidate", "T_CD8_candidate", "myeloid_total", "stromal_total")
cells23 <- fread(file.path(P$r2, "preprocessing/GSE236738/GSE236738_cell_metadata_minimal.tsv.gz"), select = c("qc_pass", "sample", "lineage_primary"))
prim23  <- cells23[qc_pass == TRUE & lineage_primary != "unresolved", .N, by = .(sample, lineage = lineage_primary)]
chk23   <- merge(prim23, g23$metadata[!(lineage %in% overlap_labels_23), .(sample, lineage, n_cells, total_qc_cells)], by = c("sample", "lineage"), all = TRUE)
stopifnot(all(chk23$N == chk23$n_cells))

q29_el <- g29$metadata[n_cells >= 20 & patient_id %in% hold_pats29 & timepoint %in% c("pre_RT", "on_RT_2"), .(eligible_cells = sum(n_cells)), by = .(patient_id, timepoint)]
q29_qc <- g29_comp[patient_id %in% hold_pats29 & timepoint %in% c("pre_RT", "on_RT_2"), .(total_qc_cells = sample_total_cells[1]), by = .(patient_id, timepoint)]
q29_m  <- merge(q29_el, q29_qc, by = c("patient_id", "timepoint"))
q29_m[, `:=`(cohort = "GSE297041_heldout", scheme = "Mutually_Exclusive_Primary_Lineages", sample = paste0(patient_id, "_", timepoint),
             ratio = eligible_cells / total_qc_cells, exceeds_qc = eligible_cells > total_qc_cells)]
excl_audit <- rbind(
  q29_m[, .(cohort, scheme, sample, eligible_cells, total_qc_cells, ratio, exceeds_qc)],
  g23$metadata[n_cells >= 20 & !(lineage %in% overlap_labels_23), .(cohort = "GSE236738_CCRT", scheme = "Mutually_Exclusive_Primary_Lineages",
               eligible_cells = sum(n_cells), total_qc_cells = total_qc_cells[1]), by = sample][, `:=`(ratio = eligible_cells / total_qc_cells, exceeds_qc = eligible_cells > total_qc_cells)][, .(cohort, scheme, sample, eligible_cells, total_qc_cells, ratio, exceeds_qc)],
  g23$metadata[n_cells >= 20 & !grepl("total", lineage), .(cohort = "GSE236738_CCRT", scheme = "Legacy_BPlus_NonExclusive_Audit_Comparison",
               eligible_cells = sum(n_cells), total_qc_cells = total_qc_cells[1]), by = sample][, `:=`(ratio = eligible_cells / total_qc_cells, exceeds_qc = eligible_cells > total_qc_cells)][, .(cohort, scheme, sample, eligible_cells, total_qc_cells, ratio, exceeds_qc)]
)
stopifnot(sum(excl_audit[scheme == "Mutually_Exclusive_Primary_Lineages"]$exceeds_qc) == 0L)
fwrite(excl_audit, file.path(P$res_dir, "03_synthetic_bulk_exclusivity_audit.tsv"), sep = "\t")

synth_exact <- function(cnt_mat, meta_dt, pcol, tcol, lcol, t0, t1, ep_nm, coh_lbl) {
  lib <- Matrix::colSums(cnt_mat); rel_mods <- mods[c("mTORC1_MetabCore","Mtx_Mac","Mac_Marker","Mtx_Epi")]
  genes_u <- intersect(rownames(cnt_mat), unique(unlist(rel_mods)))
  cpm_all <- 1e6 * sweep(as.matrix(cnt_mat[genes_u, , drop = FALSE]), 2, lib, "/")
  eval_mix <- function(pids, weights) {
    w_norm <- weights / sum(weights)
    y <- setNames(log2(1 + drop(cpm_all[, pids, drop = FALSE] %*% w_norm)), genes_u)
    sc <- vapply(rel_mods, function(gs) mean(y[intersect(gs, genes_u)]), numeric(1))
    c(sc, mTOR_Mtx_Div = unname(sc["mTORC1_MetabCore"] - sc["Mtx_Mac"]), mTOR_MacMarker_Div = unname(sc["mTORC1_MetabCore"] - sc["Mac_Marker"]))
  }
  pats <- sort(intersect(unique(meta_dt[get(tcol) == t0][[pcol]]), unique(meta_dt[get(tcol) == t1][[pcol]])))
  rbindlist(lapply(pats, function(p) {
    pre <- meta_dt[get(pcol) == p & get(tcol) == t0]; on <- meta_dt[get(pcol) == p & get(tcol) == t1]
    com <- merge(pre, on, by = lcol, suffixes = c("_pre", "_on"))
    tot0 <- eval_mix(pre$pseudobulk_id, pre$n_cells); tot1 <- eval_mix(on$pseudobulk_id, on$n_cells)
    pre0 <- eval_mix(com$pseudobulk_id_pre, com$n_cells_pre); post1 <- eval_mix(com$pseudobulk_id_on, com$n_cells_on)
    post0 <- eval_mix(com$pseudobulk_id_on, com$n_cells_pre); pre1 <- eval_mix(com$pseudobulk_id_pre, com$n_cells_on)
    data.table(cohort = coh_lbl, contrast = paste0(t1, "_minus_", t0), patient = as.character(p),
               has_common_epithelial_ge20 = ep_nm %in% com[[lcol]], module = names(tot0),
               delta_Total_AllEligible = tot1 - tot0, delta_Total_CommonSupport = post1 - pre0,
               delta_FixedBaselineWeights = post0 - pre0, delta_FixedFollowupWeights = post1 - pre1,
               delta_FixedBaselineProfiles = pre1 - pre0, delta_Interaction = (post1 - pre0) - (post0 - pre0) - (pre1 - pre0))
  }))
}
syn_ind <- rbind(
  synth_exact(g29$counts, copy(g29$metadata)[n_cells >= 20 & patient_id %in% hold_pats29], "patient_id", "timepoint", "broad_lineage", "pre_RT", "on_RT_2", "epithelial_tumor_candidate", "GSE297041_heldout_exclusive"),
  synth_exact(g23$counts, copy(g23$metadata)[n_cells >= 20 & !(lineage %in% overlap_labels_23)], "patient", "treatment", "lineage", "TN", "CCRT", "epithelial_tumor_candidate", "GSE236738_CCRT_exclusive")
)
stopifnot(max(abs(syn_ind$delta_Total_CommonSupport - syn_ind$delta_FixedBaselineWeights - syn_ind$delta_FixedBaselineProfiles - syn_ind$delta_Interaction)) < 1e-10)
fwrite(syn_ind, file.path(P$res_dir, "03_synthetic_bulk_individual_patients.tsv"), sep = "\t")
syn_sum <- rbind(
  syn_ind[, .(n_patients = .N, mean_Total_AllEligible = mean(delta_Total_AllEligible), n_neg_Total = sum(delta_Total_AllEligible < 0),
              mean_Total_CommonSupport = mean(delta_Total_CommonSupport), mean_FixedBaselineWeights = mean(delta_FixedBaselineWeights),
              n_neg_FixedBaselineWeights = sum(delta_FixedBaselineWeights < 0), mean_FixedFollowupWeights = mean(delta_FixedFollowupWeights),
              n_neg_FixedFollowupWeights = sum(delta_FixedFollowupWeights < 0), mean_FixedBaselineProfiles = mean(delta_FixedBaselineProfiles),
              n_neg_FixedBaselineProfiles = sum(delta_FixedBaselineProfiles < 0), mean_Interaction = mean(delta_Interaction)), by = .(cohort, contrast, module)],
  syn_ind[cohort == "GSE236738_CCRT_exclusive" & has_common_epithelial_ge20 == TRUE,
          .(cohort = "GSE236738_CCRT_exclusive_CommonEpiOnly2", contrast = contrast[1], n_patients = .N,
            mean_Total_AllEligible = mean(delta_Total_AllEligible), n_neg_Total = sum(delta_Total_AllEligible < 0),
            mean_Total_CommonSupport = mean(delta_Total_CommonSupport), mean_FixedBaselineWeights = mean(delta_FixedBaselineWeights),
            n_neg_FixedBaselineWeights = sum(delta_FixedBaselineWeights < 0), mean_FixedFollowupWeights = mean(delta_FixedFollowupWeights),
            n_neg_FixedFollowupWeights = sum(delta_FixedFollowupWeights < 0), mean_FixedBaselineProfiles = mean(delta_FixedBaselineProfiles),
            n_neg_FixedBaselineProfiles = sum(delta_FixedBaselineProfiles < 0), mean_Interaction = mean(delta_Interaction)), by = module]
)
fwrite(syn_sum, file.path(P$res_dir, "03_synthetic_bulk_decomposition.tsv"), sep = "\t")

# 4. Within-donor/timepoint myeloid subclusters
g29c <- readRDS(file.path(P$r1, "preprocessing/GSE297041/GSE297041_patient_time_cluster_pseudobulk_counts.rds"))
g29c$metadata[, patient_id := as.character(patient_id)]
m29c <- copy(g29c$metadata)[n_cells >= 20 & patient_id %in% hold_pats29]
e29c <- norm_logcpm(g29c$counts[, m29c$pseudobulk_id, drop = FALSE])
dt29c <- merge(m29c, score_raw(e29c, mods[eval_names]), by.x = "pseudobulk_id", by.y = "sample_id")
strip_cl10_5 <- c("CCL3","AQP9","CXCL8","CLEC4E","CCL18","MRC1","CD163","C1QC")
strip_all_my <- c(strip_cl10_5, "FCN1","CD300E","LILRA1","FCGR3B","CXCR2","CSF3R")
dt29c[, `:=`(
  Mtx_Mac_NoNaming2 = colMeans(e29c[intersect(setdiff(mods$Mtx_Mac, c("CCL3","AQP9")), rownames(e29c)), pseudobulk_id, drop = FALSE]),
  Mac_Marker_NoNaming2 = colMeans(e29c[intersect(setdiff(mods$Mac_Marker, c("MRC1","C1QC")), rownames(e29c)), pseudobulk_id, drop = FALSE]),
  Mtx_Mac_NoClusterAnnot = colMeans(e29c[intersect(setdiff(mods$Mtx_Mac, strip_all_my), rownames(e29c)), pseudobulk_id, drop = FALSE]),
  Mac_Marker_NoClusterAnnot = colMeans(e29c[intersect(setdiff(mods$Mac_Marker, strip_all_my), rownames(e29c)), pseudobulk_id, drop = FALSE])
)]
fwrite(dt29c, file.path(P$res_dir, "03_gse297041_heldout_subcluster_scores.tsv"), sep = "\t")

pair_subcluster <- function(dt_in, cl_target, cl_ref, col_M, col_K, scheme_lbl) {
  a <- dt_in[cluster == cl_target, .(patient_id, timepoint, Mt = get(col_M), Kt = get(col_K), ann_t = fine_annotation[1])]
  b <- dt_in[cluster == cl_ref,    .(patient_id, timepoint, Mr = get(col_M), Kr = get(col_K), ann_r = fine_annotation[1])]
  m <- merge(a, b, by = c("patient_id", "timepoint")); m[, `:=`(dM = Mt - Mr, dK = Kt - Kr, d_MminusK = (Mt - Kt) - (Mr - Kr))]
  dm <- m[, .(dM = mean(dM), dK = mean(dK), d_MminusK = mean(d_MminusK)), by = patient_id]
  data.table(cohort = "GSE297041_heldout", comparison = sprintf("Cluster%d (%s) minus Cluster%d (%s)", cl_target, m$ann_t[1], cl_ref, m$ann_r[1]),
             scoring_scheme = scheme_lbl, n_unique_donors = nrow(dm), n_paired_donor_timepoints = nrow(m),
             mean_dM = mean(m$dM), n_pairs_M_higher = sum(m$dM > 0), mean_dK = mean(m$dK), n_pairs_K_higher = sum(m$dK > 0),
             mean_d_MminusK = mean(m$d_MminusK), n_pairs_MminusK_higher = sum(m$d_MminusK > 0),
             donor_level_mean_dM = mean(dm$dM), donor_level_mean_dK = mean(dm$dK), donor_level_mean_d_MminusK = mean(dm$d_MminusK))
}
pair_ext_lin <- function(dt_in, scol, pcol, lcol, lt, lr, coh_lbl) {
  a <- dt_in[get(lcol) == lt, .(s = get(scol), p = get(pcol), Mt = Mtx_Mac, Kt = Mac_Marker)]
  b <- dt_in[get(lcol) == lr, .(s = get(scol), p = get(pcol), Mr = Mtx_Mac, Kr = Mac_Marker)]
  m <- merge(a, b, by = c("s", "p")); m[, `:=`(dM = Mt - Mr, dK = Kt - Kr, d_MminusK = (Mt - Kt) - (Mr - Kr))]
  dm <- m[, .(dM = mean(dM), dK = mean(dK), d_MminusK = mean(d_MminusK)), by = p]
  data.table(cohort = coh_lbl, comparison = sprintf("%s minus %s", lt, lr), scoring_scheme = "Full_Frozen_Modules",
             n_unique_donors = nrow(dm), n_paired_donor_timepoints = nrow(m), mean_dM = mean(m$dM), n_pairs_M_higher = sum(m$dM > 0),
             mean_dK = mean(m$dK), n_pairs_K_higher = sum(m$dK > 0), mean_d_MminusK = mean(m$d_MminusK), n_pairs_MminusK_higher = sum(m$d_MminusK > 0),
             donor_level_mean_dM = mean(dm$dM), donor_level_mean_dK = mean(dm$dK), donor_level_mean_d_MminusK = mean(dm$d_MminusK))
}
dt11 <- fread(file.path(P$res_dir, "02_emtab11948_lineage_scores.tsv"))
fwrite(rbindlist(list(
  pair_subcluster(dt29c, 10, 5, "Mtx_Mac", "Mac_Marker", "Full_Frozen_Modules"),
  pair_subcluster(dt29c, 10, 5, "Mtx_Mac_NoNaming2", "Mac_Marker_NoNaming2", "Exclude_CCL3_AQP9_MRC1_C1QC"),
  pair_subcluster(dt29c, 10, 5, "Mtx_Mac_NoClusterAnnot", "Mac_Marker_NoClusterAnnot", "Exclude_All_Cluster_Annotation_Markers"),
  pair_subcluster(dt29c, 3,  5, "Mtx_Mac", "Mac_Marker", "Full_Frozen_Modules"),
  pair_subcluster(dt29c, 3,  5, "Mtx_Mac_NoClusterAnnot", "Mac_Marker_NoClusterAnnot", "Exclude_All_Cluster_Annotation_Markers"),
  pair_subcluster(dt29c, 1,  5, "Mtx_Mac", "Mac_Marker", "Full_Frozen_Modules"),
  pair_ext_lin(dt23, "sample", "patient", "lineage", "monocyte", "macrophage", "GSE236738_External"),
  pair_ext_lin(dt23, "sample", "patient", "lineage", "neutrophil", "macrophage", "GSE236738_External"),
  pair_ext_lin(dt23, "sample", "patient", "lineage", "dendritic", "macrophage", "GSE236738_External"),
  pair_ext_lin(dt11, "sample", "patient", "lineage", "neutrophil", "macrophage", "E-MTAB-11948_External")
)), file.path(P$res_dir, "03_myeloid_subcluster_state_divergence.tsv"), sep = "\t")

# 5. GSE297038 Paired Bulk CCRT + OLS/HC3 Counterfactuals + Separate 32-Ordering Bounds (D & H)
hdr297 <- strsplit(readLines(gzfile(file.path(P$r2, "raw/GSE297038/GSE297038_17pairs_counts_merged.tsv.gz")), n = 1), "\t")[[1]]
c297   <- fread(file.path(P$r2, "raw/GSE297038/GSE297038_17pairs_counts_merged.tsv.gz"), header = FALSE, skip = 1)
dup_cols <- names(table(hdr297)[table(hdr297) > 1]); keep_cols <- hdr297[!(hdr297 %in% dup_cols)]
setnames(c297, c("gene_id", make.unique(hdr297)))
ens_map <- fread(file.path(P$r2, "raw/GSE151666/GSE151666_cervix_institute_68_fpkm.tsv.gz"), select = 1:2)
ens_map[, gene_id_base := sub("\\..*$", "", gene_id)]
ens_map <- ens_map[nzchar(gene_name) & !duplicated(gene_id_base)]
c297[, gene_id_base := sub("\\..*$", "", gene_id)]
c297 <- merge(ens_map[, .(gene_id_base, gene_name)], c297, by = "gene_id_base")
c297_clean <- c297[, lapply(.SD, sum), by = gene_name, .SDcols = keep_cols]
mat297 <- as.matrix(c297_clean[, -1, with = FALSE]); rownames(mat297) <- c297_clean$gene_name
e297 <- norm_logcpm(mat297)

dt297 <- score_z(e297, mods[eval_names])
dt297[, time := fifelse(grepl("_3weeks$", sample_id), "3weeks", "preRT")]
dt297[, case_id := sub("_(preRT|3weeks)$", "", sample_id)]
dt297[, `:=`(Mtx_Balance = Mtx_Epi - Mtx_Mac, mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac, mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker,
             Mtx_Mac_residMac = resid(lm(Mtx_Mac ~ Mac_Marker + CAF_Marker)), mTORMetab_residEpi = resid(lm(mTORC1_MetabCore ~ Epi_Marker + Prolif_Core)))]
fwrite(dt297, file.path(P$res_dir, "03_gse297038_paired_sample_scores.tsv"), sep = "\t")

vars297 <- c(eval_names, "Mtx_Balance", "mTOR_Mtx_Div", "mTOR_MacMarker_Div", "Mtx_Mac_residMac", "mTORMetab_residEpi")
w297 <- dcast(dt297, case_id ~ time, value.var = vars297)
bulk297_tests <- rbindlist(lapply(vars297, function(v) {
  d <- w297[[paste0(v, "_3weeks")]] - w297[[paste0(v, "_preRT")]]; sd24 <- sd(dt297[[v]])
  data.table(module = v, n_pairs = length(d), sample24_sd = sd24,
             mean_delta_score_units = mean(d), mean_delta_in_24sample_SDs = mean(d) / sd24,
             median_delta_score_units = median(d), sd_delta_score_units = sd(d),
             n_pos = sum(d > 0), n_neg = sum(d < 0),
             paired_wilcox_p = wilcox.test(d)$p.value, exact_signflip_p = exact_signflip_p(d))
}))
orig18 <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTORC1_Machinery","Mtx_Strict_Up54","Mtx_Strict_NonISR",
            "Mtx_Strict_ISR14","Mtx_Strict_Down43","Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker",
            "Prolif_Core","Mtx_Balance","mTOR_Mtx_Div","mTOR_MacMarker_Div","Mtx_Mac_residMac","mTORMetab_residEpi")
orig17 <- setdiff(orig18, "mTOR_MacMarker_Div")
bulk297_tests[module %in% orig17, fdr_orig17 := p.adjust(exact_signflip_p, method = "BH")]
bulk297_tests[module %in% orig18, fdr_18vars := p.adjust(exact_signflip_p, method = "BH")]
bulk297_tests[, fdr_all24_evaluated := p.adjust(exact_signflip_p, method = "BH")]
fwrite(bulk297_tests, file.path(P$res_dir, "03_gse297038_paired_tests.tsv"), sep = "\t")

# 6. Longitudinal myeloid comparators + counterfactual variance/leverage matrix
g19 <- readRDS(file.path(P$r1, "immune_ecology/GSE197461_locked_axes_v1/preprocessing/GSE197461_patient_lineage_pseudobulk_singlet_counts.rds"))
m19 <- copy(g19$metadata)[n_cells >= 20]; e19 <- norm_logcpm(g19$counts[, m19$pseudobulk_id, drop = FALSE])
m29d <- copy(g29$metadata)[n_cells >= 20 & timepoint == "pre_RT" & patient_id %in% c("324","325","327","330","332")]
e29d <- norm_logcpm(g29$counts[, m29d$pseudobulk_id, drop = FALSE])
hi <- fread(file.path(P$r1, "immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz"))
mhi <- as.matrix(hi[, -1, with = FALSE]); rownames(mhi) <- hi[[1]]; mhi <- mhi[, grepl("-01$", colnames(mhi)), drop = FALSE]
surv_tcga <- fread(file.path(P$r1, "data/frozen_inputs/tcga_pancancer_survival__survival.tsv"))[`cancer type abbreviation` == "CESC"]
tcga_samps302 <- surv_tcga$sample[surv_tcga$sample %in% colnames(mhi)]
tcga_K_302 <- colMeans(t(scale(t(mhi[intersect(mods$Mac_Marker, rownames(mhi)), , drop = FALSE]))))[tcga_samps302]
cu <- fread(file.path(P$r1, "tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz"))

pats19  <- intersect(m19[lineage == "myeloid"]$patient, m19[lineage == "epithelial"]$patient)
pats29d <- intersect(m29d[broad_lineage == "myeloid"]$patient_id, m29d[broad_lineage == "epithelial_tumor_candidate"]$patient_id)
my19 <- sapply(pats19, function(p) m19[patient == p & lineage == "myeloid"]$pseudobulk_id[1])
ep19 <- sapply(pats19, function(p) m19[patient == p & lineage == "epithelial"]$pseudobulk_id[1])
ca19 <- sapply(pats19, function(p) m19[patient == p & lineage == "CAF"]$pseudobulk_id[1])
my29 <- sapply(pats29d, function(p) m29d[patient_id == p & broad_lineage == "myeloid"]$pseudobulk_id[1])
ep29 <- sapply(pats29d, function(p) m29d[patient_id == p & broad_lineage == "epithelial_tumor_candidate"]$pseudobulk_id[1])
ca29 <- sapply(pats29d, function(p) m29d[patient_id == p & broad_lineage == "CAF_candidate"]$pseudobulk_id[1])

gg <- Reduce(intersect, list(rownames(e19), rownames(e29d), rownames(mhi)))
f_lin <- function(e, my, ep, ca) { x <- e[gg, my]; d <- x - e[gg, ep]; cbind(my = rowMeans(x), dif = rowMeans(d), n = rowSums(d > 0), caf = rowMeans(x - e[gg, ca])) }
s19 <- f_lin(e19, my19, ep19, ca19); s29 <- f_lin(e29d, my29, ep29, ca29); sdx <- apply(mhi[gg, ], 1, sd)
core13_mods <- mods[c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTORC1_Machinery","Mtx_Strict_Up54","Mtx_Strict_NonISR",
                      "Mtx_Strict_ISR14","Mtx_Strict_Down43","Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core")]
pool <- setdiff(gg[which(s19[,"n"]>=7 & s29[,"n"]==5 & s19[,"dif"]>1 & s29[,"dif"]>1 & s19[,"caf"]>0 & s29[,"caf"]>0 & s29[,"my"]>2 & sdx>1e-8)],
                unique(c(unlist(core13_mods), cu$human_symbol)))
stopifnot(length(pool) == 926L)

M <- mods$Mtx_Mac; A <- mods$mTORC1_MetabCore
idx <- c(pool, M)
z_tcga <- t(scale(t(mhi[idx, ])))[, tcga_samps302]
rk <- cor(t(z_tcga), tcga_K_302, method = "spearman")[idx, 1]
ft <- scale(cbind(s19[idx, 1], s29[idx, 1], s19[idx, 2], s29[idx, 2], sdx[idx], rk)); rownames(ft) <- idx
nbr <- lapply(M, function(m) names(sort(rowSums(sweep(ft[pool, ], 2, ft[m, ], "-")^2))))
set.seed(7282)
sets_nn <- replicate(1000, { s <- character(); for (i in sample(seq_along(M))) s <- c(s, sample(head(setdiff(nbr[[i]], s), 20), 1)); s }, simplify = FALSE)
set.seed(20261218)
sets_uni <- replicate(1000, sample(pool, length(M), replace = FALSE), simplify = FALSE)
pair_ov <- function(slist) { inc <- vapply(slist, function(s) pool %in% s, logical(length(pool))); cp <- crossprod(inc); mean(cp[upper.tri(cp)]) }
ov_nn_exact <- pair_ov(sets_nn); ov_uni_exact <- pair_ov(sets_uni)

eval_scrna_sets <- function(slist) {
  calc_one_coh <- function(cnt, meta, pcol, tcol, lcol, scol, ep_nm, my_nm, visits) {
    tx <- meta[, .(id = as.character(get(pcol)), t = match(get(tcol), visits), lin = get(lcol), sid = get(scol))]
    mt <- merge(tx[lin == ep_nm, .(id, t, e = sid)], tx[lin == my_nm, .(id, t, m = sid)], by = c("id", "t"))
    pa <- merge(mt[t == 1, .(id, e0 = e, m0 = m)], mt[t > 1], by = "id")
    em <- norm_logcpm(cnt[, unique(c(mt$e, mt$m)), drop = FALSE])
    dA <- colMeans(em[resolve_module_genes(rownames(em), A), pa$e, drop = FALSE] - em[resolve_module_genes(rownames(em), A), pa$e0, drop = FALSE])
    ym <- em[, pa$m, drop = FALSE] - em[, pa$m0, drop = FALSE]
    dM_mat <- sapply(slist, function(s) colMeans(ym[intersect(s, rownames(ym)), , drop = FALSE]))
    if (!is.matrix(dM_mat)) dM_mat <- matrix(dM_mat, nrow = 1)
    list(dA = dA, dM = dM_mat, dD = sweep(-dM_mat, 1, dA, "+"), id = pa$id, t = pa$t)
  }
  o1 <- calc_one_coh(g29$counts, g29$metadata[n_cells >= 20 & patient_id %in% hold_pats29], "patient_id", "timepoint", "broad_lineage", "pseudobulk_id", "epithelial_tumor_candidate", "myeloid", c("pre_RT","on_RT_1","on_RT_2"))
  o2 <- calc_one_coh(g23$counts, g23$metadata[n_cells >= 20], "patient", "treatment", "lineage", "pseudobulk_id", "epithelial_tumor_candidate", "myeloid_total", c("TN","CCRT"))
  o3 <- calc_one_coh(om_obj$counts, copy(om_obj$metadata)[n_cells >= 20 & !is.na(pair_id)], "pair_id", "stage", "lineage", "sample_id", "Epi", "Myeloid", c("Adv_PreRCT","Adv_PostRCT"))
  list(dD_all = rbind(o1$dD, o2$dD, o3$dD), dM_all = rbind(o1$dM, o2$dM, o3$dM),
       dD_last = rbind(o1$dD[o1$t == 3, , drop = FALSE], o2$dD, o3$dD),
       dM_last = rbind(o1$dM[o1$t == 3, , drop = FALSE], o2$dM, o3$dM))
}
sc_nn <- eval_scrna_sets(sets_nn); sc_uni <- eval_scrna_sets(sets_uni)

z297 <- t(scale(t(e297[, dt297$sample_id])))
z297 <- z297[apply(z297, 1, function(v) all(is.finite(v))), ]
diffs297 <- dt297[, lapply(.SD, function(z) z[time == "3weeks"] - z[time == "preRT"]), by = case_id,
                  .SDcols = c("mTOR_Mtx_Div","mTOR_MacMarker_Div","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
                              "Mtx_Mac","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core","Hypoxia_NoOverlap")]
diffs297[, D_minus_H := mTOR_Mtx_Div - mTOR_MacMarker_Div]
i0_297 <- match(paste0(diffs297$case_id, "_preRT"), dt297$sample_id)
i1_297 <- match(paste0(diffs297$case_id, "_3weeks"), dt297$sample_id)
dM297_nn  <- sapply(sets_nn,  function(s) { v <- colMeans(z297[intersect(s, rownames(z297)), , drop = FALSE]); v[i1_297] - v[i0_297] })
dM297_uni <- sapply(sets_uni, function(s) { v <- colMeans(z297[intersect(s, rownames(z297)), , drop = FALSE]); v[i1_297] - v[i0_297] })
dD297_nn  <- sweep(-dM297_nn, 1, diffs297$mTORC1_MetabCore, "+")
dD297_uni <- sweep(-dM297_uni, 1, diffs297$mTORC1_MetabCore, "+")
diffs297[, `:=`(D_minus_MeanNN1000 = mTOR_Mtx_Div - rowMeans(dD297_nn), D_minus_MeanUnif1000 = mTOR_Mtx_Div - rowMeans(dD297_uni))]
fwrite(diffs297, file.path(P$res_dir, "03_gse297038_individual_pair_deltas.tsv"), sep = "\t")

chg_eqs <- list(
  "Delta_Mtx_Mac ~ 1 + Delta_Mac_Marker" = Mtx_Mac ~ Mac_Marker,
  "Delta_Mtx_Mac ~ 1 + Delta_Mac_Marker + Delta_CAF_Marker" = Mtx_Mac ~ Mac_Marker + CAF_Marker,
  "Delta_mTORC1_MetabCore ~ 1 + Delta_Epi_Marker" = mTORC1_MetabCore ~ Epi_Marker,
  "Delta_mTORC1_MetabCore ~ 1 + Delta_Epi_Marker + Delta_Prolif_Core" = mTORC1_MetabCore ~ Epi_Marker + Prolif_Core,
  "Delta_mTOR_Mtx_Div ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker" = mTOR_Mtx_Div ~ Mac_Marker + Epi_Marker,
  "Delta_mTOR_Mtx_Div ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker + Delta_Prolif_Core + Delta_CAF_Marker" = mTOR_Mtx_Div ~ Mac_Marker + Epi_Marker + Prolif_Core + CAF_Marker,
  "Delta_mTOR_MacMarker_Div ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker" = mTOR_MacMarker_Div ~ Mac_Marker + Epi_Marker,
  "Delta_mTORC1_MetabCore ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker" = mTORC1_MetabCore ~ Mac_Marker + Epi_Marker,
  "Delta_Mtx_Mac ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker" = Mtx_Mac ~ Mac_Marker + Epi_Marker,
  "Delta_D_minus_H ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker" = D_minus_H ~ Mac_Marker + Epi_Marker,
  "Delta_D_minus_MeanNN1000 ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker" = D_minus_MeanNN1000 ~ Mac_Marker + Epi_Marker,
  "Delta_D_minus_MeanUnif1000 ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker" = D_minus_MeanUnif1000 ~ Mac_Marker + Epi_Marker,
  "Delta_mTOR_Mtx_Div ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker + Delta_Prolif_Core" = mTOR_Mtx_Div ~ Mac_Marker + Epi_Marker + Prolif_Core,
  "Delta_mTOR_Mtx_Div ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker + Delta_CAF_Marker" = mTOR_Mtx_Div ~ Mac_Marker + Epi_Marker + CAF_Marker
)
chg_dt <- rbindlist(lapply(names(chg_eqs), function(nm) {
  f <- lm(chg_eqs[[nm]], data = diffs297); X <- model.matrix(f); Binv <- solve(crossprod(X)); h <- hatvalues(f)
  hc3_v <- Binv %*% crossprod(X * as.numeric(residuals(f) / (1 - h))) %*% Binv; hc3_se <- sqrt(hc3_v[1, 1])
  df_r <- df.residual(f); t_crit <- qt(0.975, df = df_r); hc3_p <- 2 * pt(-abs(coef(f)[1] / hc3_se), df = df_r)
  loo <- sapply(seq_len(nrow(diffs297)), function(i) summary(lm(chg_eqs[[nm]], data = diffs297[-i]))$coefficients[1, c(1, 4)])
  ci <- confint(f)[1, ]; y_var <- all.vars(chg_eqs[[nm]])[1]
  data.table(model_formula = nm, n_pairs = nrow(diffs297), residual_df = df_r, max_hat_leverage = max(h),
             zero_prolif_extrapolation = grepl("Prolif_Core", nm),
             unadjusted_mean_delta = mean(diffs297[[y_var]]), unadjusted_exact_signflip_p = exact_signflip_p(diffs297[[y_var]]),
             intercept_estimate = coef(f)[1], ols_se = coef(summary(f))[1, 2], ols_ci_low = ci[1], ols_ci_high = ci[2],
             ols_p_twosided = coef(summary(f))[1, 4], hc3_se = hc3_se,
             hc3_ci_low = coef(f)[1] - t_crit * hc3_se, hc3_ci_high = coef(f)[1] + t_crit * hc3_se, hc3_t_p_twosided = hc3_p,
             loo_intercept_min = min(loo[1, ]), loo_intercept_max = max(loo[1, ]), loo_ols_p_min = min(loo[2, ]), loo_ols_p_max = max(loo[2, ]))
}))
chg_dt[1:6, q_BH_primary6 := p.adjust(ols_p_twosided, method = "BH")]
fwrite(chg_dt, file.path(P$res_dir, "03_gse297038_change_score_regressions.tsv"), sep = "\t")

# Full variance-covariance, omit-max-hat (fixed SD24 & rescaled SD22), & 46-gene complete-set audit
X_ke <- cbind(1, diffs297$Mac_Marker, diffs297$Epi_Marker)
XtX_inv <- solve(crossprod(X_ke)); h_ke <- rowSums((X_ke %*% XtX_inv) * X_ke)
maxh_i <- which.max(h_ke)
w_base <- (XtX_inv[1, ] %*% t(X_ke))[1, ]
w_hc3_int <- w_base / (1 - h_ke)
w_nomax <- w_hc3_int; w_nomax[maxh_i] <- w_base[maxh_i]
loo_i <- setdiff(seq_len(nrow(X_ke)), maxh_i)
X_loo <- X_ke[loo_i, , drop = FALSE]; B_loo_inv <- solve(crossprod(X_loo))
w_hc3_loo <- (B_loo_inv[1, ] %*% t(X_loo))[1, ] / (1 - rowSums((X_loo %*% B_loo_inv) * X_loo))
eA_ke <- residuals(lm(mTORC1_MetabCore ~ Mac_Marker + Epi_Marker, data = diffs297))
s2_eA <- sum(eA_ke^2) / 9

# Rescaled SD22 matrix after omitting max-h pair BEFORE gene-wise z-scoring
sids_keep22 <- dt297[case_id != diffs297$case_id[maxh_i]]$sample_id
z297_22 <- t(scale(t(e297[, sids_keep22])))
z297_22 <- z297_22[apply(z297_22, 1, function(v) all(is.finite(v))), ]
cid_keep11 <- diffs297$case_id[loo_i]
i0_22 <- match(paste0(cid_keep11, "_preRT"), colnames(z297_22))
i1_22 <- match(paste0(cid_keep11, "_3weeks"), colnames(z297_22))
dA22 <- colMeans(z297_22[resolve_module_genes(rownames(z297_22), mods$mTORC1_MetabCore), i1_22, drop=FALSE]) -
        colMeans(z297_22[resolve_module_genes(rownames(z297_22), mods$mTORC1_MetabCore), i0_22, drop=FALSE])
dK22 <- colMeans(z297_22[resolve_module_genes(rownames(z297_22), mods$Mac_Marker), i1_22, drop=FALSE]) -
        colMeans(z297_22[resolve_module_genes(rownames(z297_22), mods$Mac_Marker), i0_22, drop=FALSE])
dE22 <- colMeans(z297_22[resolve_module_genes(rownames(z297_22), mods$Epi_Marker), i1_22, drop=FALSE]) -
        colMeans(z297_22[resolve_module_genes(rownames(z297_22), mods$Epi_Marker), i0_22, drop=FALSE])
X_22 <- cbind(1, dK22, dE22); B22_inv <- solve(crossprod(X_22))
h22 <- rowSums((X_22 %*% B22_inv) * X_22)
w_hc3_22 <- (B22_inv[1, ] %*% t(X_22))[1, ] / (1 - h22)
calc_sd22_p <- function(sets_list) {
  dM22 <- sapply(sets_list, function(s) {
    gs <- intersect(s, rownames(z297_22))
    v <- colMeans(z297_22[gs, , drop=FALSE]); v[i1_22] - v[i0_22]
  })
  dD22 <- sweep(-dM22, 1, dA22, "+")
  B <- B22_inv %*% crossprod(X_22, dD22); E <- dD22 - X_22 %*% B
  s2 <- colSums(E^2) / 8; ols_se <- sqrt(s2 * B22_inv[1, 1]); hc3_se <- sqrt(colSums((E * w_hc3_22)^2))
  list(ols_p = 2 * pt(-abs(B[1, ] / ols_se), 8), hc3_p = 2 * pt(-abs(B[1, ] / hc3_se), 8))
}
sd22_nn  <- calc_sd22_p(sets_nn)
sd22_uni <- calc_sd22_p(sets_uni)
complete46_nn  <- sapply(sets_nn,  function(s) length(intersect(s, rownames(z297))) == 46L)
complete46_uni <- sapply(sets_uni, function(s) length(intersect(s, rownames(z297))) == 46L)

ols_hc3_batch <- function(Y) {
  B <- XtX_inv %*% crossprod(X_ke, Y); E <- Y - X_ke %*% B; s2 <- colSums(E^2) / 9
  ols_se <- sqrt(s2 * XtX_inv[1, 1]); hc3_se <- sqrt(colSums((E * w_hc3_int)^2))
  hc0_se <- sqrt(colSums((E * w_base)^2)); nomax_se <- sqrt(colSums((E * w_nomax)^2))
  B_loo <- B_loo_inv %*% crossprod(X_loo, Y[loo_i, , drop = FALSE])
  E_loo <- Y[loo_i, , drop = FALSE] - X_loo %*% B_loo
  s2_loo <- colSums(E_loo^2) / 8
  loo_ols_se <- sqrt(s2_loo * B_loo_inv[1, 1])
  loo_se <- sqrt(colSums((E_loo * w_hc3_loo)^2))
  list(int = B[1, ], s2 = s2, ols_p = 2 * pt(-abs(B[1, ] / ols_se), 9), hc0_p = 2 * pt(-abs(B[1, ] / hc0_se), 9),
       hc3_p = 2 * pt(-abs(B[1, ] / hc3_se), 9), nomax_p = 2 * pt(-abs(B[1, ] / nomax_se), 9),
       loo_ols_p = 2 * pt(-abs(B_loo[1, ] / loo_ols_se), 8),
       loo_hc3_p = 2 * pt(-abs(B_loo[1, ] / loo_se), 8),
       cor_eA = as.numeric(cor(eA_ke, E)),
       cov_df9_eA = as.numeric(drop(crossprod(eA_ke, E)) / 9),
       maxh_share = ((E[maxh_i, ] * w_hc3_int[maxh_i])^2) / (hc3_se^2))
}
int_D_nn  <- ols_hc3_batch(dD297_nn);  int_M_nn  <- ols_hc3_batch(dM297_nn)
int_D_uni <- ols_hc3_batch(dD297_uni); int_M_uni <- ols_hc3_batch(dM297_uni)
p_cov0_nn  <- 2 * pt(-abs(int_D_nn$int / sqrt((s2_eA + int_M_nn$s2) * XtX_inv[1, 1])), 9)
p_cov0_uni <- 2 * pt(-abs(int_D_uni$int / sqrt((s2_eA + int_M_uni$s2) * XtX_inv[1, 1])), 9)

cmp_dist_dt <- rbindlist(list(
  data.table(scheme = "6D-NN20 Fixed-A (D*)", set_id = 1:1000, intercept = int_D_nn$int, ols_p = int_D_nn$ols_p, hc3_p = int_D_nn$hc3_p),
  data.table(scheme = "6D-NN20 A-Free (M*)",  set_id = 1:1000, intercept = int_M_nn$int, ols_p = int_M_nn$ols_p, hc3_p = int_M_nn$hc3_p),
  data.table(scheme = "Uniform Fixed-A (D*)", set_id = 1:1000, intercept = int_D_uni$int, ols_p = int_D_uni$ols_p, hc3_p = int_D_uni$hc3_p),
  data.table(scheme = "Uniform A-Free (M*)",  set_id = 1:1000, intercept = int_M_uni$int, ols_p = int_M_uni$ols_p, hc3_p = int_M_uni$hc3_p)
))
fwrite(cmp_dist_dt, file.path(P$res_dir, "03_gse297038_comparator_intercept_distributions.tsv"), sep = "\t")

long_cmp_audit <- data.table(
  comparator_design = c(
    sprintf("6D_NN20_Matched_FixedA_Dstar (1,000 sets; %d/926 unique pool genes; exact %.2f shared/pair)", length(unique(unlist(sets_nn))), ov_nn_exact),
    "6D_NN20_Matched_AFree_Mstar (1,000 sets)",
    sprintf("Uniform_926Pool_FixedA_Dstar (1,000 sets; %d/926 unique pool genes; exact %.2f shared/pair)", length(unique(unlist(sets_uni))), ov_uni_exact),
    "Uniform_926Pool_AFree_Mstar (1,000 sets)"
  ),
  n_comparator_sets = c(1000L, 1000L, 1000L, 1000L),
  n_complete_46gene_sets = c(sum(complete46_nn), sum(complete46_nn), sum(complete46_uni), sum(complete46_uni)),
  scRNA_10contrasts_all_same_dir_frac = c(mean(colSums(sc_nn$dD_all < 0) == 10), mean(colSums(sc_nn$dM_all > 0) == 10),
                                          mean(colSums(sc_uni$dD_all < 0) == 10), mean(colSums(sc_uni$dM_all > 0) == 10)),
  scRNA_7donors_latest_all_same_dir_frac = c(mean(colSums(sc_nn$dD_last < 0) == 7), mean(colSums(sc_nn$dM_last > 0) == 7),
                                             mean(colSums(sc_uni$dD_last < 0) == 7), mean(colSums(sc_uni$dM_last > 0) == 7)),
  bulk_GSE297038_12pairs_all_same_dir_frac = c(mean(colSums(dD297_nn < 0) == 12), mean(colSums(dM297_nn > 0) == 12),
                                               mean(colSums(dD297_uni < 0) == 12), mean(colSums(dM297_uni > 0) == 12)),
  bulk_adj_KE_median_intercept = c(median(int_D_nn$int), median(int_M_nn$int), median(int_D_uni$int), median(int_M_uni$int)),
  median_resid_cor_eA_eMstar = c(median(int_M_nn$cor_eA), median(int_M_nn$cor_eA), median(int_M_uni$cor_eA), median(int_M_uni$cor_eA)),
  median_resid_cov_df9_eA_eMstar = c(median(int_M_nn$cov_df9_eA), median(int_M_nn$cov_df9_eA), median(int_M_uni$cov_df9_eA), median(int_M_uni$cov_df9_eA)),
  bulk_adj_KE_median_resid_cor_with_eA = c(median(int_D_nn$cor_eA), median(int_M_nn$cor_eA), median(int_D_uni$cor_eA), median(int_M_uni$cor_eA)),
  bulk_adj_KE_median_resid_var = c(median(int_D_nn$s2), median(int_M_nn$s2), median(int_D_uni$s2), median(int_M_uni$s2)),
  n_ols_p_lt_05 = c(sum(int_D_nn$ols_p < 0.05), sum(int_M_nn$ols_p < 0.05), sum(int_D_uni$ols_p < 0.05), sum(int_M_uni$ols_p < 0.05)),
  frac_ols_p_lt_05 = c(mean(int_D_nn$ols_p < 0.05), mean(int_M_nn$ols_p < 0.05), mean(int_D_uni$ols_p < 0.05), mean(int_M_uni$ols_p < 0.05)),
  bulk_adj_KE_frac_zeroCov_ols_p_lt_05 = c(mean(p_cov0_nn < 0.05), NA_real_, mean(p_cov0_uni < 0.05), NA_real_),
  bulk_adj_KE_frac_hc0_p_lt_05 = c(mean(int_D_nn$hc0_p < 0.05), mean(int_M_nn$hc0_p < 0.05), mean(int_D_uni$hc0_p < 0.05), mean(int_M_uni$hc0_p < 0.05)),
  n_hc3_p_lt_05 = c(sum(int_D_nn$hc3_p < 0.05), sum(int_M_nn$hc3_p < 0.05), sum(int_D_uni$hc3_p < 0.05), sum(int_M_uni$hc3_p < 0.05)),
  frac_hc3_p_lt_05 = c(mean(int_D_nn$hc3_p < 0.05), mean(int_M_nn$hc3_p < 0.05), mean(int_D_uni$hc3_p < 0.05), mean(int_M_uni$hc3_p < 0.05)),
  bulk_adj_KE_frac_hc3_noInflateMaxH_p_lt_05 = c(mean(int_D_nn$nomax_p < 0.05), NA_real_, mean(int_D_uni$nomax_p < 0.05), NA_real_),
  n_omit_maxh_sd24_ols_p_lt_05 = c(sum(int_D_nn$loo_ols_p < 0.05), NA_integer_, sum(int_D_uni$loo_ols_p < 0.05), NA_integer_),
  frac_omit_maxh_sd24_ols_p_lt_05 = c(mean(int_D_nn$loo_ols_p < 0.05), NA_real_, mean(int_D_uni$loo_ols_p < 0.05), NA_real_),
  n_omit_maxh_sd24_hc3_p_lt_05 = c(sum(int_D_nn$loo_hc3_p < 0.05), NA_integer_, sum(int_D_uni$loo_hc3_p < 0.05), NA_integer_),
  frac_omit_maxh_sd24_hc3_p_lt_05 = c(mean(int_D_nn$loo_hc3_p < 0.05), NA_real_, mean(int_D_uni$loo_hc3_p < 0.05), NA_real_),
  n_omit_maxh_rescaleSD22_ols_p_lt_05 = c(sum(sd22_nn$ols_p < 0.05), NA_integer_, sum(sd22_uni$ols_p < 0.05), NA_integer_),
  n_omit_maxh_rescaleSD22_hc3_p_lt_05 = c(sum(sd22_nn$hc3_p < 0.05), NA_integer_, sum(sd22_uni$hc3_p < 0.05), NA_integer_),
  n_complete46_ols_full_p_lt_05 = c(sum(int_D_nn$ols_p[complete46_nn] < 0.05), NA_integer_, sum(int_D_uni$ols_p[complete46_uni] < 0.05), NA_integer_),
  n_complete46_omit_maxh_sd24_ols_p_lt_05 = c(sum(int_D_nn$loo_ols_p[complete46_nn] < 0.05), NA_integer_, sum(int_D_uni$loo_ols_p[complete46_uni] < 0.05), NA_integer_),
  median_hc3_var_share_at_maxH = c(median(int_D_nn$maxh_share), median(int_M_nn$maxh_share), median(int_D_uni$maxh_share), median(int_M_uni$maxh_share))
)
fwrite(long_cmp_audit, file.path(P$res_dir, "03_longitudinal_myeloid_comparators_audit.tsv"), sep = "\t")

# 32 Batch-1 Chronological Assignments Bounds (separate D and H)
mat34 <- as.matrix(c297[, lapply(.SD, sum), by = gene_name, .SDcols = make.unique(hdr297)], rownames = "gene_name")
sc34  <- score_z(norm_logcpm(mat34), mods[c("mTORC1_MetabCore", "Mtx_Mac", "Mac_Marker")])
sc34[, id := sub("_(3weeks|preRT).*", "", sample_id)]
sc34[, `:=`(D = mTORC1_MetabCore - Mtx_Mac, H = mTORC1_MetabCore - Mac_Marker)]
d_b1 <- sc34[1:10, .(chgD = diff(D), chgH = diff(H)), by = id]
d_b2 <- sc34[11:34, .(chgD = D[grepl("3weeks", sample_id)] - D[grepl("preRT", sample_id)],
                      chgH = H[grepl("3weeks", sample_id)] - H[grepl("preRT", sample_id)]), by = id]
opts32 <- as.matrix(expand.grid(rep(list(c(-1, 1)), 5)))
res32_D <- t(apply(opts32, 1, function(sg) { v <- c(d_b2$chgD, sg * d_b1$chgD); c(mean_delta = mean(v), median_delta = median(v), n_neg = sum(v < 0), exact_p = exact_signflip_p(v)) }))
res32_H <- t(apply(opts32, 1, function(sg) { v <- c(d_b2$chgH, sg * d_b1$chgH); c(mean_delta = mean(v), median_delta = median(v), n_neg = sum(v < 0), exact_p = exact_signflip_p(v)) }))
ibD <- which.min(res32_D[, "mean_delta"]); iwD <- which.max(res32_D[, "mean_delta"])
ibH <- which.min(res32_H[, "mean_delta"]); iwH <- which.max(res32_H[, "mean_delta"])

b32_dt <- data.table(
  scenario = rep(c("Clean12_Batch2_ScaledOn24", "Clean12_Batch2_ScaledOn34", "All17_32Orderings_MostNegativeScenario", "All17_32Orderings_LeastNegativeScenario"), 2),
  index = rep(c("mTOR_Mtx_Div (D)", "mTOR_MacMarker_Div (H)"), each = 4),
  n_pairs = c(12L, 12L, 17L, 17L, 12L, 12L, 17L, 17L),
  mean_delta = c(bulk297_tests[module == "mTOR_Mtx_Div", mean_delta_score_units], mean(d_b2$chgD), res32_D[ibD, "mean_delta"], res32_D[iwD, "mean_delta"],
                 bulk297_tests[module == "mTOR_MacMarker_Div", mean_delta_score_units], mean(d_b2$chgH), res32_H[ibH, "mean_delta"], res32_H[iwH, "mean_delta"]),
  median_delta = c(bulk297_tests[module == "mTOR_Mtx_Div", median_delta_score_units], median(d_b2$chgD), res32_D[ibD, "median_delta"], res32_D[iwD, "median_delta"],
                   bulk297_tests[module == "mTOR_MacMarker_Div", median_delta_score_units], median(d_b2$chgH), res32_H[ibH, "median_delta"], res32_H[iwH, "median_delta"]),
  n_decreases = as.integer(c(12, sum(d_b2$chgD < 0), res32_D[ibD, "n_neg"], res32_D[iwD, "n_neg"],
                             12, sum(d_b2$chgH < 0), res32_H[ibH, "n_neg"], res32_H[iwH, "n_neg"])),
  exact_signflip_p = c(bulk297_tests[module == "mTOR_Mtx_Div", exact_signflip_p], exact_signflip_p(d_b2$chgD), res32_D[ibD, "exact_p"], res32_D[iwD, "exact_p"],
                       bulk297_tests[module == "mTOR_MacMarker_Div", exact_signflip_p], exact_signflip_p(d_b2$chgH), res32_H[ibH, "exact_p"], res32_H[iwH, "exact_p"])
)
fwrite(b32_dt, file.path(P$res_dir, "03_gse297038_batch1_32orderings_bounds.tsv"), sep = "\t")

# ==========================================================
# 6. Sensitivity analyses:
#    (a) 150-Cell Visit Composition Sensitivity, 7/12 Latest-Visit Donor Breakdown,
#        5 Excluded Low-Epithelial Donors Audit, & Cell-Threshold Sensitivity (5..100)
#    (b) Same Myeloid Subtype Longitudinal Comparison (GSE236738 & GSE297041)
#    (c) Symmetric Shapley / Midpoint 2-Term Synthetic Bulk Allocation
#    (d) Complete All-12 Single-Pair GSE297038 Deletions & 2D (dK, dE) Convex-Hull Audit
# ==========================================================
# (a) 150-cell visit composition sensitivity
comp12_wide <- dcast(h_comp_padded[broad_lineage %in% c("epithelial_tumor_candidate", "myeloid", "neutrophil")],
                     patient_id + timepoint + sample_total_cells ~ broad_lineage, value.var = c("n_cells", "cell_fraction"))
comp12_wide[, dual_ge20 := (n_cells_epithelial_tumor_candidate >= 20L) & (n_cells_myeloid >= 20L)]
comp_sens_r8 <- rbindlist(lapply(c("All_4_Donors_ZeroPadded", "Omit_150Cell_Visit_322_onRT1", "Fixed_3_Donors_Exclude_322"), function(rl) {
  sub_w <- switch(rl, All_4_Donors_ZeroPadded = comp12_wide,
                  Omit_150Cell_Visit_322_onRT1 = comp12_wide[dual_ge20 == TRUE],
                  Fixed_3_Donors_Exclude_322 = comp12_wide[patient_id != "322"])
  sub_w[, .(scheme = rl, n_visits = .N,
            mean_pct_epi  = 100 * mean(cell_fraction_epithelial_tumor_candidate),
            mean_pct_mye  = 100 * mean(cell_fraction_myeloid),
            mean_pct_neut = 100 * mean(cell_fraction_neutrophil)), by = timepoint]
}))
fwrite(comp_sens_r8, file.path(P$res_dir, "03_gse297041_composition_sensitivity_r8.tsv"), sep = "\t", na = "NA")

# Re-evaluate all 12 longitudinal donors without >=20 pre-filter to audit 7 eligible vs 5 excluded & cell cutoffs 5..100
sc29_unfilt <- merge(copy(g29$metadata)[patient_id %in% hold_pats29],
                     score_raw(norm_logcpm(g29$counts[, g29$metadata[patient_id %in% hold_pats29, pseudobulk_id], drop = FALSE]),
                               mods[c("mTORC1_MetabCore", "Mtx_Mac", "Mac_Marker")]),
                     by.x = "pseudobulk_id", by.y = "sample_id")
sc23_unfilt <- merge(copy(g23$metadata),
                     score_raw(norm_logcpm(g23$counts), mods[c("mTORC1_MetabCore", "Mtx_Mac", "Mac_Marker")]),
                     by.x = "pseudobulk_id", by.y = "sample_id")
# OMIX raw counts for all 5 longitudinal pairs (including low-epithelial post-RCT visits <20 cells!)
om1_dir_r8 <- file.path(P$r1, "progression_ecology/raw/OMIX001005/extracted")
om2_dir_r8 <- file.path(P$r1, "progression_ecology/raw/OMIX002494/extracted")
mk_sets_r8 <- list(Epi = c("EPCAM","KRT5","KRT8","KRT18","KRT19","CDH1"),
                   Myeloid = c("CD68","CD14","CSF1R","FCER1G","TYROBP","C1QA","C1QB","LYZ"),
                   T_NK = c("CD3D","CD3E","CD2","TRAC","NKG7","GNLY"),
                   Fibro = c("COL1A1","COL1A2","DCN","LUM","FN1"),
                   Endo = c("PECAM1","VWF","CDH5","CLDN5"))
score_om_raw <- function(fp, is_post) {
  if (!is_post) {
    h1 <- strsplit(readLines(fp, n = 1L), "\t", fixed = TRUE)[[1]]
    dt <- fread(fp, skip = 1L, header = FALSE, sep = "\t", showProgress = FALSE)
    m <- t(as.matrix(dt[, -1, with = FALSE])); rownames(m) <- h1
  } else {
    dt <- fread(fp, skip = 1L, header = FALSE, sep = "\t", showProgress = FALSE)
    g <- make.unique(as.character(dt[[1]])); m <- as.matrix(dt[, -1, with = FALSE]); rownames(m) <- g
  }
  lib <- colSums(m); nf <- colSums(m > 0)
  mt <- 100 * colSums(m[grepl("^MT-", rownames(m)), , drop = FALSE]) / pmax(lib, 1)
  qc <- (lib >= 500) & (nf >= 200) & (nf <= 6500) & (mt <= 25)
  sc <- vapply(mk_sets_r8, function(gs) colMeans(log2(1 + sweep(m[intersect(gs, rownames(m)), , drop = FALSE], 2, pmax(lib, 1), "/") * 1e4)), numeric(length(lib)))
  win <- max.col(sc, ties.method = "first"); topv <- sc[cbind(seq_along(win), win)]
  sc[cbind(seq_along(win), win)] <- -Inf; secv <- apply(sc, 1, max)
  gd <- qc & (topv >= 0.8) & ((topv - secv) >= 0.3)
  ie <- gd & (win == 1L); im <- gd & (win == 2L)
  cnt <- cbind(as.numeric(m %*% (ie * 1.0)), as.numeric(m %*% (im * 1.0)))
  rownames(cnt) <- rownames(m); colnames(cnt) <- c("Epi", "Myeloid")
  cnt <- cnt[intersect(rownames(cnt), rownames(om_obj$counts)), , drop = FALSE]
  sr <- score_raw(norm_logcpm(cnt), mods[c("mTORC1_MetabCore", "Mtx_Mac", "Mac_Marker")])
  rm(dt, m); gc(FALSE)
  list(nE = sum(ie), nM = sum(im), A = sr[sample_id == "Epi", mTORC1_MetabCore],
       M = sr[sample_id == "Myeloid", Mtx_Mac], K = sr[sample_id == "Myeloid", Mac_Marker])
}
om5_lat <- rbindlist(lapply(1:5, function(k) {
  p0 <- score_om_raw(file.path(om1_dir_r8, sprintf("CESC-Adv%d.count.txt", k)), FALSE)
  p1 <- score_om_raw(file.path(om2_dir_r8, sprintf("CC%d.1.txt", k + 3L)), TRUE)
  data.table(cohort = "OMIX", donor_code = sprintf("O%02d", k), donor_id = sprintf("P%d", k + 3L),
             timepoint = "week3_postRCT", nE0 = p0$nE, nM0 = p0$nM, nE1 = p1$nE, nM1 = p1$nM,
             dA = p1$A - p0$A, dM = p1$M - p0$M, dK = p1$K - p0$K)
}))
g29_lat <- rbindlist(lapply(seq_along(hold_pats29), function(k) {
  pt <- hold_pats29[k]; sub <- sc29_unfilt[patient_id == pt]
  e0 <- sub[timepoint == "pre_RT" & broad_lineage == "epithelial_tumor_candidate"]
  m0 <- sub[timepoint == "pre_RT" & broad_lineage == "myeloid"]
  e1 <- sub[timepoint == "on_RT_2" & broad_lineage == "epithelial_tumor_candidate"]
  m1 <- sub[timepoint == "on_RT_2" & broad_lineage == "myeloid"]
  data.table(cohort = "GSE297041", donor_code = sprintf("L%02d", k), donor_id = pt,
             timepoint = "on_RT_2", nE0 = e0$n_cells, nM0 = m0$n_cells, nE1 = e1$n_cells, nM1 = m1$n_cells,
             dA = e1$mTORC1_MetabCore - e0$mTORC1_MetabCore, dM = m1$Mtx_Mac - m0$Mtx_Mac, dK = m1$Mac_Marker - m0$Mac_Marker)
}))
p23_ord <- sort(unique(sc23_unfilt$patient))
g23_lat <- rbindlist(lapply(seq_along(p23_ord), function(k) {
  pt <- p23_ord[k]; sub <- sc23_unfilt[patient == pt]
  e0 <- sub[treatment == "TN" & lineage == "epithelial_tumor_candidate"]
  m0 <- sub[treatment == "TN" & lineage == "myeloid_total"]
  e1 <- sub[treatment == "CCRT" & lineage == "epithelial_tumor_candidate"]
  m1 <- sub[treatment == "CCRT" & lineage == "myeloid_total"]
  data.table(cohort = "GSE236738", donor_code = sprintf("C%02d", k), donor_id = pt,
             timepoint = "CCRT", nE0 = e0$n_cells, nM0 = m0$n_cells, nE1 = e1$n_cells, nM1 = m1$n_cells,
             dA = e1$mTORC1_MetabCore - e0$mTORC1_MetabCore, dM = m1$Mtx_Mac - m0$Mtx_Mac, dK = m1$Mac_Marker - m0$Mac_Marker)
}))
lat12_all <- rbindlist(list(g29_lat, g23_lat, om5_lat))
lat12_all[, `:=`(dD = dA - dM, dH = dA - dK, dD_minus_dH = (dA - dM) - (dA - dK),
                 min_cells = pmin(nE0, nM0, nE1, nM1), eligible_ge20 = pmin(nE0, nM0, nE1, nM1) >= 20L)]
fwrite(lat12_all, file.path(P$res_dir, "03_latest12_all_donors_evaluability.tsv"), sep = "\t", na = "NA")

lat7_only <- lat12_all[eligible_ge20 == TRUE]
stopifnot(nrow(lat7_only) == 7L)
lat7_comp_sum <- rbindlist(lapply(c("dA", "dM", "dK", "dD", "dH", "dD_minus_dH"), function(mc) {
  v <- lat7_only[[mc]]; tt <- t.test(v)
  data.table(metric = mc, n_donors = nrow(lat7_only), mean_delta = mean(v), sd_delta = sd(v),
             t_ci_low = tt$conf.int[1], t_ci_high = tt$conf.int[2],
             n_pos = sum(v > 0), n_neg = sum(v < 0), exact_signflip_p = exact_signflip_p(v))
}))
lat7_comp_sum[, fdr_q6_BH := p.adjust(exact_signflip_p, "BH")]
fwrite(lat7_comp_sum, file.path(P$res_dir, "03_latest7_donor_component_summary.tsv"), sep = "\t", na = "NA")

cutoff_sens_dt <- rbindlist(lapply(c(5L, 10L, 20L, 50L, 100L), function(ct) {
  sub_t <- lat12_all[min_cells >= ct]
  data.table(min_cells_per_compartment = ct, n_eligible_donors = nrow(sub_t),
             n_D_decreases = sum(sub_t$dD < 0), min_abs_dD = min(abs(sub_t$dD)),
             mean_dD = mean(sub_t$dD), mean_dA = mean(sub_t$dA), mean_dM = mean(sub_t$dM),
             exact_signflip_p_D = exact_signflip_p(sub_t$dD))
}))
fwrite(cutoff_sens_dt, file.path(P$res_dir, "03_longitudinal_cell_cutoff_sensitivity.tsv"), sep = "\t", na = "NA")

# (b) Same myeloid subtype longitudinal comparison (pre vs on-treatment >=20 cells)
same_sub_rows <- list()
for (lin_s in c("macrophage", "monocyte", "dendritic", "neutrophil")) {
  s0 <- dt23[treatment == "TN" & lineage == lin_s]; s1 <- dt23[treatment == "CCRT" & lineage == lin_s]
  mm <- merge(s0, s1, by = "patient", suffixes = c("_0", "_1"))
  if (nrow(mm) > 0) {
    same_sub_rows[[length(same_sub_rows) + 1L]] <- data.table(
      cohort = "GSE236738", subtype = lin_s, n_paired_donors = nrow(mm),
      mean_dM = mean(mm$Mtx_Mac_1 - mm$Mtx_Mac_0), n_M_up = sum(mm$Mtx_Mac_1 > mm$Mtx_Mac_0),
      mean_dK = mean(mm$Mac_Marker_1 - mm$Mac_Marker_0), n_K_up = sum(mm$Mac_Marker_1 > mm$Mac_Marker_0)
    )
  }
}
for (cl_s in sort(unique(dt29c[grepl("Mac|Mono|Neut|DC|myeloid|MRC1|FCN1|CCL3", fine_annotation, ignore.case = TRUE), cluster]))) {
  s0 <- dt29c[timepoint == "pre_RT" & cluster == cl_s]; s1 <- dt29c[timepoint == "on_RT_2" & cluster == cl_s]
  mm <- merge(s0, s1, by = "patient_id", suffixes = c("_0", "_1"))
  if (nrow(mm) >= 2L) {
    same_sub_rows[[length(same_sub_rows) + 1L]] <- data.table(
      cohort = "GSE297041_onRT2_vs_preRT", subtype = sprintf("Cluster%d_%s", cl_s, mm$fine_annotation_0[1]),
      n_paired_donors = nrow(mm),
      mean_dM = mean(mm$Mtx_Mac_1 - mm$Mtx_Mac_0), n_M_up = sum(mm$Mtx_Mac_1 > mm$Mtx_Mac_0),
      mean_dK = mean(mm$Mac_Marker_1 - mm$Mac_Marker_0), n_K_up = sum(mm$Mac_Marker_1 > mm$Mac_Marker_0)
    )
  }
}
fwrite(rbindlist(same_sub_rows), file.path(P$res_dir, "03_same_myeloid_subtype_longitudinal.tsv"), sep = "\t", na = "NA")

# (c) Add symmetric Shapley / midpoint 2-term allocation to syn_sum
syn_sum[, `:=`(
  mean_Shapley_Intrinsic   = mean_FixedBaselineWeights  + 0.5 * mean_Interaction,
  mean_Shapley_Composition = mean_FixedBaselineProfiles + 0.5 * mean_Interaction
)]
fwrite(syn_sum, file.path(P$res_dir, "03_synthetic_bulk_decomposition.tsv"), sep = "\t", na = "NA")

# (d) Complete All-12 Single-Pair GSE297038 Leave-One-Out Deletions & 2D (dK, dE) Convex Hull Audit
origin_in_hull2d <- function(xv, yv) {
  pts <- cbind(xv, yv); ch <- chull(pts); poly <- pts[c(ch, ch[1]), , drop = FALSE]
  cp <- sapply(seq_along(ch), function(i) (poly[i+1,1] - poly[i,1]) * (-poly[i,2]) - (poly[i+1,2] - poly[i,2]) * (-poly[i,1]))
  all(cp >= -1e-12) || all(cp <= 1e-12)
}
fast_int_ols_hc3 <- function(Xmat, Ymat) {
  df_r <- nrow(Xmat) - ncol(Xmat); Xi <- solve(crossprod(Xmat))
  B <- Xi %*% crossprod(Xmat, Ymat); E <- Ymat - Xmat %*% B
  hv <- rowSums((Xmat %*% Xi) * Xmat)
  se_o <- sqrt(Xi[1, 1] * (colSums(E^2) / df_r))
  po   <- 2 * pt(-abs(B[1, ] / se_o), df_r)
  v1   <- as.numeric((Xi %*% t(Xmat))[1, ])
  se_h <- sqrt(as.numeric(crossprod((v1 / (1 - hv))^2, E^2)))
  names(se_h) <- colnames(Ymat)
  ph   <- 2 * pt(-abs(B[1, ] / se_h), df_r)
  list(alpha = B[1, ], se_hc3 = se_h, p_ols = po, p_hc3 = ph, h = hv)
}

clean12_ids <- sort(unique(sub("_(preRT|3weeks)$", "", keep_cols)))
L24_raw <- t(e297[, c(paste0(clean12_ids, "_preRT"), paste0(clean12_ids, "_3weeks"))])
sets_nn_in297  <- lapply(sets_nn,  intersect, colnames(L24_raw))
sets_uni_in297 <- lapply(sets_uni, intersect, colnames(L24_raw))

eval_loo12 <- function(omit_id, sc_mode) {
  kc <- setdiff(clean12_ids, omit_id)
  Z <- if (sc_mode == "SD24") scale(L24_raw) else scale(L24_raw[c(paste0(kc, "_preRT"), paste0(kc, "_3weeks")), , drop = FALSE])
  Z[, !is.finite(Z[1, ])] <- NA_real_
  scm <- function(gs) { g <- resolve_module_genes(colnames(Z), gs); rowMeans(Z[, g, drop = FALSE], na.rm = TRUE) }
  As <- scm(mods$mTORC1_MetabCore); Ms <- scm(mods$Mtx_Mac); Ks <- scm(mods$Mac_Marker); Es <- scm(mods$Epi_Marker)
  pi <- paste0(kc, "_preRT"); wi <- paste0(kc, "_3weeks")
  dA <- As[wi] - As[pi]; dM <- Ms[wi] - Ms[pi]; dK <- Ks[wi] - Ks[pi]; dE <- Es[wi] - Es[pi]; dD <- dA - dM
  dZ <- Z[wi, , drop = FALSE] - Z[pi, , drop = FALSE]
  dM_nn  <- sapply(sets_nn_in297,  function(gs) rowMeans(dZ[, gs, drop = FALSE], na.rm = TRUE))
  dM_uni <- sapply(sets_uni_in297, function(gs) rowMeans(dZ[, gs, drop = FALSE], na.rm = TRUE))
  dD_nn  <- sweep(-dM_nn,  1, dA, "+")
  dD_uni <- sweep(-dM_uni, 1, dA, "+")
  dDN    <- dD - rowMeans(dD_nn)
  Xm <- cbind(1, dK, dE)
  mf <- fast_int_ols_hc3(Xm, cbind(dD = dD, dDN = dDN))
  nf <- fast_int_ols_hc3(Xm, dD_nn)
  uf <- fast_int_ols_hc3(Xm, dD_uni)
  nmf <- fast_int_ols_hc3(Xm, dM_nn)
  umf <- fast_int_ols_hc3(Xm, dM_uni)
  list(
    row = data.table(
      scale_mode = sc_mode, omitted_case = omit_id, n_pairs = length(kc),
      origin_in_dK_dE_hull = origin_in_hull2d(dK, dE),
      alpha_D = mf$alpha["dD"], p_ols_D = mf$p_ols["dD"], p_hc3_D = mf$p_hc3["dD"],
      alpha_D_minus_meanDstar = mf$alpha["dDN"],
      ci_hc3_DN_low = mf$alpha["dDN"] - qt(0.975, nrow(Xm) - 3L) * mf$se_hc3["dDN"],
      ci_hc3_DN_high = mf$alpha["dDN"] + qt(0.975, nrow(Xm) - 3L) * mf$se_hc3["dDN"],
      p_hc3_D_minus_meanDstar = mf$p_hc3["dDN"],
      FixedA_NN20_OLS_lt05 = sum(nf$p_ols < 0.05), FixedA_NN20_HC3_lt05 = sum(nf$p_hc3 < 0.05),
      FixedA_Unif_OLS_lt05 = sum(uf$p_ols < 0.05), FixedA_Unif_HC3_lt05 = sum(uf$p_hc3 < 0.05),
      AFree_NN20_OLS_lt05  = sum(nmf$p_ols < 0.05), AFree_NN20_HC3_lt05  = sum(nmf$p_hc3 < 0.05),
      AFree_Unif_OLS_lt05  = sum(umf$p_ols < 0.05), AFree_Unif_HC3_lt05  = sum(umf$p_hc3 < 0.05)
    ),
    h = if (omit_id == "NONE" && sc_mode == "SD24") setNames(mf$h, kc) else NULL
  )
}
f0_297 <- eval_loo12("NONE", "SD24")
h12_map <- f0_297$h
loo12_list <- list(f0_297$row[, orig_hat_h := NA_real_])
for (scm_i in c("SD24", "SD22")) {
  for (cid in clean12_ids) {
    rr <- eval_loo12(cid, scm_i)$row
    rr[, orig_hat_h := h12_map[cid]]
    loo12_list[[length(loo12_list) + 1L]] <- rr
  }
}
loo12_dt <- rbindlist(loo12_list)
setorder(loo12_dt, scale_mode, -orig_hat_h)
fwrite(loo12_dt, file.path(P$res_dir, "03_gse297038_all12_loo_and_convex_hull.tsv"), sep = "\t", na = "NA")

hull_ch12 <- chull(diffs297$Mac_Marker, diffs297$Epi_Marker)
hull_vert_dt <- data.table(
  case_id = diffs297$case_id,
  dK = diffs297$Mac_Marker,
  dE = diffs297$Epi_Marker,
  hat_h = h_ke,
  is_hull_vertex = seq_len(nrow(diffs297)) %in% hull_ch12
)
stopifnot(sum(hull_vert_dt$is_hull_vertex) == 4L, hull_vert_dt[grepl("857890$", case_id), is_hull_vertex])
fwrite(hull_vert_dt, file.path(P$res_dir, "03_gse297038_hull_vertices.tsv"), sep = "\t", na = "NA")

cat("=== R10 SCRIPT 03 SUMMARY ===\n")
print(lat7_comp_sum)
print(loo12_dt[scale_mode == "SD24", .(omitted_case, round(orig_hat_h, 4), origin_in_dK_dE_hull,
      round(alpha_D, 3), round(p_hc3_D, 4), FixedA_NN20_OLS_lt05, FixedA_Unif_OLS_lt05,
      FixedA_NN20_HC3_lt05, FixedA_Unif_HC3_lt05, round(p_hc3_D_minus_meanDstar, 4))])
print_runtime_footer("03_ccrt_longitudinal_remodeling_R10.R")

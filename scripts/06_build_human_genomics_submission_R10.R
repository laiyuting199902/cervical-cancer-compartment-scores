#!/usr/bin/env Rscript
# Export supplementary tables, copy figure files and package the production source.
# The archive checksum reflects the source revision used to build it.

suppressPackageStartupMessages({
  library(data.table)
})

script_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f)) dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", f[1])), mustWork = FALSE)) else getwd()
})
source(file.path(script_dir, "00_config.R"))
P <- get_r9_paths()
proj_root <- dirname(script_dir)

res_dir  <- P$res_dir
fig_dir  <- P$fig_dir
sub_dir  <- P$sub_dir
add_dir  <- file.path(sub_dir, "Additional_files")
sfig_dir <- file.path(sub_dir, "Figures")
ga_dir   <- file.path(sub_dir, "Graphical_Abstract")
dir.create(add_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(sfig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ga_dir, recursive = TRUE, showWarnings = FALSE)

# Clean only AF1-AF7 before rebuilding (preserve Additional_file_8_Supplementary_Figures_S1_S3.pdf)
old_af17 <- list.files(add_dir, pattern = "^Additional_file_[1-7]_", full.names = TRUE)
if (length(old_af17)) unlink(old_af17)
af8_fig <- file.path(fig_dir, "Additional_file_8_Supplementary_Figures_S1_S3.pdf")
af8_dst <- file.path(add_dir, "Additional_file_8_Supplementary_Figures_S1_S3.pdf")
if (file.exists(af8_fig) && (!file.exists(af8_dst) || normalizePath(af8_fig) != normalizePath(af8_dst))) {
  invisible(file.copy(af8_fig, af8_dst, overwrite = TRUE))
}

sanitize_csv_dt <- function(dt) {
  dt_out <- copy(dt)
  for (col in names(dt_out)) {
    if (is.character(dt_out[[col]])) {
      v <- trimws(dt_out[[col]])
      v[!nzchar(v)] <- NA_character_
      set(dt_out, j = col, value = v)
    }
  }
  dt_out
}

tidy_row <- function(section, tier, cohort, contrast, entity, comparator,
                     n_units, n_events, metric, estimate, ci_low, ci_high,
                     p_nominal, secondary_stat_type, secondary_stat_val, notes) {
  data.table(
    table_section = as.character(section),
    analysis_tier = as.character(tier),
    cohort_or_scope = as.character(cohort),
    endpoint_or_contrast = as.character(contrast),
    entity_or_module = as.character(entity),
    comparator_or_reference = as.character(comparator),
    n_units = as.numeric(n_units),
    n_events_or_hits = as.numeric(n_events),
    effect_metric = as.character(metric),
    estimate = as.numeric(estimate),
    ci_low = as.numeric(ci_low),
    ci_high = as.numeric(ci_high),
    p_nominal = as.numeric(p_nominal),
    secondary_stat_label = as.character(secondary_stat_type),
    secondary_stat_value = as.numeric(secondary_stat_val),
    method_and_multiplicity_notes = as.character(notes)
  )
}

# ==============================================================================
# Additional file 1: Frozen Modules + Full 538 Dual-Cohort Screen + 550 Solo Screen
# ==============================================================================
af1_mod <- fread(file.path(res_dir, "01_frozen_gene_modules.tsv"))
af1_538 <- fread(file.path(res_dir, "01_discovery_compartment_gene_table.tsv"))
af1_550 <- fread(file.path(res_dir, "01_gse197461_solo_550gene_discovery_screen.tsv"))

af1_p1 <- merge(
  af1_mod[, .(record_type = "Module_Registry", module_or_screen = module, role_or_class = role_and_overlap_note,
              human_symbol, mouse_symbol, perturbation_tier)],
  af1_538[, .(human_symbol = gene, log2FC_dual_vs_media, log2FC_lps_cs_interaction, log2FC_torin_vs_dual,
              delta_Myel_minus_Epi_GSE197461, n_pos_GSE197461, delta_Myel_minus_Epi_GSE297041d, n_pos_GSE297041d,
              compartment_class)],
  by = "human_symbol", all.x = TRUE, sort = FALSE
)
af1_p2 <- af1_538[, .(
  record_type = "DualCohort_538_UP_Screen", module_or_screen = "GSE235046_TierAB_UP_Screened538",
  role_or_class = compartment_class, human_symbol = gene, mouse_symbol, perturbation_tier,
  log2FC_dual_vs_media, log2FC_lps_cs_interaction, log2FC_torin_vs_dual,
  delta_Myel_minus_Epi_GSE197461, n_pos_GSE197461, delta_Myel_minus_Epi_GSE297041d, n_pos_GSE297041d,
  compartment_class
)]
af1_p3 <- af1_550[, .(
  record_type = "GSE197461_Solo_550_UP_Screen", module_or_screen = "GSE197461_Solo550_Screen",
  role_or_class = fifelse(passes_GSE197461_solo57, "Solo57_Myeloid", fifelse(in_GSE297041_dual538, "Other_InDual538", "Absent_InGSE297041")),
  human_symbol = gene, mouse_symbol, perturbation_tier, log2FC_torin_vs_dual,
  delta_Myel_minus_Epi_GSE197461, n_pos_GSE197461
)]
af1 <- rbindlist(list(af1_p1, af1_p2, af1_p3), fill = TRUE)
fwrite(sanitize_csv_dt(af1), file.path(add_dir, "Additional_file_1_Frozen_Gene_Modules.csv"), na = "NA")

# ==============================================================================
# Additional file 2: Multi-Background ORA, BMDM 2x2 + Exact 924/20 Permutations,
#                    9-Rule Discovery Gating Threshold Grid, Solo550, Legacy
#                    Hallmark mTORC1/ISR Retraction Audit, & Raw Mapping Checks
# ==============================================================================
mb  <- fread(file.path(res_dir, "01_gse235046_multibackground_enrichment.tsv"))
od  <- fread(file.path(res_dir, "01_gse235046_ortholog_and_mapping_diagnostics.tsv"))
fc  <- fread(file.path(res_dir, "01_gse235046_factorial_interaction_and_reversal.tsv"))
pm1 <- fread(file.path(res_dir, "01_bmdm_2x2_permutation_and_welch.tsv"))
th9 <- fread(file.path(res_dir, "01_discovery_threshold_grid_9rules.tsv"))
ds  <- fread(file.path(res_dir, "01_discovery_gse197461_only_sensitivity.tsv"))
lr1 <- fread(file.path(res_dir, "01_legacy_hallmark_mtorc1_isr_retraction_audit.tsv"))

af2 <- rbindlist(list(
  mb[, tidy_row("MultiBackground_ORA_UP", universe_class, background_scheme, "TierAB_UP", pathway,
                sprintf("PanelInBG=%d", panel_in_background), N_background, n_TierAB_Up, "Pct_Panel_Hit_UP",
                pct_Up_of_bg_panel, NA, NA, hyper_p_Up, "BH_FDR_12joint", fdr_Up_12joint,
                sprintf("6-panel BH q=%.3e; FG_UP=%d; Excluded=%s; %s", fdr_Up_6panel, n_foreground_Up, excluded_from_background, mapping_rule_note))],
  mb[, tidy_row("MultiBackground_ORA_DOWN", universe_class, background_scheme, "TierAB_DOWN", pathway,
                sprintf("PanelInBG=%d", panel_in_background), N_background, n_TierAB_Down, "Pct_Panel_Hit_DOWN",
                pct_Down_of_bg_panel, NA, NA, hyper_p_Down, "BH_FDR_12joint", fdr_Down_12joint,
                sprintf("6-panel BH q=%.3e; FG_DOWN=%d; Excluded=%s; %s", fdr_Down_6panel, n_foreground_Down, excluded_from_background, mapping_rule_note))],
  fc[, tidy_row("BMDM_2x2_Factorial", selection_status, "GSE235046_BMDM", "LPSxCS_and_Torin", module,
                sprintf("MouseGenes=%d", n_mouse_genes), n_factorial, 3, "Beta_LPSxCS_log2CPM",
                beta_LPSxCS_interaction, beta_LPSxCS_interaction - qt(0.975, 8) * se_LPSxCS_interaction,
                beta_LPSxCS_interaction + qt(0.975, 8) * se_LPSxCS_interaction, p_LPSxCS_nominal,
                fifelse(!is.na(fdr_LPSxCS_external7), "BH_FDR_External7", "Nominal_Torin_vs_Dual_P"),
                fifelse(!is.na(fdr_LPSxCS_external7), fdr_LPSxCS_external7, p_Torin_vs_Dual_nominal),
                sprintf("Homoskedastic 8-df model CI shown here (see BMDM_ExactPerm924_and_Welch for unequal-variance Welch CI); Media=%.2f, Dual=%.2f, TorinDelta=%+.3f (Torin P=%.2e)",
                        mean_Media, mean_LPS_CS, delta_Torin_minus_Dual, p_Torin_vs_Dual_nominal))],
  pm1[, tidy_row("BMDM_ExactPerm924_and_Welch", selection_status, "GSE235046_BMDM", "AdditiveResidual_924_and_Torin20", module,
                 sprintf("Welch_df=%.2f", welch_df), 12, resid_perm_hits_924, "Beta_LPSxCS_WelchCI",
                 beta_LPSxCS, ci_welch_low, ci_welch_high, p_resid_perm924,
                 "BH7_Perm924_or_TorinPerm20", fifelse(!is.na(fdr_BH7_perm924), fdr_BH7_perm924, p_torin_perm20),
                 sprintf("Welch P=%.3e; C(12,6)=924 hits=%d (P=%.5f); Torin-Dual=%+.3f, Welch CI=[%+.3f,%+.3f], C(6,3)=20 hits=%d (min P=0.10)",
                         p_welch, resid_perm_hits_924, p_resid_perm924, torin_minus_dual, torin_welch_low, torin_welch_high, torin_perm_hits_20))],
  lr1[, tidy_row("Legacy_Hallmark_and_TierFraction_Audit", "Historical_Branch_Audit", "GSE235046_11894_and_CandidateABC",
                 "OneSided_Hypergeom_or_TierRatio", audit_item, sprintf("Subset=%d", target_or_subset_n),
                 universe_or_denom, overlap_or_hits,
                 fifelse(grepl("^Hallmark", audit_item), "OneSided_Hypergeometric_P", "Pct_AB_of_ABC"),
                 stat_or_pct, NA, NA, fifelse(grepl("^Hallmark", audit_item), stat_or_pct, NA_real_),
                 "Target_Set_Size", target_or_subset_n, note)],
  th9[, tidy_row("Discovery_Threshold_Grid_9Rules", "Sensitivity_Grid", "GSE197461_n8_and_GSE297041_preRT5", rule_id, "Mtx_Mac_and_Mtx_Epi",
                 sprintf("pos>=%d/8,%d/5;|d|>%.1f;floor>%.1f;CAF=%s", min_pos_GSE197461, min_pos_GSE297041d, abs_delta_cutoff, mean_expr_floor_297, require_gt_CAF),
                 n_Mtx_Mac, n_Mtx_Epi, "Heldout297_MeanDelta_Dcross", heldout297_mean_delta_Dcross, NA, NA, NA,
                 "Jaccard_vs_Frozen_M46", jaccard_M46,
                 sprintf("n_M=%d, n_E=%d (Jaccard E31=%.3f); heldout GSE297041 D_cross decreases=%d/%d across 4 donors; notes 61/36 at floor>2 vs 61/38 at floor>1",
                         n_Mtx_Mac, n_Mtx_Epi, jaccard_E31, heldout297_Dcross_decreases, heldout297_n_contrasts))],
  ds[, tidy_row("Discovery_Holdout_Sensitivity", holdout_scope, "GSE297041_CCRT_Eval",
                paste0(timepoint, "_minus_preRT"), discovery_scheme, sprintf("n_genes=%d", n_genes),
                n_contrasts, n_decreases, "Mean_Delta_Dcross", mean_delta_Dcross, NA, NA, NA,
                "frac_decreases", frac_decreases,
                "ONLY Solo57 is full GSE297041 cohort holdout (3 first-visit + 4 second-visit contrasts across 4 donors); M46/M45/M44 used 5 baseline GSE297041 donors during discovery")],
  od[, tidy_row("GSE235046_Raw_and_Mapping_Audit", "Provenance_Diagnostic", "GSE235046_Orthologs",
                "Mapping_and_Count_Check", diagnostic_item, "See_Notes", 1, 1, "Diagnostic_Flag",
                1, NA, NA, NA, "None", NA, as.character(value))]
))
fwrite(sanitize_csv_dt(af2), file.path(add_dir, "Additional_file_2_GSE235046_Pathway_Decomposition.csv"), na = "NA")

# ==============================================================================
# Additional file 3: External scRNA (Incl. 3-Tier Unified Raw 14-Cancer Re-Annotation
#                    with Exact QC Totals 40,719 Epi / 7,831 Mye), Dual q24 Stage
#                    Trends (Asymptotic + Exact Perm Separated), CNA, Stratified
#                    GeoMx (68 Silva A/B/C vs 25 Normal), & Visium Coordinate Audit
# ==============================================================================
s3_sc  <- fread(file.path(res_dir, "02_scrna_compartment_segregation.tsv"))
s3_t3s <- fread(file.path(res_dir, "02_external14_3tier_summary.tsv"))
s3_t3d <- fread(file.path(res_dir, "02_external14_3tier_donor_scores.tsv"))
s3_t3t <- fread(file.path(res_dir, "02_external14_tier3_cell_totals.tsv"))
s3_tr  <- fread(file.path(res_dir, "02_scrna_progression_trends.tsv"))
s3_cp  <- fread(file.path(res_dir, "02_emtab11948_cna_paired_summary.tsv"))
s3_dn  <- fread(file.path(res_dir, "02_scrna_sample_and_donor_inventory.tsv"))
s3_gm  <- fread(file.path(res_dir, "02_gse316098_paired_compartment_tests.tsv"))
s3_gs  <- fread(file.path(res_dir, "02_gse316098_normal_vs_tumor_tests.tsv"))
s3_si  <- fread(file.path(res_dir, "02_gse316098_silva_progression.tsv"))
s3_va  <- fread(file.path(res_dir, "02_visium_archive_coordinate_audit.tsv"))

af3 <- rbindlist(list(
  s3_t3t[, tidy_row("External14_Tier3_QC_Cell_Totals", tier, "External_Invasive_Cancers_n14", "QC_UMIge1000_Genes300to6000_MTle20",
                    "Epithelial_and_Myeloid_Totals", sprintf("CommonGenes=%d", n_common_genes),
                    n_donors, total_mye_cells, "Total_QC_Epithelial_Cells", total_epi_cells, NA, NA, NA,
                    "Total_QC_Myeloid_Cells", total_mye_cells,
                    sprintf("Executed QC thresholds: UMI>=%d, detected genes %d-%d, mitochondrial reads <=%.0f%% across %d shared genes",
                            min_umi, min_genes, max_genes, max_mt_pct, n_common_genes))],
  s3_t3s[, tidy_row("External14_3Tier_Harmonization_Summary", tier, "External_Invasive_Cancers_n14", "Myeloid_minus_Epithelial",
                    module, ifelse(is.na(n_common_genes), "CohortSpecific_Genes", sprintf("CommonGenes=%d", n_common_genes)),
                    n_donors, ifelse(mean_myeloid_minus_epithelial >= 0, n_pos, n_neg), "Mean_Log2CPM_Diff_Boot20k",
                    mean_myeloid_minus_epithelial, boot20k_ci_low, boot20k_ci_high, exact_signflip_p,
                    "Direction_Concordant_Donors", ifelse(mean_myeloid_minus_epithelial >= 0, n_pos, n_neg),
                    "20,000 cohort-stratified bootstrap resamples; Tier 3 re-annotates all 14 raw matrices under unified 5-lineage classifier (UMI>=1000, genes 300-6000, mt<=20%) + 16,800 shared genes")],
  s3_t3d[grepl("16800", tier), tidy_row("External14_Tier3_Donor_Values", cohort, "Unified_16800Genes_StrictQC", "Epithelial_minus_Myeloid_Display",
                    donor_code, sprintf("n_epi=%d; n_mye=%d", n_epi, n_mye), n_epi + n_mye, n_mye, "A_Epi_minus_Mye",
                    -A_mye_minus_epi, NA, NA, NA, "M_Epi_minus_Mye", -M_mye_minus_epi,
                    sprintf("Epi31_Epi_minus_Mye=%+.3f; K_Epi_minus_Mye=%+.3f", -E_mye_minus_epi, -K_mye_minus_epi))],
  s3_sc[, tidy_row("scRNA_Segregation", tissue_scope, cohort, contrast, module,
                   fcase(grepl("AvgNC", cohort), "Within_assumed_merged_unit",
                         grepl("AllBaseline25|NormalPrecancer11", cohort), "Paired_Within_Sample",
                         default = "Paired_Within_Donor"),
                   n_pairs, ifelse(mean_diff >= 0, n_myeloid_higher, n_epi_higher), "Mean_Log2CPM_Diff",
                   mean_diff, NA, NA, exact_signflip_p, "BH_FDR_ExactSignFlip", fdr_exact_signflip,
                   sprintf("Exact 2^n sign-flip P; median=%+.3f", median_diff))][, `:=`(
                     p_wilcoxon_signedrank = s3_sc$wilcox_signedrank_p,
                     p_sign_binomial = s3_sc$sign_binom_p
                   )],
  s3_tr[, tidy_row("scRNA_Stage_Trends", "Exploratory_Dual24_and_Union36", cohort, paste0(lineage, "_vs_StageRank"), module,
                   "Ordinal_Spearman_AsymptoticP", n, n, "Spearman_rho", spearman_rho, NA, NA, p_value,
                   fifelse(!is.na(q24_primary_OM13_family), "Asymptotic_BH_q24_Primary_OM13", "Asymptotic_BH_q24_Sensitivity_OM10"),
                   fifelse(!is.na(q24_primary_OM13_family), q24_primary_OM13_family, q24_sensitivity_OM10_family),
                   sprintf("p_nominal=Asymptotic Spearman P; asymptotic q24_OM10=%s; Within6 q=%.4f; Union36 q=%.4f; exact_tied_perm_p=%s (exact_perm_BH_q24_OM13=%s; exact_perm_BH_q24_OM10=%s; n_perms=%s)",
                           ifelse(is.na(q24_sensitivity_OM10_family), "NA", sprintf("%.6f", q24_sensitivity_OM10_family)),
                           fdr_within_stratum6, q36_union_all_rows,
                           ifelse(is.na(exact_tied_perm_p), "NA", sprintf("%.6f", exact_tied_perm_p)),
                           ifelse(is.na(q24_exact_OM13), "NA", sprintf("%.6f", q24_exact_OM13)),
                           ifelse(is.na(q24_exact_OM10), "NA", sprintf("%.6f", q24_exact_OM10)),
                           ifelse(is.na(exact_tied_perm_total), "NA", as.character(exact_tied_perm_total))))],
  s3_cp[, tidy_row("E_MTAB_11948_Inferred_CNA", "Descriptive_Confounded", "E-MTAB-11948", comparison, module,
                   donor_ids, eligible_paired_donors, eligible_paired_donors, "Mean_Log2CPM_Delta", mean_delta, NA, NA, NA,
                   "None", NA, "Dynamic donor join; 20,547 author epi cells; scRNA-inferred CNA in patient1 (sample1 vs sample4) confounded w/ tumor-vs-adjacent tissue")],
  s3_gs[, tidy_row("GeoMx_GSE316098_Normal_vs_Invasive", region_scope, "GSE316098_6Patients", "panCK_Epi_minus_SIME_Stroma",
                   module, sprintf("Paired_ROIs=%d", n_paired_rois), n_patients, n_pos_epi, "Mean_Log2Q3_Diff",
                   mean_epi_minus_stroma, t_ci_low, t_ci_high, exact_signflip_p, "BH_FDR_19Modules", fdr_19modules,
                   sprintf("Equal-weight patient means (6 patients / 7 case IDs); Wilcoxon P=%.4f; separates 68 invasive Silva A/B/C pairs from 25 adjacent normal pairs", wilcox_signedrank_p))],
  s3_gm[, tidy_row("GeoMx_GSE316098_Pooled93_Reference", "Pooled_All93_ROIs", "GSE316098_6Patients", "panCK_Epi_minus_SIME_Stroma",
                   module, "93_Paired_ROIs_186_Segments", n_patients, n_pos_epi, "Mean_Log2Q3_Diff", mean_epi_minus_stroma,
                   NA, NA, exact_signflip_p, "BH_FDR_19Modules", fdr_19modules, sprintf("Exact 2^6 sign-flip; Wilcoxon P=%.4f", wilcox_signedrank_p))],
  s3_si[, tidy_row("GeoMx_GSE316098_Silva", "Exploratory_Underpowered", "GSE316098_Silva_Pairs",
                   paste0(compartment, "_Higher_minus_Lower"), module, "Within_Patient_Silva", n_patients, n_pos,
                   "Mean_Log2Q3_Diff", mean_higher_minus_lower, NA, NA, exact_signflip_p, "None", NA, "Underpowered n=4 paired cases")],
  s3_dn[, tidy_row("Sample_and_Donor_Inventory", "Cohort_Disposition", cohort, "Analyzed_Samples_and_Donors", "Sample_Count",
                   sprintf("Dual_ge20=%d; DonorMinMax=%d-%d", dual_compartment_ge20_samples, confirmed_independent_donors_min, confirmed_independent_donors_max),
                   total_samples_profiled, dual_compartment_ge20_samples,
                   "Total_Samples_Profiled", total_samples_profiled, NA_real_, NA_real_, NA,
                   "Donor_Confirmed_Equal_Flag", ifelse(confirmed_independent_donors_min == confirmed_independent_donors_max, 1, 0),
                   donor_provenance_and_assumption_note)],
  s3_va[, tidy_row("Visium_Coordinate_Audit", "Archive_Provenance", accession, "Spot_Pixel_Coordinates", "SpaceRanger_Positions",
                   "Public_GEO_Archive", n_extracted_files, as.integer(has_spot_pixel_coordinates), "Has_Pixel_Coords_Flag",
                   as.numeric(has_spot_pixel_coordinates), NA, NA, NA, "None", NA, note)]
), fill = TRUE)
setcolorder(af3, c(setdiff(names(af3), c("p_wilcoxon_signedrank", "p_sign_binomial", "method_and_multiplicity_notes")),
                   "p_wilcoxon_signedrank", "p_sign_binomial", "method_and_multiplicity_notes"))
fwrite(sanitize_csv_dt(af3), file.path(add_dir, "Additional_file_3_scRNA_and_GeoMx_Segregation.csv"), na = "NA")

# ==============================================================================
# Additional file 4: Visium GSE208654 Summary
# ==============================================================================
fwrite(sanitize_csv_dt(fread(file.path(res_dir, "02_gse208654_visium_summary.tsv"))),
       file.path(add_dir, "Additional_file_4_Visium_GSE208654_Summary.csv"), na = "NA")

# ==============================================================================
# Additional file 5: Longitudinal CCRT Remodeling (7/12 Donor Evaluability,
#                    Cutoff Grid, 150-Cell Sensitivity, Same-Subtype Myeloid,
#                    Shapley Synthetic Bulk, Complete All-12 LOO, & 4-Vertex Hull)
# ==============================================================================
s5_cr  <- fread(file.path(res_dir, "03_scrna_cross_compartment_deltas.tsv"))
s5_dh  <- fread(file.path(res_dir, "03_scrna_Dcross_vs_Hcross_donor_tests.tsv"))
s5_l12 <- fread(file.path(res_dir, "03_latest12_all_donors_evaluability.tsv"))
s5_l7  <- fread(file.path(res_dir, "03_latest7_donor_component_summary.tsv"))
s5_cut <- fread(file.path(res_dir, "03_longitudinal_cell_cutoff_sensitivity.tsv"))
s5_cs  <- fread(file.path(res_dir, "03_gse297041_composition_sensitivity_r8.tsv"))
s5_zp  <- fread(file.path(res_dir, "03_gse297041_heldout_composition_summary.tsv"))
s5_sy  <- fread(file.path(res_dir, "03_synthetic_bulk_decomposition.tsv"))
s5_sb  <- fread(file.path(res_dir, "03_myeloid_subcluster_state_divergence.tsv"))
s5_sm  <- fread(file.path(res_dir, "03_same_myeloid_subtype_longitudinal.tsv"))
s5_bt  <- fread(file.path(res_dir, "03_gse297038_paired_tests.tsv"))
s5_cg  <- fread(file.path(res_dir, "03_gse297038_change_score_regressions.tsv"))
s5_32  <- fread(file.path(res_dir, "03_gse297038_batch1_32orderings_bounds.tsv"))
s5_cm  <- fread(file.path(res_dir, "03_longitudinal_myeloid_comparators_audit.tsv"))
s5_loo <- fread(file.path(res_dir, "03_gse297038_all12_loo_and_convex_hull.tsv"))
s5_hv  <- fread(file.path(res_dir, "03_gse297038_hull_vertices.tsv"))

af5 <- rbindlist(list(
  s5_l7[, tidy_row("Latest7_Donor_Component_Summary", "Primary_ge20_Cells", "GSE297041_4_GSE236738_2_OMIX_1", "LastVisit_minus_Baseline",
                   metric, "7_of_12_Eligible_Donors", n_donors, ifelse(mean_delta < 0, n_neg, n_pos), "Mean_Log2CPM_Delta",
                   mean_delta, t_ci_low, t_ci_high, exact_signflip_p, "BH_FDR_q6", fdr_q6_BH,
                   sprintf("SD=%.3f; Pos=%d/7, Neg=%d/7", sd_delta, n_pos, n_neg))],
  s5_l12[, tidy_row("All12_Longitudinal_Donor_Evaluability", fifelse(eligible_ge20, "Eligible_ge20", "Excluded_LowEpithelial_lt20"),
                    cohort, timepoint, paste0(donor_code, "_", donor_id),
                    sprintf("nE0=%d,nM0=%d,nE1=%d,nM1=%d", nE0, nM0, nE1, nM1),
                    min_cells, as.integer(eligible_ge20), "Delta_D_cross", dD, NA, NA, NA,
                    "Delta_M_myeloid", dM,
                    sprintf("dA=%+.3f, dM=%+.3f, dK=%+.3f, dH=%+.3f, d(D-H)=%+.3f; excluded donors all have 9-17 on-treatment epithelial cells vs 1,035-5,461 myeloid cells",
                            dA, dM, dK, dH, dD_minus_dH))],
  s5_cut[, tidy_row("Longitudinal_Cell_Cutoff_Grid", "Threshold_Sensitivity", "All12_Longitudinal_Donors",
                    sprintf("min_cells_ge_%d", min_cells_per_compartment), "D_cross", "Pre_vs_LastVisit",
                    n_eligible_donors, n_D_decreases, "Mean_Delta_D_cross", mean_dD, NA, NA, exact_signflip_p_D,
                    "Min_Abs_Delta_D", min_abs_dD,
                    sprintf("dA=%+.3f, dM=%+.3f (%d/%d decreases)", mean_dA, mean_dM, n_D_decreases, n_eligible_donors))],
  s5_cs[, tidy_row("GSE297041_150Cell_Composition_Sensitivity", scheme, "GSE297041_HeldOut", timepoint, "Epithelial_Pct",
                   "150Cell_Visit_322_onRT1_Check", n_visits, n_visits, "Mean_Pct_Epithelial", mean_pct_epi, NA, NA, NA,
                   "Mean_Pct_Myeloid_ExclNeut", mean_pct_mye,
                   sprintf("Mean_Pct_Neutrophil=%.2f%%; Combined_Myeloid_Plus_Neut=%.2f%%; visit 322_on_RT_1 has 150 QC cells (4 Epi, 1 Myel)",
                           mean_pct_neut, mean_pct_mye + mean_pct_neut))],
  s5_cr[, tidy_row("scRNA_CrossCompartment", summary_level, cohort_or_rule, "OnTx_minus_PreRT", metric,
                   sprintf("UniqueDonors=%d", n_unique_donors), n_contrasts, n_neg, "Mean_Log2CPM_Delta", mean_delta,
                   NA, NA, NA, "Median_Delta", median_delta, sprintf("Pos=%d, Neg=%d", n_pos, n_neg))],
  s5_dh[, tidy_row("scRNA_Dcross_vs_Hcross", "Unique_Donor_Test", rule, "D_cross_minus_H_cross", "D_cross", "H_cross",
                   n_unique_donors, D_down, "Mean_Diff_Log2CPM", mean_D_minus_H, NA, NA, paired_signflip_p,
                   "Exact_McNemar_P", exact_McNemar_p, sprintf("D_down=%d/7, H_down=%d/7", D_down, H_down))],
  s5_zp[, tidy_row("GSE297041_ZeroPadded_Comp", "12Visits_4Donors", "GSE297041_HeldOut", timepoint, broad_lineage,
                   sprintf("Present_%d_of_4", n_donors_present), n_profiled_donors, n_donors_present, "Mean_Pct_QC_Cells",
                   mean_pct, pmax(0, mean_pct - 1.96 * se_pct), mean_pct + 1.96 * se_pct, NA, "SD_pct", sd_pct, "Explicit 0% when lineage absent")],
  s5_sy[, tidy_row("Synthetic_Bulk_3Term_and_Shapley", "Mutually_Exclusive_LinearCPM_Mix", cohort, contrast, module, "CommonSupport_Identity",
                   n_patients, n_neg_FixedBaselineWeights, "FixedBaseWeight_Intrinsic_Delta", mean_FixedBaselineWeights,
                   NA, NA, NA, "CommonSupport_Total", mean_Total_CommonSupport,
                   sprintf("Comp=%+.3f, Inter=%+.3f, Shapley_Intr=%+.3f, Shapley_Comp=%+.3f, AllEligible=%+.3f (log2[1+mixed CPM], distinct from bulk gene-z)",
                           mean_FixedBaselineProfiles, mean_Interaction, mean_Shapley_Intrinsic, mean_Shapley_Composition, mean_Total_AllEligible))],
  s5_sm[, tidy_row("Same_Myeloid_Subtype_Longitudinal", "Matched_Subtype_ge20", cohort, "OnTx_minus_PreTx", subtype,
                   "Within_Donor_Same_Subcluster", n_paired_donors, n_M_up, "Mean_Log2CPM_Delta_M", mean_dM,
                   NA, NA, NA, "Mean_Log2CPM_Delta_K", mean_dK,
                   sprintf("M_up=%d/%d; K_up=%d/%d (heterogeneous across macrophage/monocyte/DC subclusters)", n_M_up, n_paired_donors, n_K_up, n_paired_donors))],
  s5_sb[, tidy_row("Myeloid_Subcluster_Divergence", scoring_scheme, cohort, comparison, "Mtx_Mac_minus_Mac_Marker",
                   "Same_Donor_Timepoint", n_paired_donor_timepoints, n_pairs_MminusK_higher, "Mean_d_M_minus_K",
                   mean_d_MminusK, NA, NA, NA, "DonorMean_d_M_minus_K", donor_level_mean_d_MminusK,
                   sprintf("UniqueDonors=%d; dM=%+.3f (%d+); dK=%+.3f (%d+)", n_unique_donors, mean_dM, n_pairs_M_higher, mean_dK, n_pairs_K_higher))],
  s5_bt[, tidy_row("GSE297038_Clean12_Paired", "WithinCohort_ScoreUnits", "GSE297038_Batch2_Clean12", "3wk_minus_preRT",
                   module, sprintf("SD24=%.6f", sample24_sd), n_pairs, ifelse(mean_delta_score_units < 0, n_neg, n_pos),
                   "Mean_Delta_ScoreUnits", mean_delta_score_units, NA, NA, exact_signflip_p, "BH_FDR_18Vars", fdr_18vars,
                   sprintf("In SD24=%+.3f; Wilcoxon P=%.4f; 24-var q=%.4f", mean_delta_in_24sample_SDs, paired_wilcox_p, fdr_all24_evaluated))],
  s5_cg[, tidy_row("GSE297038_OLS_HC3_Intercept", sprintf("df=%d", residual_df), "GSE297038_Clean12", model_formula,
                   "Conditional_Intercept", sprintf("max_h=%.4f", max_hat_leverage), n_pairs, residual_df, "Intercept_ScoreUnits",
                   intercept_estimate, ols_ci_low, ols_ci_high, ols_p_twosided, "HC3_t_P_twosided", hc3_t_p_twosided,
                   sprintf("HC3 CI=[%+.3f,%+.3f]; Primary6 q=%s; LOO OLS P=[%.4g,%.4g]", hc3_ci_low, hc3_ci_high,
                           ifelse(is.na(q_BH_primary6), "NA", sprintf("%.3f", q_BH_primary6)), loo_ols_p_min, loo_ols_p_max))],
  s5_32[, tidy_row("GSE297038_Batch1_32Orderings", "Chronological_Bounds_SD34", "GSE297038_All17_vs_Clean12", scenario, index,
                   "32_Assignments", n_pairs, n_decreases, "Mean_Delta_ScoreUnits", mean_delta, NA, NA, exact_signflip_p,
                   "Median_Delta", median_delta, "17-pair (34-sample z) bounds fixing 12 clean Batch-2 pairs and permuting 5 unresolved Batch-1 pairs")],
  s5_cm[, tidy_row("Longitudinal_Comparators_1000", "OLS_HC3_Counterfactual", comparator_design, "Delta_given_KE",
                   "1000_Set_Ensemble",
                   sprintf("ResidCor_eA_eMstar=%+.4f; ResidCov_df9=%+.4f", median_resid_cor_eA_eMstar, median_resid_cov_df9_eA_eMstar),
                   1000, n_ols_p_lt_05, "Frac_OLS_P_lt_05", frac_ols_p_lt_05,
                   NA, NA, NA_real_, "Frac_HC3_P_lt_05", frac_hc3_p_lt_05,
                   sprintf("p_nominal=NA (rejection fraction, not a P value); n_OLS=%d/1000 (%.3f), n_HC3=%d/1000 (%.3f); med_int=%+.4f; complete46=%d; scRNA 10/10=%.3f, 7/7=%.3f, bulk 12/12=%.3f",
                           n_ols_p_lt_05, frac_ols_p_lt_05, n_hc3_p_lt_05, frac_hc3_p_lt_05, bulk_adj_KE_median_intercept,
                           n_complete_46gene_sets, scRNA_10contrasts_all_same_dir_frac, scRNA_7donors_latest_all_same_dir_frac, bulk_GSE297038_12pairs_all_same_dir_frac))],
  s5_loo[, tidy_row("GSE297038_All12_SinglePair_LOO_and_ConvexHull", scale_mode, "GSE297038_Diagnostic_LOO",
                    paste0("Omit_", omitted_case), "Delta_D_and_Comparators_given_KE",
                    sprintf("orig_h=%s; origin_in_hull=%s", ifelse(is.na(orig_hat_h), "Full12", sprintf("%.4f", orig_hat_h)), origin_in_dK_dE_hull),
                    n_pairs, FixedA_NN20_OLS_lt05, "Alpha_D_minus_MeanDstar_NN20",
                    alpha_D_minus_meanDstar, ci_hc3_DN_low, ci_hc3_DN_high, p_hc3_D_minus_meanDstar,
                    "FixedA_NN20_HC3_Hits_of_1000", FixedA_NN20_HC3_lt05,
                    sprintf("Diagnostic only (NOT primary inference): alpha_D=%+.3f (OLS P=%.4f, HC3 P=%.4f); FixedA NN20 OLS/HC3=%d/%d, Unif=%d/%d; AFree NN20=%d/%d, Unif=%d/%d",
                            alpha_D, p_ols_D, p_hc3_D, FixedA_NN20_OLS_lt05, FixedA_NN20_HC3_lt05,
                            FixedA_Unif_OLS_lt05, FixedA_Unif_HC3_lt05, AFree_NN20_OLS_lt05, AFree_NN20_HC3_lt05,
                            AFree_Unif_OLS_lt05, AFree_Unif_HC3_lt05))],
  s5_hv[, tidy_row("GSE297038_Covariate_Hull_Vertices", fifelse(is_hull_vertex, "Hull_Vertex_4of12", "Interior_Point_8of12"),
                   "GSE297038_Clean12", "dK_dE_2D_ConvexHull", case_id, sprintf("hat_h=%.4f", hat_h),
                   12, as.integer(is_hull_vertex), "Delta_K_ScoreUnits", dK, NA, NA, NA,
                   "Delta_E_ScoreUnits", dE,
                   fifelse(is_hull_vertex, "Exact chull(dK, dE) vertex (854828, 852395, 857890, 856882)", "Interior to 4-vertex (dK, dE) convex hull"))]
))
fwrite(sanitize_csv_dt(af5), file.path(add_dir, "Additional_file_5_CCRT_Longitudinal_Remodeling.csv"), na = "NA")

# ==============================================================================
# Additional file 6: Clinical Models, Denominator Flow, Var(D) Decomposition,
#                    Direct A vs M vs D vs Free A+M, Same-Patient R(D)/R(A) and
#                    R(Lipo8)/R(Glyco5) Properly Separated, Time-Varying RoR,
#                    Dynamic IPCW-RMST ESS (83.0/75.5), IPW, Ridge CV, GSE44001
#                    Trajectory, Excluded Legacy Cohorts, & 100k Strict Myeloid
# ==============================================================================
s6_df  <- fread(file.path(res_dir, "04_tcga_denominator_flow.tsv"))
s6_vd  <- fread(file.path(res_dir, "04_tcga_D_variance_decomposition.tsv"))
s6_amd <- fread(file.path(res_dir, "04_cox_A_M_D_AM_direct_comparison.tsv"))
s6_rda <- fread(file.path(res_dir, "04_tcga_same_patient_RoR_D_vs_A.tsv"))
s6_g44 <- fread(file.path(res_dir, "04_gse44001_adjustment_trajectory.tsv"))
s6_m2e <- fread(file.path(res_dir, "04_tcga_m2_purity_and_100k_strict.tsv"))
s6_m2b <- fread(file.path(res_dir, "04_tcga_m2_purity_boot3000_bonf4.tsv"))

s6_cx  <- fread(file.path(res_dir, "04_cox_survival_models.tsv"))
s6_st  <- fread(file.path(res_dir, "04_tcga_stacked_cox_endpoint_dissociation.tsv"))
s6_lgd <- fread(file.path(res_dir, "04_tcga_direct_lipo8_vs_glyco5_ror.tsv"))
s6_tv  <- fread(file.path(res_dir, "04_tcga_time_varying_ror_audit.tsv"))
s6_rm  <- fread(file.path(res_dir, "04_tcga_ipcw_rmst_audit.tsv"))
s6_hy  <- fread(file.path(res_dir, "04_tcga_symmetric_hypoxia_dissociation.tsv"))
s6_p3  <- fread(file.path(res_dir, "04_tcga_purity_and_3q26_correlations.tsv"))
s6_sb  <- fread(file.path(res_dir, "04_tcga_subarm_glyco5_vs_lipo8_bootstrap.tsv"))
s6_rc  <- fread(file.path(res_dir, "04_tcga_primary_therapy_response.tsv"))
s6_dl  <- fread(file.path(res_dir, "04_delong_paired_roc.tsv"))
s6_lg  <- fread(file.path(res_dir, "04_tcga_response_multivariable_logit.tsv"))
s6_lr  <- fread(file.path(res_dir, "04_nested_lrt_diagnostics.tsv"))
s6_cv  <- fread(file.path(res_dir, "04_tcga_ridge_cv_and_calibration.tsv"))
s6_ph  <- fread(file.path(res_dir, "04_ph_piecewise_and_tt_diagnostics.tsv"))
s6_tr  <- fread(file.path(res_dir, "04_tcga_timeROC_OS.tsv"))
s6_qc  <- fread(file.path(res_dir, "04_tcga_2x2_quadrant_cox_models.tsv"))
s6_sh  <- fread(file.path(res_dir, "04_bulk_split_half_reliability.tsv"))
s6_pm  <- fread(file.path(res_dir, "04_random_gene_permutation_nulls.tsv"))
s6_mc  <- fread(file.path(res_dir, "04_matched_myeloid_comparator_benchmark.tsv"))
s6_pl  <- fread(file.path(res_dir, "04_tcga_multi_algorithm_myeloid_polarization.tsv"))
s6_mb  <- fread(file.path(res_dir, "04_tcga_m1_m2_paired_bootstrap.tsv"))
s6_pn  <- fread(file.path(res_dir, "04_tcga_afree_myeloid_specificity_benchmark.tsv"))
s6_cl  <- fread(file.path(res_dir, "04_tcga_k_m2_three_level_collinearity.tsv"))
s6_ex  <- fread(file.path(res_dir, "04_tcga_exhaustive_c46_5_deletions.tsv"))
s6_dp  <- fread(file.path(res_dir, "04_tcga_missingness_and_treatment_audit.tsv"))
s6_15  <- fread(file.path(res_dir, "04_gse151666_stage_correlations.tsv"))
s6_16  <- fread(file.path(res_dir, "04_gse168009_exact_tests.tsv"))
s6_dg  <- fread(file.path(res_dir, "04_dgidb_module_drug_interactions.tsv"))
s6_cp  <- fread(file.path(res_dir, "04_platform_module_gene_coverage.tsv"))
s6_tvs <- fread(file.path(res_dir, "04_tcga_time_varying_boot500_and_splits.tsv"))
s6_al  <- fread(file.path(res_dir, "04_tcga_legacy_alias_audit.tsv"))
s6_m41 <- fread(file.path(res_dir, "04_tcga_m_minus_m41_boot3000_n298.tsv"))
s6_m45 <- fread(file.path(res_dir, "04_tcga_m45_m44_myeloid_sensitivity.tsv"))
s6_ipd <- fread(file.path(res_dir, "04_tcga_ipw_bootstrap_diagnostics.tsv"))
ipw_h3_row <- s6_ipd[histology_spec == "hist_grp"]
ipw_h2_row <- s6_ipd[histology_spec == "hist_2"]
stopifnot(nrow(ipw_h3_row) == 1L, nrow(ipw_h2_row) == 1L)
stopifnot(all(c("positive_OS", "positive_PFI", "ESS_OS", "ESS_PFI") %in% names(s6_rm)))

af6 <- rbindlist(list(
  s6_df[, tidy_row("TCGA_Denominator_Flow", "Cohort_Disposition", "TCGA-CESC", subset_id, "Sample_and_Event_Counts",
                   sprintf("OS=%s,PFI=%s,nonCR=%s", ifelse(is.na(OS_events),"NA",OS_events), ifelse(is.na(PFI_events),"NA",PFI_events), ifelse(is.na(nonCR_events),"NA",nonCR_events)),
                   n, OS_events, "SD_D_ScoreUnits", SD_D, SD_A, SD_M, NA, "PFI_Events", PFI_events,
                   sprintf("CI cols store SD_A and SD_M; %s", note))],
  s6_vd[, tidy_row("TCGA_D_Variance_Decomposition", "Boot3000_n302", "TCGA-CESC_n302", "D_equals_A_minus_M", metric,
                   "Exact_Variance_Identity", 302, 3000, "Variance_or_Correlation_Metric", estimate, ci_low, ci_high,
                   NA, "None", NA, "Algebraic decomposition Var(D) = Var(A) + Var(M) - 2Cov(A,M); 3,000 patient bootstrap resamples")],
  s6_amd[, tidy_row("Direct_Cox_A_vs_M_vs_D_vs_FreeAM", specification, "TCGA-CESC_302SD", endpoint, "A_vs_D_and_Free_A_plus_M",
                    sprintf("slopes=%d (+1 in A+M)", n_slopes_single), n, events, "A_HR_per_302SD",
                    A_HR, A_CI_low, A_CI_high, A_p, "D_HR_per_302SD", D_HR,
                    sprintf("D=[%.3f,%.3f] (P=%.4g, AIC=%.2f vs A_AIC=%.2f); free M in A+M=%.3f [%.3f,%.3f] (P=%.3f, LRT_AM_vs_A P=%.3f); 1-df LRT(A+M vs D) chisq=%.3f (P=%.4f); exact standardized constraint bA/SD(A)+bM/SD(M)=0 Wald P=%.4f (non-nested A vs D compared by AIC, not LRT)",
                            D_CI_low, D_CI_high, D_p, D_AIC, A_AIC, free_M_in_AM_HR, free_M_CI_low, free_M_CI_high, free_M_p,
                            LRT_AM_vs_A_p, LRT_AM_vs_D_chisq, LRT_AM_vs_D_p, Wald_exact_constraint_p))],
  s6_rda[, tidy_row(ifelse(left_score == "z_L8" & right_score == "z_G5",
                           "SamePatient_4Model_RoR_Lipo8_vs_Glyco5",
                           "SamePatient_4Model_RoR_D_vs_A"),
                    "Paired_dfbeta_ClusterRobust", "TCGA-CESC", comparison,
                    paste0(left_score, "_over_", right_score), hypoxia, n, OS_events, "Direct_Ratio_RoR_Left_over_Right",
                    direct_ratio_left_over_right, direct_CI_low, direct_CI_high, direct_p, "RoR_Right_Alone", RoR_right,
                    sprintf("PFI_ev=%d; Left RoR=%.4f [%.3f,%.3f] (P=%.4g); Right RoR=%.4f [%.3f,%.3f] (P=%.4g); No detected difference between the named left and right scores. Equivalence was not tested.",
                            PFI_events, RoR_left, RoR_left_CI_low, RoR_left_CI_high, RoR_left_p,
                            RoR_right, RoR_right_CI_low, RoR_right_CI_high, RoR_right_p))],
  s6_g44[, tidy_row("GSE44001_Adjustment_Trajectory", specification, "GSE44001_EarlySurgical_n300", "DFS_38Events", score,
                    "Sequential_Covariate_Adjustment", n, events, "HR_per_300SD", HR, CI_low, CI_high, p_value,
                    "None", NA, "Early-stage surgical FIGO IA2-IIA FFPE DASL cohort (GPL14951 lacks NCKAP5L -> 45/46 M genes)")],
  tidy_row("Excluded_Legacy_Cohorts_Disposition", "Scope_Boundary_No_New_Models", "CGCI-HTMCP-CC", "Excluded_Incomplete_Local_RNA",
           "Legacy_fixed11_Audit", "0_Gene_Overlap_with_A13_or_M46", 123, 74, "Local_STAR_Files_Available",
           8, NA, NA, NA, "Positive_OS_Time_Cases", 118,
           "Excluded on frozen local archive scope: only 8/196 STAR count files present locally; legacy fixed11 table has 0 gene overlap with mTORC1_MetabCore or Mtx_Mac"),
  tidy_row("Excluded_Legacy_Cohorts_Disposition", "Scope_Boundary_No_New_Models", "GSE52903", "Excluded_No_Symbol_Annotation",
           "Legacy_fixed11_Audit", "0_Gene_Overlap_with_A13_or_M46", 51, 16, "Frozen_Full_Platform_Annotation_Files",
           0, NA, NA, NA, "Mortality_Events", 16,
           "Excluded on frozen local archive scope: legacy fixed11 table has 0 gene overlap with mTORC1_MetabCore or Mtx_Mac and symbol-mapped platform matrix is absent locally"),
  s6_m2e[deconv_output %in% c("Macrophage M2_QUANTISEQ","Macrophage M2_CIBERSORT","Macrophage M2_CIBERSORT-ABS","Macrophage M2_XCELL"),
         tidy_row("M2_Purity289_and_Strict100k_Benchmark", scheme, sprintf("TCGA-CESC_n%d", n), deconv_output, "Mtx_Mac",
                  sprintf("NullSets=%d; PurityAdj=%s", n_null_sets, purity_adjusted), n, n_null_sets, "Spearman_or_PartRank_rho_M",
                  rho_M, NA, NA, p_twosided, "BH_q37_TwoSided", q37_BH,
                  sprintf("rho_K=%+.3f; null_mean=%+.3f; diff=%+.3f; null>M=%.1f%%; q4_2s=%.4f",
                          rho_K, null_mean, diff_M_minus_null, 100 * frac_null_gt_M, q4_BH))],
  s6_m2b[, tidy_row("M2_Purity289_Boot3000_Bonf4", fifelse(purity_adjusted, "PurityAdj_n289", "Raw_n302"),
                    sprintf("TCGA-CESC_n%d", n), contrast_id, "M_vs_K_and_Strict127", "Bonf4_and_95CI_Seed20261224",
                    n, 3000, "Correlation_or_Paired_Difference", estimate, bonf4_low, bonf4_high, NA,
                    "Nominal_CI95_High", ci95_high,
                    sprintf("CI cols store Bonf4 (98.75%%) bounds; nominal 95%% CI=[%+.4f, %+.4f]; conditional on 127 pre-screened strict reference sets", ci95_low, ci95_high))],
  s6_cx[, tidy_row("Cox_Survival_Models", stratum, endpoint, adj, module, sprintf("df_slopes=%d", df_slopes),
                   n, events, "HR_per_SD", HR, CI_low, CI_high, p, "BH_FDR_Orig12", fdr_orig12,
                   sprintf("z=%+.3f; C-index=%.3f; PH term P=%s, global P=%s", z, concordance, ifelse(is.na(schoenfeld_term_p), "NA", sprintf("%.4f", schoenfeld_term_p)), ifelse(is.na(schoenfeld_global_p), "NA", sprintf("%.4f", schoenfeld_global_p))))],
  s6_st[, tidy_row("Stacked_Cox_RoR_X9_and_X10", analysis_status, model_label, paste0("OS_vs_PFI_", horizon),
                   score, hypoxia_var, n_patients, OS_events, "RoR_HypOverScore_OS_vs_PFI",
                   Ratio_of_Ratios_HypOverScore_OS_vs_PFI, RoR_ClusterRobust_CI_low, RoR_ClusterRobust_CI_high,
                   RoR_ClusterRobust_p, "BH_FDR_5ScoreFamily", RoR_q_5ScoreFamily_BH,
                   sprintf("PFI_ev=%d; scale=%s (scoreSD=%.4f, hypSD=%.4f); 2-df joint P=%.4f; %s",
                           PFI_events, sd_scale_label, score_sd_used, hyp_sd_used, Joint_2df_Endpoint_Equality_p,
                           ifelse(is.na(RoR_ExpWeightBoot2000_CI_low),
                                  "ExpBoot2k=not_run_for_this_row",
                                  sprintf("ExpBoot2k exp(q)=[%.4f,%.4f], direct=[%.4f,%.4f] (warn OS=%d,PFI=%d)",
                                          RoR_ExpWeightBoot2000_CI_low, RoR_ExpWeightBoot2000_CI_high,
                                          RoR_ExpWeightBoot2000_DirectQuantile_low, RoR_ExpWeightBoot2000_DirectQuantile_high,
                                          ExpBoot_Warnings_OS, ExpBoot_Warnings_PFI))))],
  s6_lgd[, tidy_row("Direct_Lipo8_vs_Glyco5_RoR", "Same_Patient_dfbeta", "TCGA-CESC_n295", "OS_vs_PFI",
                    comparison, "Hypoxia_NoOverlap", 295, NA_real_, "Direct_Ratio_Lipo8_over_Glyco5",
                    ratio, ci_low, ci_high, p_value, "None", NA, "OS_ev=71, PFI_ev=70; null across separate (0.897) & joint entry (0.991)")],
  s6_tv[, tidy_row("TimeVarying_RoR_Audit_17Specs", "Exploratory_PostHoc", sprintf("hist=%s", hist_spec),
                   sprintf("%s_tau%s", time_transform, ifelse(is.finite(tau_yr), paste0(tau_yr, "y"), "Inf")),
                   model_label, "OS_vs_PFI_ClusterRobust", n_pos_followup, NA_real_, "exp_Slope_logRoR",
                   exp_slope, ci_low, ci_high, p_slope, "n_warnings_orig", n_warnings_orig,
                   sprintf("n_init=%d; event_risk OS=%d/PFI=%d/union=%d (expanded OS=%d/PFI=%d/union=%d); ev OS=%d/PFI=%d; raw slope=%+.4f (SE=%.4f); LOO_warn_dyn=%s",
                           n_initial, n_risk_OS, n_risk_PFI, n_risk_union,
                           n_expanded_risk_OS, n_expanded_risk_PFI, n_expanded_risk_union,
                           events_OS, events_PFI, slope_logRoR, se_cluster,
                           ifelse(is.na(n_warnings_loo_jackknife), "NA", as.character(n_warnings_loo_jackknife))))],
  s6_tvs[, tidy_row("TimeVarying_Boot500_and_Splits", "Exploratory_PostHoc", "TCGA-CESC_n284_hist2", analysis_type,
                    "D_vs_X9_logRoR", "OS_vs_PFI", 284, NA_real_, "Late_over_Early_or_BootExpSlope",
                    late_over_early_ratio, ci_low, ci_high, p_value, "warn_total", warn_OS + warn_PFI,
                    sprintf("split_yr=%s; early_RoR=%s; late_RoR=%s; n_boot=%s; warn OS=%d/PFI=%d",
                            ifelse(is.na(split_yr), "NA", as.character(split_yr)),
                            ifelse(is.na(early_RoR), "NA", sprintf("%.3f", early_RoR)),
                            ifelse(is.na(late_RoR), "NA", sprintf("%.3f", late_RoR)),
                            ifelse(is.na(n_boot), "NA", as.character(n_boot)), warn_OS, warn_PFI))],
  s6_rm[, tidy_row("IPCW_RMST_Sensitivity", "PH_Free_Check", "TCGA-CESC_n284", sprintf("tau_%dy", tau_years),
                   quantity, "Cluster_Boot_B1000_284SD", n, NA_real_, "RMST_Years", est_years, ci_low, ci_high, p_wald,
                   "Boot_SE", boot_se,
                   sprintf("284-case SD. At %dy OS/PFI positive weights %d/%d, Kish ESS %.1f/%.1f.",
                           tau_years, positive_OS, positive_PFI, ESS_OS, ESS_PFI))],
  s6_hy[, tidy_row("Symmetric_Hypoxia_Joint", model_scope, "TCGA-CESC", endpoint, primary_term, "Hypoxia_NoOverlap",
                   n, events, "Primary_HR_or_OR", primary_effect_ratio, primary_ci_low, primary_ci_high, primary_p,
                   "Hypoxia_P_in_SameModel", hypoxia_p, sprintf("Hypoxia eff=%.3f [%.3f,%.3f]", hypoxia_effect_ratio, hypoxia_ci_low, hypoxia_ci_high))],
  s6_p3[, tidy_row("Purity_and_3q_RegionalProxy", "RankPartial_df286", "TCGA-CESC", "3q_7_6_4_Gene_PurityAdj",
                   module, "ABSOLUTE_n289", n_absolute, n_tcga, "RP_rho_3q_7gene", rho_3q_7gene_purity_rank_partial,
                   NA, NA, p_3q_7gene_rp_df286, "RP_rho_strict3q26_4gene", rho_strict3q26_4gene_purity_rp,
                   sprintf("3q6_NoPIK3CA RP=%.3f (P=%.3g); strict3q26_4 P=%.3g; Purity=%.3f; PIK3CA=%.3f; Hyp=%.3f",
                           rho_3q_6gene_NoPIK3CA_purity_rank_partial, p_3q_6gene_NoPIK3CA_rp_df286, p_strict3q26_4gene_rp_df286,
                           rho_ABSOLUTE_purity, rho_PIK3CA_raw, rho_Hypoxia_NoOverlap))],
  s6_al[, tidy_row("Legacy_Alias_Sensitivity", "n302_TCGA", "TCGA-CESC", "Without_vs_With_LegacyAlias",
                   module, sprintf("alias=%s (%d->%d)", legacy_symbol, n_without_legacy, n_with_legacy),
                   302, n_with_legacy, "Spearman_rho", spearman_without_vs_with, NA, NA, NA,
                   "legacy_sd_tcga", legacy_sd_tcga,
                   sprintf("Without=%d vs With=%d genes; legacy symbol %s SD=%.4f in TCGA-CESC (n=302)",
                           n_without_legacy, n_with_legacy, legacy_symbol, legacy_sd_tcga))],
  s6_sb[, tidy_row("SubArm_Glyco5_vs_Lipo8_Boot", "Raw3k_and_Purity10k", "TCGA-CESC", "rho(G)-rho(L)",
                   "Glyco5_minus_Lipo8", reference, n_abs, 10000, "PurityRP_Delta_rho", diff_G_minus_L_purity_rp,
                   boot10k_pur_ci_low, boot10k_pur_ci_high, NA, "Raw_Delta_rho_n302", diff_G_minus_L_raw,
                   sprintf("Raw 3k CI=[%.3f,%.3f]; Bonf4 purity CI=[%.3f,%.3f]; Bonf6=[%.3f,%.3f] (nominal CI only; not DNA CNV)",
                           boot3000_raw_ci_low, boot3000_raw_ci_high, boot10k_pur_bonf4_low, boot10k_pur_bonf4_high,
                           boot10k_pur_bonf6_low, boot10k_pur_bonf6_high))],
  s6_rc[, tidy_row("Primary_Response_ROC", "Apparent_ROC", "TCGA-CESC_n210", "nonCR_vs_CR", module, "DeLong_CI",
                   n_CR + n_nonCR, n_nonCR, "ROC_AUC", ROC_AUC, AUC_CI_low, AUC_CI_high, wilcox_p, "BH_FDR_All", fdr_all,
                   sprintf("nonCR-CR diff=%+.3f", diff_nonCR_minus_CR))],
  s6_dl[, tidy_row("Paired_DeLong_ROC", scope, "TCGA-CESC", comparison, "mTOR_Mtx_Div", "Comparator",
                   n, events, "Delta_AUC", delta_AUC, ci_low, ci_high, p_value, "Spearman_rho_DH", spearman_rho_DH,
                   sprintf("AUC_prim=%.3f vs AUC_comp=%.3f", AUC_primary, AUC_comparator))],
  s6_lg[, tidy_row("Response_Logit_and_IPW", model_group, "TCGA-CESC", "nonCR_Logit", evaluated_term, formula,
                   n, events, "OR_per_SD", OR_per_SD, CI_low, CI_high, p_value, "df_slopes", df_slopes,
                   fifelse(grepl("TwoStageBootstrap.*hist3", model_group),
                           sprintf("AIC=IPW_Quasi; dynamic B=2000 hist_grp: rank_def=%d, boundary=%d, fixedX_alias=%d, overlap=%d, clean=%d",
                                   ipw_h3_row$n_rank_deficient, ipw_h3_row$n_boundary_fitted, ipw_h3_row$n_fixedX_alias_or_sparse,
                                   ipw_h3_row$n_boundary_and_alias_overlap, ipw_h3_row$n_clean_no_flag),
                           fifelse(grepl("TwoStageBootstrap.*hist2", model_group),
                                   sprintf("AIC=IPW_Quasi; dynamic B=2000 hist_2: rank_def=%d, boundary=%d, fixedX_alias=%d, overlap=%d, clean=%d",
                                           ipw_h2_row$n_rank_deficient, ipw_h2_row$n_boundary_fitted, ipw_h2_row$n_fixedX_alias_or_sparse,
                                           ipw_h2_row$n_boundary_and_alias_overlap, ipw_h2_row$n_clean_no_flag),
                                   fifelse(grepl("IPW", model_group),
                                           "AIC=IPW_Quasi; fixed-weight sandwich SE (no two-stage bootstrap run; bootstrap warnings not applicable)",
                                           sprintf("AIC=%s; unweighted complete-case logistic model (no IPW weighting)",
                                                   ifelse(is.na(AIC), "NA", sprintf("%.2f", AIC)))))))],
  s6_ipd[, tidy_row("IPW_TwoStage_Bootstrap_Diagnostics", histology_spec, "TCGA-CESC_n295_to_208", "B2000_Seed20261221",
                    "mTOR_Mtx_Div_208SD", sprintf("ESS=%.1f; w=%.2f-%.2f", ess, w_min, w_max),
                    B, n_clean_no_flag, "OR_per_208SD", OR_per_208SD, boot_CI_low, boot_CI_high, boot_Wald_p,
                    "n_boundary_fitted", n_boundary_fitted,
                    sprintf("rank_def=%d; fixedX_alias=%d; overlap=%d; err=%d; finite=%d",
                            n_rank_deficient, n_fixedX_alias_or_sparse, n_boundary_and_alias_overlap, n_error, n_finite))],
  s6_lr[, tidy_row("Nested_1df_LRT_and_VIF", comparison, "TCGA-CESC", endpoint, "Mtx_Mac", sprintf("VIF=%.4f", VIF_Mtx_Mac_PerDesign),
                   n, events, "M_HR_or_OR_per_SD", M_effect_per_SD, M_ci_low, M_ci_high, p_LRT, "LR_chisq_1df", LR_chisq_stat,
                   sprintf("Complete-case SD scale (295 survival / 208 response); asymptotic LRT df=%d; delta_AIC=%+.3f", df, delta_AIC))],
  s6_cv[, tidy_row("Ridge_CV_50x5Fold", scaling_scheme, "TCGA-CESC_n208", "OOF_nonCR", model, sprintf("slopes=%d", n_slope_params),
                   n, events, "Mean_OOF_AUC", mean_AUC, fold_split_q025_AUC, fold_split_q975_AUC, NA, "Mean_Brier", mean_Brier,
                   sprintf("CI cols = CV fold-split 2.5-97.5%% quantiles across 50 splits (not patient CI); NullBrier=%.4f; CalInt=%+.3f; CalSlp=%.3f", null_prevalence_Brier, mean_cal_intercept, mean_cal_slope))],
  s6_ph[, tidy_row("PH_Piecewise_and_tt", analysis, "TCGA-CESC_OS", term, "mTOR_Mtx_Div", "PH_Diagnostic",
                   n, events, "HR_per_SD", HR, CI_low, CI_high, p_value, "Interaction_Diff_P", interaction_or_diff_p, note)],
  s6_tr[, tidy_row("Apparent_TimeROC_OS", evaluation_type, "TCGA-CESC_OS", sprintf("Landmark_%dy", horizon_years),
                   "Stage_plus_D", "Apparent_InSample", 295, 71, "TimeROC_AUC", AUC_StagePlusDiv_Apparent,
                   AUC_StagePlusDiv_Apparent - 1.96 * SE_Combined, AUC_StagePlusDiv_Apparent + 1.96 * SE_Combined,
                   NA, "AUC_StageOnly", AUC_StageOnly, sprintf("D_alone=%.3f (SE=%.3f)", AUC_mTOR_Mtx_Div, SE_Div))],
  s6_qc[, tidy_row("Quadrant_2x2_Cox", model_tier, "TCGA-CESC", endpoint, term, reference, n, events, "HR", HR, CI_low, CI_high, p_value, "None", NA, "Illustrative median split")],
  s6_sh[, tidy_row("SplitHalf_Reliability", "B200_Halves", "TCGA_GSE44001_GSE151666", "Internal_Consistency", module,
                   sprintf("UniqueHGNC=%d", n_unique_genes), 303, TCGA_matched_genes, "TCGA_SplitHalf_rho", TCGA_split_half,
                   NA, NA, NA, "GSE44001_SplitHalf_rho", GSE44001_split_half, sprintf("GSE151666=%.3f", GSE151666_split_half))],
  s6_pm[, tidy_row("RandomGene_Cox_Nulls", family, cohort, "MatchedSize_B1000_MC1", module, paste0("k=", n_genes_matched),
                   1000, suppressWarnings(as.numeric(fifelse(grepl("^[0-9]+$", as.character(n_genes_matched)), as.character(n_genes_matched), NA_character_))),
                   "Observed_Cox_z", obs_z, null_p025, null_p975, perm_p_mc_plus1,
                   "BH_FDR_Family", fdr_prespecified_family,
                   sprintf("CI cols = 1000 random-gene reference quantiles (not patient CI); k=%s; null_med=%.2f; joint9 q=%.3f",
                           as.character(n_genes_matched), null_median_z, fdr_joint9_sensitivity))],
  s6_mc[, tidy_row("Matched_Myeloid_Clinical", "FixedA_1000Sets", "TCGA-CESC", benchmark, "Index_D", "D*_star",
                   n_sets, 1000, "Obs_nonCR_AUC", obs_AUC, NA, NA, frac_AUC_ge_obs, "Ctrl_Med_AUC", median_ctrl_AUC,
                   sprintf("med_rho(D*,D)=%.4f; OS>=obs=%.3f; PFI>=obs=%.3f", median_rho_Dstar_D, frac_OS_z_ge_obs, frac_PFI_z_ge_obs))],
  s6_pl[, tidy_row("Deconv_37Outputs", algorithm, "TCGA-CESC_n302", deconv_feature, "Mtx_Mac", "K_and_1000_NN20",
                   n, 1000, "Spearman_rho_M", rho_Mtx_Mac, nn1000_q025_rho, nn1000_q975_rho, p_Mtx_Mac,
                   "NN20_MC1_Lower_P", nn1000_mc_plus1_lower_p,
                   sprintf("CI cols = NN20 reference quantiles; rho_K=%+.3f; NN_hi=%.1f%%; q37_1s=%.4f; q37_2s=%.4f; q4_1s=%s; q4_2s=%s; M41_hi=%.1f%%",
                           rho_Mac_Marker, 100*nn1000_frac_higher_than_M, nn1000_q37_onesided_BH, nn1000_q37_twosided_BH,
                           ifelse(is.na(nn1000_q4_M2family_onesided_BH), "NA", sprintf("%.4f", nn1000_q4_M2family_onesided_BH)),
                           ifelse(is.na(nn1000_q4_M2family_twosided_BH), "NA", sprintf("%.4f", nn1000_q4_M2family_twosided_BH)),
                           100*rematched_M41_nn1000_frac_higher_than_M41))],
  s6_mb[, tidy_row("Paired_M1_M2_Boot3k", "B3000_Paired", "TCGA-CESC_n302", contrast, algorithm, "M_vs_K",
                   302, bootstrap_replicates, "Spearman_Contrast", estimate, boot_ci_low, boot_ci_high, NA, "None", NA, "3,000 paired patient bootstrap")],
  s6_pn[, tidy_row("PanImmune_AFree_n298", "Unified_298fit", "TCGA-CESC_n298", pan_immune_axis, "M_given_K", "1000_NN20",
                   n, 1000, "Spearman_rho_M_given_K", rho_M_given_K_298fit, nn1000_q025, nn1000_q975, nn1000_p_plus1_onesided_ge,
                   "BH_q8_OneSided_NN20", nn1000_q8_onesided_BH,
                   sprintf("CI cols = NN20 reference quantiles; NN20 2s q8=%.4f; Unif 1s q8=%.4f (2s=%.4f); RankPartial 1s q8=%.4f (2s=%.4f); 302fit=%.4f; M41_298fit=%.4f (NN P+1=%.3f)",
                           nn1000_q8_twosided_BH, unif1000_q8_onesided_BH, unif1000_q8_twosided_BH,
                           rank_partial_nn1000_q8_BH, rank_partial_nn1000_q8_twosided_BH,
                           rho_M_given_K_302fit, rho_M41_NoInflam5_298fit, rematched_M41_nn1000_p_plus1_ge))],
  s6_m41[, tidy_row("Fixed5_M_minus_M41_Boot3k", "B3000_Paired_n298", "TCGA-CESC_n298", pan_axis, "M46_minus_M41", "NoInflam5_K_Refit",
                    n, bootstrap_replicates, "Delta_Spearman_rho", diff_M_minus_M41, ci_low, ci_high, NA, "None", NA,
                    "Paired patient bootstrap attenuation after removing CCL3,CXCL2,OSM,AQP9,NLRP3 (K re-fit inside resample)")],
  s6_m45[, tidy_row("True_M45_M44_Rematched_Myeloid", "NN20_1000_Rematched", "TCGA-CESC", "M2_and_PanImmune_Check", module,
                    fifelse(nzchar(dropped_genes), paste0("Drop:", dropped_genes), "Full46"), n_genes, 1000, "QUANTISEQ_M2_pct_gt",
                    QUANTISEQ_M2_pct_gt, NA, NA, NA, "IL8_NN20_1sided_q8", IL8_NN20_1sided_q8,
                    sprintf("CIB=%.1f%%; ABS=%.1f%%; XCELL=%.1f%%; GRANS_q8=%.3f; Neut_q8=%.3f",
                            CIBERSORT_M2_pct_gt, CIBERSORT_ABS_M2_pct_gt, XCELL_M2_pct_gt, GRANS_NN20_1sided_q8, Neutrophils_NN20_1sided_q8))],
  s6_cl[, tidy_row("K_M2_3Level_Collinearity", "Proxy_Diagnostic", "TCGA-CESC", m2_feature, "K_vs_M2", "Gene_Set_Patient",
                   926, 302, "Gene926_Spearman", gene_level_926_spear, NA, NA, NA, "Set5000_Spearman", set_level_5000_spear,
                   sprintf("Patient-level 302 Spearman=%.4f", patient_level_302_spear))],
  fread(file.path(res_dir, "04_tcga_strict_matching_m2_grid.tsv"))[, tidy_row(
    "StrictMatching_M2_Grid", scheme, "TCGA-CESC_n302", rule, "M2_4Algorithms_pct_gt",
    sprintf("med_rho_K=%.4f", median_rho_K), n_sets, n_sets, "QUANTISEQ_pct_gt", QUANTISEQ_pct_gt,
    NA, NA, NA, "XCELL_pct_gt", XCELL_pct_gt,
    sprintf("CIBERSORT_pct_gt=%.2f; CIBERSORT_ABS_pct_gt=%.2f", CIBERSORT_pct_gt, CIBERSORT_ABS_pct_gt))],
  fread(file.path(res_dir, "04_tcga_m2_comparator_diff_boot3000.tsv"))[, tidy_row(
    "M2_Comparator_Diff_Boot3000", scheme, "TCGA-CESC_n302", "Target_minus_CompMean", M2_output,
    sprintf("n_sets=%d", n_sets), n_patients, bootstrap_replicates, "Delta_Spearman_rho", diff_est,
    ci_low, ci_high, NA, "None", NA, "3,000 paired patient bootstrap resamples (seed 20261224; fixed comparator set)")],
  s6_ex[, tidy_row("Exhaustive_C46_5_Deletions", fit_population, "TCGA-CESC_n298", pan_axis, "M41_NoInflam5",
                   "All_1370754_5Gene_Drops", total_combos, n_le_M41, "Exact_Freq_le_M41", exact_freq, NA, NA, NA_real_,
                   "Joint_All3_Count", n_joint_all3,
                   sprintf("Descriptive post-hoc frequency (p_nominal=NA); rho_M41=%.6f; joint_combos=%s", rho_M41, joint_combo_list))],
  s6_dp[, tidy_row("TCGA_Disposition_Audit", group_type, "TCGA-CESC_n302", group, "mTOR_Mtx_Div", sprintf("StgIII_IV=%.1f%%", pct_stage_III_IV),
                   n_total, OS_events, "Mean_D", mean_mTOR_Mtx_Div, NA, NA, NA, "n_resp_eval", n_resp_evaluable,
                   sprintf("PFI_ev=%d; nonCR=%d; chemo_rec=%d", PFI_events, n_nonCR, n_chemo_recorded))],
  s6_15[, tidy_row("GSE151666_FIGO_Stage", "External_Bulk", "GSE151666_n68", "FIGO_Spearman", module, "10Mod_BH", n, n, "Spearman_rho", spearman_rho, NA, NA, p, "BH_FDR_10", fdr, "Pre-CCRT bulk RNA-seq")],
  s6_16[, tidy_row("GSE168009_Pilot_CCRT", "Exact_126_Perm", "GSE168009_n9", "NDB_minus_DCB", module, "5DCB_4NDB", n_DCB+n_NDB, n_NDB, "Mean_Z_Diff", diff_NDB_minus_DCB, NA, NA, exact_perm_p, "Exact_Wilcox_P", wilcox_p, "Underpowered pilot")],
  s6_cp[, tidy_row("Platform_Gene_Coverage", "Coverage_Audit", "All_Cohorts", "Matched_HGNC", module, sprintf("MissTCGA:%s", missing_in_TCGA_after_PKM2), unique_HGNC_genes, TCGA_CESC_HiSeqV2, "TCGA_Matched", TCGA_CESC_HiSeqV2, NA, NA, NA, "GSE44001_Matched", GSE44001_DASL, sprintf("sc19=%d; sc29=%d; GeoMx=%d; GSE151=%d; GSE168=%d", GSE197461_scRNA, GSE297041_scRNA, GSE316098_GeoMx, GSE151666_RNAseq, GSE168009_RNAseq))],
  s6_dg[, tidy_row("DGIdb_Drug_Interactions", clinical_regulatory_status, "DGIdb_Curated", comp, gene, drug, 1, as.integer(approved), "Raw_DGIdb_AnyIndication_Flag", as.numeric(approved), NA, NA, NA, "None", NA, paste0("Type=", types, "; raw DGIdb any-indication flag, NOT CESC approval"))]
))
fwrite(sanitize_csv_dt(af6), file.path(add_dir, "Additional_file_6_Clinical_Models_Reliability_and_Nulls.csv"), na = "NA")

# ==============================================================================
# Build Deterministic Self-Verifying Standalone Additional_file_7_Reproducible_Code_Archive.zip
# Includes run_all_R10.sh, README_REPRODUCIBILITY.md, verify_package_integrity_R10.py,
# scripts/00..07, ref_data/ (including frozen_p2_assets/), & SHA256_MANIFEST_AF7.txt!
# ==============================================================================
zip_target <- file.path(add_dir, "Additional_file_7_Reproducible_Code_Archive.zip")
py_zip_lines <- c(
  "import hashlib, os, sys, zipfile",
  "root, dst = sys.argv[1], sys.argv[2]",
  "FIXED_DT = (2026, 12, 22, 0, 0, 0)",
  "entries = []",
  "for f in ('run_all_R10.sh', 'README_REPRODUCIBILITY.md', 'verify_package_integrity_R10.py'):",
  "    p = os.path.join(root, f)",
  "    if os.path.isfile(p):",
  "        entries.append((p, f))",
  "for d in ('scripts', 'ref_data'):",
  "    dp = os.path.join(root, d)",
  "    if os.path.isdir(dp):",
  "        for dirpath, dirnames, filenames in os.walk(dp):",
  "            dirnames[:] = sorted(x for x in dirnames if x != '__pycache__' and not x.startswith('.'))",
  "            for f in sorted(filenames):",
  "                if f.startswith('._') or f == '.DS_Store' or f.endswith('.pyc') or f.startswith('08') or f.startswith('09'):",
  "                    continue",
  "                fp = os.path.join(dirpath, f)",
  "                if os.path.isfile(fp):",
  "                    arc = os.path.relpath(fp, root).replace(os.sep, '/')",
  "                    entries.append((fp, arc))",
  "lines = []",
  "with zipfile.ZipFile(dst, 'w', zipfile.ZIP_DEFLATED) as zf:",
  "    for src, arc in entries:",
  "        with open(src, 'rb') as fh:",
  "            raw = fh.read()",
  "        lines.append(f'{hashlib.sha256(raw).hexdigest()}  {arc}')",
  "        zi = zipfile.ZipInfo(arc, date_time=FIXED_DT)",
  "        zi.compress_type = zipfile.ZIP_DEFLATED",
  "        zi.external_attr = 0o755 << 16 if arc.endswith('.sh') else 0o644 << 16",
  "        zf.writestr(zi, raw)",
  "    zi_m = zipfile.ZipInfo('SHA256_MANIFEST_AF7.txt', date_time=FIXED_DT)",
  "    zi_m.compress_type = zipfile.ZIP_DEFLATED",
  "    zi_m.external_attr = 0o644 << 16",
  "    zf.writestr(zi_m, '\\n'.join(lines) + '\\n')",
  "print(f'AF7 entries: {len(entries)} + SHA256_MANIFEST_AF7.txt')"
)
tmp_py <- tempfile(fileext = ".py")
writeLines(py_zip_lines, tmp_py)
rc_zip <- system2("python3", c(shQuote(tmp_py), shQuote(proj_root), shQuote(zip_target)))
unlink(tmp_py)
stopifnot(rc_zip == 0L, file.exists(zip_target))

for (fn in sort(list.files(add_dir, pattern = "^[^.].*\\.csv$", full.names = TRUE))) {
  dt_chk <- fread(fn, na.strings = character())
  empty_frac <- mean(dt_chk == "")
  cat(sprintf("Supplement %-60s | rows=%4d | cols=%2d | blank_cell_frac=%.2f%%\n",
              basename(fn), nrow(dt_chk), ncol(dt_chk), 100 * empty_frac))
  stopifnot(empty_frac == 0)
}
print_runtime_footer("06_build_human_genomics_submission_R10.R")

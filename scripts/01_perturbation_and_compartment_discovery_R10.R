#!/usr/bin/env Rscript
# Derive perturbation gene sets and evaluate enrichment across ortholog backgrounds.
# Compare epithelial and myeloid expression in the two discovery cohorts.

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
P <- get_r6_paths()
capture_r_environment(file.path(P$res_dir, "00_software_environment_R7.tsv"))

# ==========================================================
# 1. Load GSE235046 Candidate Universe, Ortholog Table, Five-Contrast Table, & Raw Counts
# ==========================================================
cu     <- fread(file.path(P$r1, "tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz"))
cgs    <- fread(file.path(P$r1, "data/frozen_inputs/gse235046_core_gene_sets__mitoxyperilysis_core_gene_sets_long.tsv"))
des    <- fread(file.path(P$r1, "data/frozen_inputs/gse235046_sample_design__GSE235046_sample_design.csv"))
cnt235 <- fread(file.path(P$r1, "data/frozen_inputs/gse235046_raw_counts__GSE235046_Count_table.txt.gz"))
orth   <- fread(P$orth_path)
five   <- fread(P$five_path)

raw_mat_235 <- as.matrix(cnt235[, des$sample, with = FALSE])
is_frac_235 <- any(abs(raw_mat_235 - round(raw_mat_235)) > 1e-8)

orth_clean <- orth[nzchar(human_symbol) & !is.na(human_symbol)]
orth_human_11974 <- sort(unique(orth_clean$human_symbol))
orth_mouse_11889 <- sort(unique(orth_clean[nzchar(mouse_symbol), mouse_symbol]))
orth_bm25_10748  <- sort(unique(orth_clean[baseMean_dual_vs_media >= 25, human_symbol]))
mult_mouse_all   <- orth_clean[, .N, by = mouse_symbol][N > 1, mouse_symbol]
orth_no1toM_10661 <- sort(unique(orth_clean[baseMean_dual_vs_media >= 25 & !(mouse_symbol %in% mult_mouse_all), human_symbol]))
cand_human_1257  <- sort(unique(cu[nzchar(human_symbol), human_symbol]))

# True single-table foregrounds derived directly from five-contrast DESeq2 columns (matching biology4.R lines 23-28)
five_dt <- copy(five)
five_dt[, d := sign(log2FC_dual_vs_lps)]
gate_all <- five_dt[
  baseMean_dual_vs_lps >= 25 &
  padj_dual_vs_lps <= 0.05 & padj_dual_vs_media <= 0.05 &
  padj_dual_vs_cs <= 0.05 & padj_torin_vs_dual <= 0.05 &
  abs(log2FC_dual_vs_lps) >= 0.5 & d * log2FC_dual_vs_media > 0 &
  d * log2FC_dual_vs_cs >= 0.5 & d * log2FC_torin_vs_dual <= -0.5
]
gate_all[, ab := padj_lps_cs_interaction <= 0.05 & d * log2FC_lps_cs_interaction > 0]
stopifnot(setequal(gate_all$mouse_symbol, cu$mouse_symbol),
          setequal(gate_all[ab == TRUE, mouse_symbol], cu[tier_rank <= 2, mouse_symbol]))
gate_up_m <- gate_all[ab == TRUE & d > 0, mouse_symbol]
gate_dn_m <- gate_all[ab == TRUE & d < 0, mouse_symbol]

strict_1to1 <- function(x) x[!duplicated(mouse_symbol) & !duplicated(mouse_symbol, fromLast = TRUE) &
                             !duplicated(human_symbol) & !duplicated(human_symbol, fromLast = TRUE)]
orth_pairs <- unique(orth_clean[, .(mouse_symbol, human_symbol)])
cu_mapped  <- cu[nzchar(human_symbol) & !is.na(human_symbol)]
obs_pairs  <- unique(rbind(orth_pairs, cu_mapped[, .(mouse_symbol, human_symbol)]))

bm25_mouse  <- five_dt[baseMean_dual_vs_lps >= 25, mouse_symbol]
all5p_cols  <- grep("^padj_", names(five_dt), value = TRUE)
all5p_mouse <- five_dt[baseMean_dual_vs_lps >= 25 & complete.cases(five_dt[, ..all5p_cols]), mouse_symbol]

E25   <- orth_pairs[mouse_symbol %in% bm25_mouse]
E1    <- strict_1to1(orth_pairs)[mouse_symbol %in% bm25_mouse]
J1    <- strict_1to1(obs_pairs)[mouse_symbol %in% bm25_mouse]
J1_5p <- J1[mouse_symbol %in% all5p_mouse]

# Conflict symbols per single-table map
cf_E25 <- intersect(unique(E25[mouse_symbol %in% gate_up_m, human_symbol]), unique(E25[mouse_symbol %in% gate_dn_m, human_symbol]))
cf_E1  <- intersect(unique(E1[mouse_symbol %in% gate_up_m, human_symbol]),  unique(E1[mouse_symbol %in% gate_dn_m, human_symbol]))
cf_J1  <- intersect(unique(J1_5p[mouse_symbol %in% gate_up_m, human_symbol]), unique(J1_5p[mouse_symbol %in% gate_dn_m, human_symbol]))

# Explicit ZNF850 exclusion matches biology4.R lines 97 & 99 (ZNF850 is unambiguous Zfp760 in E25/E1 alone,
# but conflicts across Zfp760/Zfp229 down vs Zfp52 up in the candidate union).
bg_10747  <- setdiff(unique(E25$human_symbol), union(cf_E25, "ZNF850"))
st_E25_up <- setdiff(unique(E25[mouse_symbol %in% gate_up_m, human_symbol]), union(cf_E25, "ZNF850"))
st_E25_dn <- setdiff(unique(E25[mouse_symbol %in% gate_dn_m, human_symbol]), union(cf_E25, "ZNF850"))

bg_10660 <- setdiff(unique(E1$human_symbol), union(cf_E1, "ZNF850"))
st_E1_up <- setdiff(unique(E1[mouse_symbol %in% gate_up_m, human_symbol]), union(cf_E1, "ZNF850"))
st_E1_dn <- setdiff(unique(E1[mouse_symbol %in% gate_dn_m, human_symbol]), union(cf_E1, "ZNF850"))

bg_10656 <- setdiff(unique(J1$human_symbol), intersect(unique(J1[mouse_symbol %in% gate_up_m, human_symbol]), unique(J1[mouse_symbol %in% gate_dn_m, human_symbol])))
bg_10654 <- setdiff(unique(J1_5p$human_symbol), cf_J1)
st_J1_up <- setdiff(unique(J1_5p[mouse_symbol %in% gate_up_m, human_symbol]), cf_J1)
st_J1_dn <- setdiff(unique(J1_5p[mouse_symbol %in% gate_dn_m, human_symbol]), cf_J1)

# Candidate-table Tier A/B (for exact frozen module discovery parity)
up_all <- cu[perturbation_tier %in% c("A_legacy_strict_all_five_effect_ge_1.5", "B_dual_torin_plus_interaction") &
             perturbation_direction == "induced_by_dual_reversed_by_torin" & nzchar(human_symbol)]
up_all <- up_all[order(log2FC_torin_vs_dual)][!duplicated(human_symbol)]
dn_all <- cu[perturbation_tier %in% c("A_legacy_strict_all_five_effect_ge_1.5", "B_dual_torin_plus_interaction") &
             perturbation_direction == "suppressed_by_dual_reversed_by_torin" & nzchar(human_symbol)]
dn_all <- dn_all[order(-log2FC_torin_vs_dual)][!duplicated(human_symbol)]
conflict_ab <- intersect(up_all$human_symbol, dn_all$human_symbol)
ab_union_1204 <- union(up_all$human_symbol, dn_all$human_symbol)
tierC_only_53 <- setdiff(cand_human_1257, ab_union_1204)

stopifnot(
  length(orth_human_11974) == 11974L,
  length(orth_mouse_11889) == 11889L,
  length(orth_bm25_10748) == 10748L,
  length(orth_no1toM_10661) == 10661L,
  length(cand_human_1257) == 1257L,
  nrow(up_all) == 553L,
  nrow(dn_all) == 652L,
  identical(conflict_ab, "ZNF850"),
  length(ab_union_1204) == 1204L,
  length(tierC_only_53) == 53L
)

map_diff <- merge(
  unique(cu[nzchar(human_symbol), .(human_symbol, mouse_in_candidate_table = mouse_symbol)]),
  unique(orth_clean[, .(human_symbol, mouse_in_ortholog_table = mouse_symbol)]),
  by = "human_symbol"
)[mouse_in_candidate_table != mouse_in_ortholog_table]
cbs_raw_reads <- sum(as.numeric(cnt235[geneSymbol == "Cbs", des$sample, with = FALSE]))
gm_biotype <- cnt235[geneSymbol == "Gm49368", bioType][1]

orth_diag <- data.table(
  diagnostic_item = c(
    "Raw_Count_Table_Total_Rows", "Raw_Count_Table_Unique_Mouse_Symbols", "Raw_Count_Table_Contains_Fractional_Counts",
    "Mouse_FiveContrast_Total_Rows", "Mouse_FiveContrast_BaseMean_ge_25",
    "Ortholog_Table_Unique_Human_Symbols", "Ortholog_Table_Unique_Mouse_Symbols",
    "Ortholog_Table_Rows_BaseMean_lt_25", "Ortholog_Unique_Human_BaseMean_ge_25",
    "Ortholog_Unique_Human_BaseMean_ge_25_NoConflict_SingleTable",
    "Ortholog_Unique_Human_BaseMean_ge_25_No1toManyMouse",
    "Ortholog_Unique_Human_BaseMean_ge_25_No1toManyMouse_NoConflict",
    "ObservedUnion_Unique_All5PadjFinite",
    "Candidate_Universe_Unique_Human_TierABC", "TierAB_UP_Unique_Human", "TierAB_DOWN_Unique_Human",
    "TierAB_Unique_Union_Human", "TierAB_Directional_Conflict_Human_Symbol",
    "TierC_Only_Unique_Human", "Candidate_vs_Ortholog_Mouse_Pair_Differences",
    "Cbs_Raw_Total_Reads_Across_15_Samples", "Gm49368_Ensembl_BioType"
  ),
  value = c(
    as.character(nrow(cnt235)), as.character(uniqueN(cnt235$geneSymbol)), as.character(is_frac_235),
    as.character(nrow(five)), as.character(nrow(five[baseMean_dual_vs_media >= 25])),
    as.character(length(orth_human_11974)), as.character(length(orth_mouse_11889)),
    as.character(nrow(orth_clean[baseMean_dual_vs_media < 25])), as.character(length(orth_bm25_10748)),
    as.character(length(bg_10747)),
    as.character(length(orth_no1toM_10661)), as.character(length(bg_10660)),
    as.character(length(bg_10654)),
    as.character(length(cand_human_1257)), as.character(nrow(up_all)), as.character(nrow(dn_all)),
    as.character(length(ab_union_1204)), paste0(conflict_ab, " (Zfp760/Zfp229 down vs Zfp52 up)"),
    as.character(length(tierC_only_53)),
    paste0(nrow(map_diff), " (", paste(unique(map_diff$human_symbol), collapse = ","), ")"),
    paste0(cbs_raw_reads, " reads (excluded by low-expression filtering prior to 11,974 table)"),
    as.character(gm_biotype)
  )
)
fwrite(orth_diag, file.path(P$res_dir, "01_gse235046_ortholog_and_mapping_diagnostics.tsv"), sep = "\t")

Mtx_Strict_Up54   <- unique(cgs[set_name == "strict_core_full_up", gene])
Mtx_Strict_NonISR <- unique(cgs[set_name == "strict_core_nonISR_up", gene])
Mtx_Strict_ISR14  <- setdiff(Mtx_Strict_Up54, Mtx_Strict_NonISR)
Mtx_Strict_Down43 <- unique(cgs[set_name == "strict_core_full_down", gene])

# ==========================================================
# 2. Multi-Background Hypergeometric Enrichment (Both R3 Intersected & R4 True Single-Table Universes!)
# ==========================================================
path_panels <- list(
  mTORC1_NutrientSensing  = c("MTOR","RPTOR","RICTOR","MLST8","RHEB","RRAGA","RRAGB","RRAGC","RRAGD","FLCN","FNIP1","FNIP2","TSC1","TSC2","AKT1","AKT2","RPS6KB1","EIF4EBP1","LAMTOR1","LAMTOR2","LAMTOR3","LAMTOR4","LAMTOR5","SESN2","CASTOR1","DDIT4","DEPTOR"),
  AA_1C_Glutathione_ISR   = c("ATF4","ATF5","DDIT3","TRIB3","ASNS","CHAC1","SLC7A5","SLC3A2","SLC7A11","SLC7A1","SLC38A2","SLC6A9","SLC1A4","SLC1A5","PHGDH","PSAT1","PSPH","SHMT2","MTHFD2","CTH","CBS","ALDH18A1","GCLM","GCLC","HERPUD1"),
  Mito_Lysosome_Perox     = c("HSPA9","LONP1","HSPD1","COX6A2","SLC25A33","MCU","MTFR1","RDH13","SQSTM1","OPTN","ATP6V1H","ATP6V1F","ARL8B","VAC14","CTSZ","MREG","NFE2L1","PTGS2","TXNRD1","SOAT2","ABHD5"),
  Innate_Inflammasome_Ion = c("NLRP3","CCL3","CXCL2","AQP9","GPR68","HVCN1","TRPV2","OSM","MALT1","RELB","DAPK1","SERPINB9","TNFRSF9","PYCARD","MERTK"),
  CellCycle_Mitosis_DDR   = c("CDK1","CDK2","CCNB1","CCNA2","MKI67","TOP2A","BIRC5","PCNA","BRCA1","BRCA2","RAD51","NUF2","PLK1","AURKA","AURKB","CENPE","ASPM","NEK2","KIFC1","SGO2","RBBP8","RECQL4"),
  ECM_CAF_TGFb_Wnt        = c("TGFB1","TGFB2","TGFB3","DKK2","PRRX1","HAS2","CEMIP","PXDN","OLFML2B","PDGFC","CCN1","COL1A1","FAP","MMP2","MMP9","VSIR")
)

eval_enrichment_bg <- function(bg_u, fg_u, fg_d, bg_name) {
  fu <- intersect(fg_u, bg_u); fd <- intersect(fg_d, bg_u)
  dt <- rbindlist(lapply(names(path_panels), function(pnm) {
    gs_cur <- unique(path_panels[[pnm]])
    gs_bg  <- intersect(gs_cur, bg_u)
    miss_g <- setdiff(gs_cur, bg_u)
    ku <- sum(gs_bg %in% fu); kd <- sum(gs_bg %in% fd)
    pu <- phyper(ku - 1, length(fu), length(bg_u) - length(fu), length(gs_bg), lower.tail = FALSE)
    pd <- phyper(kd - 1, length(fd), length(bg_u) - length(fd), length(gs_bg), lower.tail = FALSE)
    data.table(
      background_scheme = bg_name, N_background = length(bg_u),
      n_foreground_Up = length(fu), n_foreground_Down = length(fd),
      pathway = pnm, panel_curated_total = length(gs_cur), panel_in_background = length(gs_bg),
      excluded_from_background = ifelse(length(miss_g) == 0, "None", paste(miss_g, collapse = ",")),
      n_TierAB_Up = ku, pct_Up_of_bg_panel = round(100 * ku / length(gs_bg), 1), hyper_p_Up = pu,
      genes_Up = paste(intersect(gs_bg, fu), collapse = ", "),
      n_TierAB_Down = kd, pct_Down_of_bg_panel = round(100 * kd / length(gs_bg), 1), hyper_p_Down = pd,
      genes_Down = paste(intersect(gs_bg, fd), collapse = ", ")
    )
  }))
  dt[, `:=`(fdr_Up_6panel = p.adjust(hyper_p_Up, "BH"), fdr_Down_6panel = p.adjust(hyper_p_Down, "BH"))]
  j12 <- p.adjust(c(dt$hyper_p_Up, dt$hyper_p_Down), "BH")
  dt[, `:=`(fdr_Up_12joint = j12[1:6], fdr_Down_12joint = j12[7:12])]
  dt
}

up_noconf <- setdiff(up_all$human_symbol, conflict_ab)
dn_noconf <- setdiff(dn_all$human_symbol, conflict_ab)

st_E25_raw_up <- setdiff(unique(E25[mouse_symbol %in% gate_up_m, human_symbol]), cf_E25)
st_E25_raw_dn <- setdiff(unique(E25[mouse_symbol %in% gate_dn_m, human_symbol]), cf_E25)
bg_10748_st   <- setdiff(unique(E25$human_symbol), cf_E25)
st_E1_raw_up  <- setdiff(unique(E1[mouse_symbol %in% gate_up_m, human_symbol]), cf_E1)
st_E1_raw_dn  <- setdiff(unique(E1[mouse_symbol %in% gate_dn_m, human_symbol]), cf_E1)
bg_10661_st   <- setdiff(unique(E1$human_symbol), cf_E1)
orth_all_up   <- setdiff(unique(orth_clean[mouse_symbol %in% gate_up_m, human_symbol]),
                         intersect(unique(orth_clean[mouse_symbol %in% gate_up_m, human_symbol]),
                                   unique(orth_clean[mouse_symbol %in% gate_dn_m, human_symbol])))
orth_all_dn   <- setdiff(unique(orth_clean[mouse_symbol %in% gate_dn_m, human_symbol]),
                         intersect(unique(orth_clean[mouse_symbol %in% gate_up_m, human_symbol]),
                                   unique(orth_clean[mouse_symbol %in% gate_dn_m, human_symbol])))
bg_11974_st   <- setdiff(unique(orth_clean$human_symbol),
                         intersect(unique(orth_clean[mouse_symbol %in% gate_up_m, human_symbol]),
                                   unique(orth_clean[mouse_symbol %in% gate_dn_m, human_symbol])))

multibg_dt <- rbindlist(list(
  eval_enrichment_bg(orth_human_11974,  up_all$human_symbol, dn_all$human_symbol, "LegacyCandidateFG_AllMapped_11974"),
  eval_enrichment_bg(bg_11974_st,       orth_all_up,         orth_all_dn,         "SingleTable_AllMapped_11974"),
  eval_enrichment_bg(bg_10748_st,       st_E25_raw_up,       st_E25_raw_dn,       "SingleTable_BaseMeanGe25_10748"),
  eval_enrichment_bg(bg_10747,          st_E25_up,           st_E25_dn,           "SingleTable_BaseMeanGe25_NoZNF850_10747"),
  eval_enrichment_bg(bg_10661_st,       st_E1_raw_up,        st_E1_raw_dn,        "SingleTable_BaseMeanGe25_No1toMany_10661"),
  eval_enrichment_bg(bg_10660,          st_E1_up,            st_E1_dn,            "SingleTable_BaseMeanGe25_No1toMany_NoZNF850_10660"),
  eval_enrichment_bg(bg_10654,          st_J1_up,            st_J1_dn,            "SingleTable_ObservedUnion_Unique_All5Padj_10654"),
  eval_enrichment_bg(orth_bm25_10748,   up_noconf,           dn_noconf,           "R3_Intersected_BaseMeanGe25_NoConflict_10748"),
  eval_enrichment_bg(orth_no1toM_10661, up_noconf,           dn_noconf,           "R3_Intersected_BaseMeanGe25_No1toManyMouse_10661"),
  eval_enrichment_bg(cand_human_1257,   up_all$human_symbol, dn_all$human_symbol, "Conditional_CandidateABC_1257")
))
mapping_note_map <- c(
  LegacyCandidateFG_AllMapped_11974                 = "Legacy candidate FG (%d/%d) inside 11,974 ortholog table",
  SingleTable_AllMapped_11974                       = "Five-contrast single-table FG (%d/%d) inside 11,974 ortholog table",
  SingleTable_BaseMeanGe25_10748                    = "Five-contrast single-table FG (%d/%d), baseMean>=25 orthologs",
  SingleTable_BaseMeanGe25_NoZNF850_10747           = "Single-table baseMean>=25; cross-table ZNF850 conflict excluded",
  SingleTable_BaseMeanGe25_No1toMany_10661          = "Single-table baseMean>=25, strict 1:1 ortholog pairs",
  SingleTable_BaseMeanGe25_No1toMany_NoZNF850_10660 = "Single-table baseMean>=25, strict 1:1; cross-table ZNF850 excluded",
  SingleTable_ObservedUnion_Unique_All5Padj_10654   = "Five-contrast FG (%d/%d) across two-table observed-pair 1:1 union, baseMean>=25, all 5 finite padj",
  R3_Intersected_BaseMeanGe25_NoConflict_10748      = "Legacy R3 intersected FG (%d/%d) with baseMean>=25 ortholog BG",
  R3_Intersected_BaseMeanGe25_No1toManyMouse_10661  = "Legacy R3 intersected FG with strict 1:1 baseMean>=25 ortholog BG",
  Conditional_CandidateABC_1257                     = "Conditional enrichment within 1,257-gene Tier A+B+C pool (NOT genome-wide)"
)
multibg_dt[, `:=`(
  universe_class = fifelse(background_scheme == "Conditional_CandidateABC_1257", "Conditional_CandidatePool_1257", "Unconditional_GenomeWide"),
  mapping_rule_note = mapply(
    function(fmt, up, dn) if (grepl("%d", fmt, fixed = TRUE)) sprintf(fmt, up, dn) else fmt,
    unname(mapping_note_map[background_scheme]), n_foreground_Up, n_foreground_Down,
    USE.NAMES = FALSE
  )
)]
stopifnot(!anyNA(multibg_dt$mapping_rule_note))
fwrite(multibg_dt, file.path(P$res_dir, "01_gse235046_multibackground_enrichment.tsv"), sep = "\t")

w_11974 <- multibg_dt[background_scheme == "LegacyCandidateFG_AllMapped_11974"]
w_11974_st <- multibg_dt[background_scheme == "SingleTable_AllMapped_11974",
                         .(pathway, fdr_Up_st11974_12joint = fdr_Up_12joint, fdr_Down_st11974_12joint = fdr_Down_12joint)]
w_10747 <- multibg_dt[background_scheme == "SingleTable_BaseMeanGe25_NoZNF850_10747",
                      .(pathway, fdr_Up_st10747_12joint = fdr_Up_12joint, fdr_Down_st10747_12joint = fdr_Down_12joint)]
w_10660 <- multibg_dt[background_scheme == "SingleTable_BaseMeanGe25_No1toMany_NoZNF850_10660",
                      .(pathway, fdr_Up_st10660_12joint = fdr_Up_12joint, fdr_Down_st10660_12joint = fdr_Down_12joint)]
w_10654 <- multibg_dt[background_scheme == "SingleTable_ObservedUnion_Unique_All5Padj_10654",
                      .(pathway, fdr_Up_st10654_12joint = fdr_Up_12joint, fdr_Down_st10654_12joint = fdr_Down_12joint)]
w_1257  <- multibg_dt[background_scheme == "Conditional_CandidateABC_1257",
                      .(pathway, panel_in_candidate1257 = panel_in_background,
                        pct_Up_of_candidate_panel = pct_Up_of_bg_panel,
                        fdr_Up_candidate1257_6panel = fdr_Up_6panel, fdr_Up_candidate1257_12joint = fdr_Up_12joint,
                        pct_Down_of_candidate_panel = pct_Down_of_bg_panel,
                        fdr_Down_candidate1257_6panel = fdr_Down_6panel, fdr_Down_candidate1257_12joint = fdr_Down_12joint)]
path_decomp <- Reduce(function(a, b) merge(a, b, by = "pathway", sort = FALSE), list(w_11974, w_11974_st, w_10747, w_10660, w_10654, w_1257))
fwrite(path_decomp, file.path(P$res_dir, "01_gse235046_pathway_decomposition.tsv"), sep = "\t")

# ==========================================================
# 3. Outcome-Blind Baseline scRNA Discovery (538 Dual-Cohort & Standalone 550 GSE197461-Solo!)
# ==========================================================
g19  <- readRDS(file.path(P$r1, "immune_ecology/GSE197461_locked_axes_v1/preprocessing/GSE197461_patient_lineage_pseudobulk_singlet_counts.rds"))
m19  <- copy(g19$metadata)[n_cells >= 20]
e19  <- norm_logcpm(g19$counts[, m19$pseudobulk_id, drop = FALSE])

g29  <- readRDS(file.path(P$r1, "preprocessing/GSE297041/GSE297041_patient_time_lineage_pseudobulk_counts.rds"))
g29$metadata[, patient_id := as.character(patient_id)]
disc_pats29 <- c("324", "325", "327", "330", "332")
hold_pats29 <- c("322", "323", "326", "331")
m29d <- copy(g29$metadata)[n_cells >= 20 & timepoint == "pre_RT" & patient_id %in% disc_pats29]
e29d <- norm_logcpm(g29$counts[, m29d$pseudobulk_id, drop = FALSE])

pats19  <- intersect(m19[lineage == "myeloid"]$patient, m19[lineage == "epithelial"]$patient)
pats29d <- intersect(m29d[broad_lineage == "myeloid"]$patient_id, m29d[broad_lineage == "epithelial_tumor_candidate"]$patient_id)
my_p19  <- sapply(pats19,  function(p) m19[patient == p & lineage == "myeloid"]$pseudobulk_id[1])
ep_p19  <- sapply(pats19,  function(p) m19[patient == p & lineage == "epithelial"]$pseudobulk_id[1])
caf_p19 <- sapply(pats19,  function(p) m19[patient == p & lineage == "CAF"]$pseudobulk_id[1])
my_p29  <- sapply(pats29d, function(p) m29d[patient_id == p & broad_lineage == "myeloid"]$pseudobulk_id[1])
ep_p29  <- sapply(pats29d, function(p) m29d[patient_id == p & broad_lineage == "epithelial_tumor_candidate"]$pseudobulk_id[1])
caf_p29 <- sapply(pats29d, function(p) m29d[patient_id == p & broad_lineage == "CAF_candidate"]$pseudobulk_id[1])

# Full standalone 550-gene GSE197461-only screen table (exported to AF1!)
ug_19_550 <- intersect(up_all$human_symbol, rownames(e19))
solo550_dt <- rbindlist(lapply(ug_19_550, function(g) {
  d19 <- as.numeric(e19[g, my_p19] - e19[g, ep_p19])
  mc  <- mean(e19[g, my_p19]) - mean(e19[g, caf_p19])
  data.table(gene = g, in_GSE297041_dual538 = g %in% rownames(e29d),
             mean_Myel_GSE197461 = mean(e19[g, my_p19]), mean_Epi_GSE197461 = mean(e19[g, ep_p19]),
             mean_CAF_GSE197461 = mean(e19[g, caf_p19]), delta_Myel_minus_Epi_GSE197461 = mean(d19),
             n_pos_GSE197461 = sum(d19 > 0), my_vs_caf_19 = mc,
             passes_GSE197461_solo57 = (sum(d19 > 0) >= 7L & mean(d19) > 1 & mc > 0))
}))
solo550_dt <- merge(solo550_dt, up_all[, .(gene = human_symbol, mouse_symbol, perturbation_tier, log2FC_torin_vs_dual)], by = "gene")
fwrite(solo550_dt[order(-passes_GSE197461_solo57, gene)], file.path(P$res_dir, "01_gse197461_solo_550gene_discovery_screen.tsv"), sep = "\t")
solo57_from_550 <- sort(solo550_dt[passes_GSE197461_solo57 == TRUE, gene])

comp <- rbindlist(lapply(up_all$human_symbol, function(g) {
  if (!(g %in% rownames(e19)) || !(g %in% rownames(e29d))) return(NULL)
  d19 <- as.numeric(e19[g, my_p19] - e19[g, ep_p19])
  d29 <- as.numeric(e29d[g, my_p29] - e29d[g, ep_p29])
  p19 <- suppressWarnings(wilcox.test(as.numeric(e19[g, my_p19]), as.numeric(e19[g, ep_p19]), paired = TRUE)$p.value)
  data.table(
    gene = g,
    mean_Myel_GSE197461 = mean(e19[g, my_p19]), mean_Epi_GSE197461 = mean(e19[g, ep_p19]), mean_CAF_GSE197461 = mean(e19[g, caf_p19]),
    delta_Myel_minus_Epi_GSE197461 = mean(d19), n_pos_GSE197461 = sum(d19 > 0), n_neg_GSE197461 = sum(d19 < 0), wilcox_p_GSE197461 = p19,
    mean_Myel_GSE297041d = mean(e29d[g, my_p29]), mean_Epi_GSE297041d = mean(e29d[g, ep_p29]), mean_CAF_GSE297041d = mean(e29d[g, caf_p29]),
    delta_Myel_minus_Epi_GSE297041d = mean(d29), n_pos_GSE297041d = sum(d29 > 0), n_neg_GSE297041d = sum(d29 < 0),
    my_vs_caf_19 = mean(e19[g, my_p19]) - mean(e19[g, caf_p19]), ep_vs_caf_19 = mean(e19[g, ep_p19]) - mean(e19[g, caf_p19]),
    my_vs_caf_29 = mean(e29d[g, my_p29]) - mean(e29d[g, caf_p29]), ep_vs_caf_29 = mean(e29d[g, ep_p29]) - mean(e29d[g, caf_p29])
  )
}))
comp <- merge(comp, up_all[, .(gene = human_symbol, mouse_symbol, perturbation_tier, isr_reference_overlap,
                               interaction_supported, torin_direction_reversed,
                               log2FC_dual_vs_media, log2FC_dual_vs_lps, log2FC_dual_vs_cs,
                               log2FC_lps_cs_interaction, padj_lps_cs_interaction,
                               log2FC_torin_vs_dual, padj_torin_vs_dual)], by = "gene")
comp[, compartment_class := fifelse(
  n_pos_GSE197461 >= 7 & n_pos_GSE297041d == 5 & delta_Myel_minus_Epi_GSE197461 > 1 & delta_Myel_minus_Epi_GSE297041d > 1 & my_vs_caf_19 > 0 & my_vs_caf_29 > 0 & mean_Myel_GSE297041d > 2,
  "Mtx_Mac",
  fifelse(
    n_pos_GSE197461 <= 1 & n_pos_GSE297041d == 0 & delta_Myel_minus_Epi_GSE197461 < -1 & delta_Myel_minus_Epi_GSE297041d < -1 & ep_vs_caf_19 > 0 & ep_vs_caf_29 > 0 & mean_Epi_GSE297041d > 2,
    "Mtx_Epi", "Shared_or_Unassigned"
  )
)]
comp[, gse197461_only_myeloid_57 := n_pos_GSE197461 >= 7 & delta_Myel_minus_Epi_GSE197461 > 1 & my_vs_caf_19 > 0]
fwrite(comp, file.path(P$res_dir, "01_discovery_compartment_gene_table.tsv"), sep = "\t")

Mtx_Mac <- sort(comp[compartment_class == "Mtx_Mac", gene])
Mtx_Epi <- sort(comp[compartment_class == "Mtx_Epi", gene])
Mtx_Mac_GSE197461Only57 <- sort(comp[gse197461_only_myeloid_57 == TRUE, gene])
stopifnot(nrow(comp) == 538L, length(ug_19_550) == 550L, length(Mtx_Mac) == 46L, length(Mtx_Epi) == 31L,
          identical(Mtx_Mac_GSE197461Only57, solo57_from_550))

# ==========================================================
# 4. Complete Registry of All Core, Sub-Arm, Complex, & Disjoint Gene Sets
# ==========================================================
mTORC1_MetabCore <- c("HK2","PFKP","ALDOA","PKM","PKM2","LDHA","G6PD","FASN","ACACA","SCD","ACLY","HMGCR","ULK1","SREBF1")
mTOR_Glyco5      <- c("HK2","PFKP","ALDOA","PKM","PKM2","LDHA")
mTOR_Lipo8       <- c("G6PD","FASN","ACACA","SCD","ACLY","HMGCR","ULK1","SREBF1")
mTORC1_Machinery <- c("MTOR","RPTOR","MLST8","RHEB","RRAGA","RRAGC","FLCN","FNIP1","RPS6KB1","EIF4EBP1","LAMTOR1","LAMTOR2","LAMTOR3","LAMTOR4","LAMTOR5")
mTORC1_Spec      <- c("RPTOR","RPS6KB1","RPS6KB2","EIF4EBP1","AKT1S1")
mTORC2_Core      <- c("RICTOR","MAPKAP1","PRR5","PRR5L","SGK1","PRKCA")
Mitophagy_Core   <- c("PINK1","PRKN","BNIP3","BNIP3L","FUNDC1","OPTN","CALCOCO2","TAX1BP1","ATG5","ATG7","BECN1","MAP1LC3B")
Mac_Marker       <- c("CD68","CD163","MRC1","C1QA","C1QB","C1QC","CSF1R","FCGR3A","ITGAM","TREM2","APOE","SPP1","FCN1")
Epi_Marker       <- c("EPCAM","KRT5","KRT6A","KRT8","KRT18","KRT19","CDH1","MUC1")
CAF_Marker       <- c("COL1A1","COL1A2","COL3A1","FAP","PDPN","ACTA2","DCN","LUM")
Prolif_Core      <- c("MKI67","TOP2A","CDK1","CCNB1","BIRC5","PLK1","AURKA","AURKB","PCNA","MCM2","TYMS")
Hypoxia_NoOverlap <- c("VEGFA","SLC2A1","PGK1","CA9","ENO1","NDRG1","P4HA1","ADM","EGLN3","HILPDA")
MYC_NoOverlap    <- c("MYC","ODC1","NPM1","NCL","CDK4","PA2G4","APEX1","HSPD1","NOP56","SRM")
ROS_Antiox       <- c("NFE2L2","NQO1","HMOX1","GCLC","GCLM","TXNRD1","SRXN1","GPX4","SOD2","CAT")
amp3q_Proxy7     <- c("PIK3CA","PRKCI","ECT2","FXR1","SOX2","TP63","LAMP3")
amp3q_NoPIK3CA6  <- c("PRKCI","ECT2","FXR1","SOX2","TP63","LAMP3")
amp3q_Strict3q26_4 <- c("PRKCI","ECT2","FXR1","SOX2")
ISR11_NoOverlap  <- setdiff(Mtx_Strict_ISR14, union(mTORC1_MetabCore, Mtx_Mac))
ISR10_StrictDisjoint <- setdiff(Mtx_Strict_ISR14, Reduce(union, list(mTORC1_MetabCore, Mtx_Mac, Mtx_Epi)))

modules_list <- list(
  Mtx_Mac = Mtx_Mac, Mtx_Epi = Mtx_Epi, Mtx_Mac_GSE197461Only57 = Mtx_Mac_GSE197461Only57,
  mTORC1_MetabCore = mTORC1_MetabCore, mTOR_Glyco5 = mTOR_Glyco5, mTOR_Lipo8 = mTOR_Lipo8,
  mTORC1_Machinery = mTORC1_Machinery, mTORC1_Spec = mTORC1_Spec, mTORC2_Core = mTORC2_Core,
  Mtx_Strict_Up54 = Mtx_Strict_Up54, Mtx_Strict_NonISR = Mtx_Strict_NonISR, Mtx_Strict_ISR14 = Mtx_Strict_ISR14,
  ISR11_NoOverlap = ISR11_NoOverlap, ISR10_StrictDisjoint = ISR10_StrictDisjoint, Mtx_Strict_Down43 = Mtx_Strict_Down43,
  Mitophagy_Core = Mitophagy_Core, Mac_Marker = Mac_Marker, Epi_Marker = Epi_Marker, CAF_Marker = CAF_Marker,
  Prolif_Core = Prolif_Core, Hypoxia_NoOverlap = Hypoxia_NoOverlap, MYC_NoOverlap = MYC_NoOverlap,
  ROS_Antiox = ROS_Antiox, amp3q_Proxy7 = amp3q_Proxy7, amp3q_NoPIK3CA6 = amp3q_NoPIK3CA6,
  amp3q_Strict3q26_4 = amp3q_Strict3q26_4
)
saveRDS(modules_list, file.path(P$res_dir, "01_discovery_modules.rds"))

mod_role_map <- c(
  Mtx_Mac = "Primary_Myeloid_Perturbation_Module (46 unique HGNC)",
  Mtx_Epi = "Primary_Epithelial_Perturbation_Module (31 unique HGNC; 30 literal / 31 w/ CCDC109A in TCGA)",
  Mtx_Mac_GSE197461Only57 = "Discovery_Sensitivity_GSE197461_Solo550Screen (57 unique HGNC)",
  mTORC1_MetabCore = "Primary_Epithelial_mTORC1_Anabolic_Core (14 symbols -> 13 unique HGNC; PKM2 alias of PKM)",
  mTOR_Glyco5 = "SubArm_mTORC1_HIF1a_Glycolysis (6 symbols -> 5 unique HGNC; PKM2 alias of PKM)",
  mTOR_Lipo8 = "SubArm_mTORC1_SREBP1_Lipogenesis_Autophagy (8 unique HGNC)",
  mTORC1_Machinery = "Complex_Subunits_mTORC1_Ragulator (15 unique HGNC; 10 in TCGA)",
  mTORC1_Spec = "Exploratory_mTORC1_Specific_Subunits_Substrates (5 unique HGNC)",
  mTORC2_Core = "Exploratory_mTORC2_Specific_Subunits_Effectors (6 unique HGNC)",
  Mtx_Strict_Up54 = "Legacy_Unstratified_Perturbation_Up54",
  Mtx_Strict_NonISR = "Legacy_Unstratified_NonISR_Up40",
  Mtx_Strict_ISR14 = "Legacy_ISR14 (shares ATF5,MTHFD2,SLC1A4 with Mtx_Mac; ASNS with Mtx_Epi)",
  ISR11_NoOverlap = "Disjoint_ISR11 (zero overlap w/ A & M; shares ASNS with Mtx_Epi)",
  ISR10_StrictDisjoint = "Disjoint_ISR10 (zero overlap w/ A, M, & Mtx_Epi)",
  Mtx_Strict_Down43 = "Legacy_Unstratified_Perturbation_Down43",
  Mitophagy_Core = "Canonical_Mitophagy_Control",
  Mac_Marker = "Canonical_Macrophage_Lineage_Control (13 unique HGNC; includes M2 scavengers CD163/MRC1/C1Q)",
  Epi_Marker = "Canonical_Epithelial_Lineage_Control (8 unique HGNC)",
  CAF_Marker = "Canonical_CAF_Fibroblast_Lineage_Control (8 unique HGNC)",
  Prolif_Core = "Canonical_Mitotic_Proliferation_Control (11 unique HGNC)",
  Hypoxia_NoOverlap = "Competing_Hypoxia_ZeroOverlap (10 HGNC; 9 literal / 10 w/ C7orf68 [HILPDA] in TCGA)",
  MYC_NoOverlap = "Competing_MYC_ZeroOverlap (10 HGNC; zero overlap w/ A & M; shares MYC w/ Mtx_Epi)",
  ROS_Antiox = "Competing_ROS_Antioxidant (10 HGNC)",
  amp3q_Proxy7 = "Regional_3q_RNA_Proxy_7Gene (3q26-3q28 incl. PIK3CA, TP63 [3q28], LAMP3 [3q27.1])",
  amp3q_NoPIK3CA6 = "Regional_3q_RNA_Proxy_6Gene_NoPIK3CA (excludes PIK3CA; includes TP63, LAMP3)",
  amp3q_Strict3q26_4 = "Strict_3q26_Flanking_RNA_Proxy_4Gene (PRKCI, ECT2, FXR1, SOX2)"
)
mod_long <- rbindlist(lapply(names(modules_list), function(m) {
  data.table(module = m, role_and_overlap_note = mod_role_map[[m]], human_symbol = modules_list[[m]])
}))
mod_long <- merge(mod_long, comp[, .(human_symbol = gene, mouse_symbol, perturbation_tier,
                                     log2FC_dual_vs_media, log2FC_lps_cs_interaction, log2FC_torin_vs_dual,
                                     delta_Myel_minus_Epi_GSE197461, delta_Myel_minus_Epi_GSE297041d)],
                  by = "human_symbol", all.x = TRUE)
setcolorder(mod_long, c("module", "role_and_overlap_note", "human_symbol", "mouse_symbol", "perturbation_tier"))
fwrite(mod_long[order(module, human_symbol)], file.path(P$res_dir, "01_frozen_gene_modules.tsv"), sep = "\t")

# ==========================================================
# 5. GSE235046 BMDM 2x2 Factorial Modeling + Rictor/Sgk1/Itgam/Gm49368 + GEMIN4/MT-ATP6 Sensitivity
# ==========================================================
dt235 <- data.table(mouse_symbol = cnt235$geneSymbol, raw_mat_235)
dt235 <- dt235[nzchar(mouse_symbol), lapply(.SD, sum), by = mouse_symbol, .SDcols = des$sample]
m235  <- as.matrix(dt235[, -1, with = FALSE]); rownames(m235) <- dt235$mouse_symbol
lcpm235 <- norm_logcpm(m235)

map_h2m  <- cu[nzchar(human_symbol), .(human_symbol, mouse_symbol)][!duplicated(human_symbol)]
m2h_orth <- unique(orth_clean[nzchar(mouse_symbol), .(human_symbol, mouse_symbol)])[!duplicated(human_symbol)]
explicit_mouse_overrides <- c(ITGAM = "Itgam", PKM2 = "Pkm")
to_mouse_audited <- function(hvec, use_canonical_itgam = TRUE) {
  hvec <- unique(hvec)
  m1 <- map_h2m[match(hvec, human_symbol), mouse_symbol]
  miss <- is.na(m1)
  if (any(miss)) m1[miss] <- m2h_orth[match(hvec[miss], human_symbol), mouse_symbol]
  if (use_canonical_itgam) {
    ov_hit <- hvec %in% names(explicit_mouse_overrides)
    if (any(ov_hit)) m1[ov_hit] <- explicit_mouse_overrides[hvec[ov_hit]]
  }
  unique(intersect(m1[!is.na(m1)], rownames(lcpm235)))
}

eval_bmdm_names <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
                     "mTORC1_Machinery","mTORC1_Spec","mTORC2_Core","Mtx_Strict_Up54","Mtx_Strict_Down43",
                     "Mac_Marker","Prolif_Core")
mouse_mods <- lapply(modules_list[eval_bmdm_names], to_mouse_audited, use_canonical_itgam = TRUE)
mouse_mods$Mac_Marker_OrthGm49368 <- to_mouse_audited(modules_list$Mac_Marker, use_canonical_itgam = FALSE)
mouse_mods$Mac_Marker_NoITGAM12   <- setdiff(mouse_mods$Mac_Marker, c("Itgam", "Gm49368"))
mouse_mods$mTORC2_NoSgk1          <- setdiff(mouse_mods$mTORC2_Core, "Sgk1")
# TRUE strict-background intersection M45 (drops CXCL2) & M44 (drops CXCL2 + SERPINB9)
# Note: GEMIN4 and MT-ATP6 are background-only genes (empty intersection with Mtx_Mac 46).
M45_true <- sort(intersect(Mtx_Mac, bg_10660))
M44_true <- sort(intersect(Mtx_Mac, bg_10654))
stopifnot(
  length(intersect(Mtx_Mac, c("GEMIN4","MT-ATP6"))) == 0L,
  length(unique(M45_true)) == 45L,
  length(unique(M44_true)) == 44L,
  setequal(setdiff(Mtx_Mac, M45_true), "CXCL2"),
  setequal(setdiff(M45_true, M44_true), "SERPINB9"),
  length(to_mouse_audited(M45_true)) == 45L,
  length(to_mouse_audited(M44_true)) == 44L
)
mouse_mods$Mtx_Mac_45_NoCXCL2          <- to_mouse_audited(M45_true)
mouse_mods$Mtx_Mac_44_NoCXCL2_SERPINB9 <- to_mouse_audited(M44_true)

sc235 <- score_raw(lcpm235, mouse_mods)
sc235 <- merge(des[, .(sample, condition, replicate)], sc235, by.x = "sample", by.y = "sample_id")
sc235[, `:=`(Legacy_UpMinusDown = Mtx_Strict_Up54 - Mtx_Strict_Down43,
             MtxMac_minus_MacMarker = Mtx_Mac - Mac_Marker,
             gene_Sgk1 = as.numeric(lcpm235["Sgk1", sample]),
             gene_Rictor = as.numeric(lcpm235["Rictor", sample]))]
for (rg in c("Nlrp3","Aqp9","Mthfd2","Herpud1","Chac1","Asns","Psat1","Mcu","Cdk1","Tgfb3")) {
  sc235[[paste0("gene_", rg)]] <- as.numeric(lcpm235[rg, sc235$sample])
}
fwrite(sc235, file.path(P$res_dir, "01_gse235046_sample_scores.tsv"), sep = "\t")

fac_sub <- copy(sc235)[condition %in% c("Media", "LPS", "CS", "LPS_CS")]
fac_sub[, `:=`(LPS_num = as.integer(condition %in% c("LPS", "LPS_CS")),
               CS_num  = as.integer(condition %in% c("CS",  "LPS_CS")))]
fac_vars <- c("Mtx_Mac","Mtx_Mac_45_NoCXCL2","Mtx_Mac_44_NoCXCL2_SERPINB9","Mtx_Epi",
              "Mac_Marker","Mac_Marker_OrthGm49368","Mac_Marker_NoITGAM12",
              "MtxMac_minus_MacMarker","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
              "mTORC1_Spec","mTORC2_Core","mTORC2_NoSgk1","gene_Sgk1","gene_Rictor",
              "Mtx_Strict_Up54","Mtx_Strict_Down43","Prolif_Core")
post_sel_mods <- c("Mtx_Mac","Mtx_Mac_45_NoCXCL2","Mtx_Mac_44_NoCXCL2_SERPINB9","Mtx_Epi","MtxMac_minus_MacMarker","Mtx_Strict_Up54","Mtx_Strict_Down43")
primary_ext_mods <- c("Mac_Marker","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","mTORC1_Spec","mTORC2_Core","Prolif_Core")

fac_tests <- rbindlist(lapply(fac_vars, function(v) {
  fit <- summary(lm(as.formula(sprintf("%s ~ LPS_num * CS_num", v)), data = fac_sub))$coefficients
  dual_vals <- sc235[condition == "LPS_CS"][[v]]; torin_vals <- sc235[condition == "LPS_CS_Torin"][[v]]
  tt_torin <- t.test(torin_vals, dual_vals)
  n_mg <- if (v %in% names(mouse_mods)) length(mouse_mods[[v]]) else if (grepl("^gene_", v)) 1L else NA_integer_
  data.table(
    module = v, n_mouse_genes = n_mg,
    selection_status = fifelse(v %in% post_sel_mods, "PostSelection_Descriptive_In_GSE235046",
                        fifelse(v %in% primary_ext_mods, "External_Primary_Module", "External_Sensitivity_Variant")),
    n_factorial = nrow(fac_sub),
    mean_Media = mean(sc235[condition == "Media"][[v]]), mean_LPS = mean(sc235[condition == "LPS"][[v]]),
    mean_CS = mean(sc235[condition == "CS"][[v]]), mean_LPS_CS = mean(dual_vals), mean_Torin = mean(torin_vals),
    beta_LPS = fit["LPS_num", "Estimate"], p_LPS = fit["LPS_num", "Pr(>|t|)"],
    beta_CS = fit["CS_num", "Estimate"], p_CS = fit["CS_num", "Pr(>|t|)"],
    beta_LPSxCS_interaction = fit["LPS_num:CS_num", "Estimate"], se_LPSxCS_interaction = fit["LPS_num:CS_num", "Std. Error"],
    p_LPSxCS_nominal = fit["LPS_num:CS_num", "Pr(>|t|)"],
    delta_Torin_minus_Dual = mean(torin_vals) - mean(dual_vals), p_Torin_vs_Dual_nominal = tt_torin$p.value
  )
}))
fac_tests[selection_status == "External_Primary_Module", fdr_LPSxCS_external7 := p.adjust(p_LPSxCS_nominal, method = "BH")]
fwrite(fac_tests, file.path(P$res_dir, "01_gse235046_factorial_interaction_and_reversal.tsv"), sep = "\t")

# ==========================================================
# 6. Held-Out Longitudinal Sensitivity for GSE197461-Solo 57 & True M45/M44
# ==========================================================
m29h <- copy(g29$metadata)[n_cells >= 20 & patient_id %in% hold_pats29]
e29h <- norm_logcpm(g29$counts[, m29h$pseudobulk_id, drop = FALSE])
w29h <- dcast(m29h, patient_id + timepoint ~ broad_lineage, value.var = "pseudobulk_id")[!is.na(myeloid) & !is.na(epithelial_tumor_candidate)]
g45_sc <- intersect(M45_true, rownames(e29h))
g44_sc <- intersect(M44_true, rownames(e29h))
stopifnot(length(g45_sc) == 45L, length(g44_sc) == 44L)
w29h[, `:=`(
  A_epi  = colMeans(e29h[resolve_module_genes(rownames(e29h), mTORC1_MetabCore), epithelial_tumor_candidate, drop = FALSE]),
  M46_my = colMeans(e29h[intersect(Mtx_Mac, rownames(e29h)), myeloid, drop = FALSE]),
  M57_my = colMeans(e29h[intersect(Mtx_Mac_GSE197461Only57, rownames(e29h)), myeloid, drop = FALSE]),
  M45_my = colMeans(e29h[g45_sc, myeloid, drop = FALSE]),
  M44_my = colMeans(e29h[g44_sc, myeloid, drop = FALSE])
)]
w29h[, `:=`(D46 = A_epi - M46_my, D57 = A_epi - M57_my, D45 = A_epi - M45_my, D44 = A_epi - M44_my)]
w29h[, `:=`(d_D46 = D46 - D46[timepoint == "pre_RT"], d_D57 = D57 - D57[timepoint == "pre_RT"],
            d_D45 = D45 - D45[timepoint == "pre_RT"], d_D44 = D44 - D44[timepoint == "pre_RT"]), by = patient_id]

disc_sens <- rbindlist(list(
  w29h[timepoint != "pre_RT", .(discovery_scheme = "Primary_TwoCohort_Mtx_Mac_46", holdout_scope = "Longitudinal_4Donors_HeldOut_5BaselineDiscoveryUsed", n_genes = length(Mtx_Mac), n_contrasts = .N, mean_delta_Dcross = mean(d_D46), n_decreases = sum(d_D46 < 0), frac_decreases = mean(d_D46 < 0)), by = timepoint],
  w29h[timepoint != "pre_RT", .(discovery_scheme = "Sensitivity_GSE197461_Solo550_57", holdout_scope = "Full_Cohort_GSE297041_HeldOut", n_genes = length(Mtx_Mac_GSE197461Only57), n_contrasts = .N, mean_delta_Dcross = mean(d_D57), n_decreases = sum(d_D57 < 0), frac_decreases = mean(d_D57 < 0)), by = timepoint],
  w29h[timepoint != "pre_RT", .(discovery_scheme = "Sensitivity_Mtx_Mac_45_NoCXCL2_bg10660", holdout_scope = "Longitudinal_4Donors_HeldOut_5BaselineDiscoveryUsed", n_genes = length(g45_sc), n_contrasts = .N, mean_delta_Dcross = mean(d_D45), n_decreases = sum(d_D45 < 0), frac_decreases = mean(d_D45 < 0)), by = timepoint],
  w29h[timepoint != "pre_RT", .(discovery_scheme = "Sensitivity_Mtx_Mac_44_NoCXCL2_SERPINB9_bg10654", holdout_scope = "Longitudinal_4Donors_HeldOut_5BaselineDiscoveryUsed", n_genes = length(g44_sc), n_contrasts = .N, mean_delta_Dcross = mean(d_D44), n_decreases = sum(d_D44 < 0), frac_decreases = mean(d_D44 < 0)), by = timepoint]
))
fwrite(disc_sens, file.path(P$res_dir, "01_discovery_gse197461_only_sensitivity.tsv"), sep = "\t")
# Persist exact M45_true / M44_true inside RDS for downstream script 04
modules_list$Mtx_Mac_45_NoCXCL2 <- M45_true
modules_list$Mtx_Mac_44_NoCXCL2_SERPINB9 <- M44_true
saveRDS(modules_list, file.path(P$res_dir, "01_discovery_modules.rds"))

# ==========================================================
# 7. Sensitivity analyses: Exact C(12,6)=924 Additive-Residual & C(6,3)=20 Permutations,
#    Welch 95% CIs, 9-Rule Discovery Threshold Grid, & Direction-Conditioned ORA Saturation
# ==========================================================
ord_bmdm <- unlist(lapply(c("Media", "LPS", "CS", "LPS_CS", "LPS_CS_Torin"), function(cc) which(sc235$condition == cc)))
signs_924 <- matrix(-1, 12, choose(12, 6))
c12_6 <- combn(12, 6)
for (k in seq_len(ncol(c12_6))) signs_924[c12_6[, k], k] <- 1
z_int12 <- rep(c(1, -1, -1, 1), each = 3)
X_add12 <- cbind(1, rep(c(0, 1, 0, 1), each = 3), rep(c(0, 0, 1, 1), each = 3))

bmdm_r8_perm <- rbindlist(lapply(fac_vars, function(v) {
  s_vec <- sc235[[v]]
  y12 <- s_vec[ord_bmdm[1:12]]
  amat <- matrix(y12, nrow = 4, ncol = 3, byrow = TRUE)
  avar <- apply(amat, 1, var)
  beta_I <- sum(z_int12 * y12) / 3
  se_I   <- sqrt(sum(avar) / 3)
  df_w   <- 2 * (sum(avar)^2) / sum(avar^2)
  res_a  <- as.numeric(y12 - X_add12 %*% solve(crossprod(X_add12), crossprod(X_add12, y12)))
  null_924 <- as.vector(crossprod(signs_924, res_a)) / 3
  hits_924 <- sum(abs(null_924) >= abs(beta_I) - 1e-10)
  y_dual <- s_vec[ord_bmdm[10:12]]; y_tor <- s_vec[ord_bmdm[13:15]]
  tt_t   <- t.test(y_tor, y_dual)
  pool6  <- c(y_tor, y_dual)
  null_20 <- apply(combn(6, 3), 2, function(ix) mean(pool6[ix]) - mean(pool6[-ix]))
  hits_20 <- sum(abs(null_20) >= abs(mean(y_tor) - mean(y_dual)) - 1e-10)
  data.table(
    module = v,
    selection_status = fifelse(v %in% post_sel_mods, "PostSelection_Descriptive_In_GSE235046",
                        fifelse(v %in% primary_ext_mods, "External_Primary_Module", "External_Sensitivity_Variant")),
    beta_LPSxCS = beta_I,
    ci_df8_low = beta_I - qt(0.975, 8) * se_I, ci_df8_high = beta_I + qt(0.975, 8) * se_I, p_model_df8 = 2 * pt(-abs(beta_I / se_I), 8),
    welch_df = df_w, ci_welch_low = beta_I - qt(0.975, df_w) * se_I, ci_welch_high = beta_I + qt(0.975, df_w) * se_I, p_welch = 2 * pt(-abs(beta_I / se_I), df_w),
    resid_perm_hits_924 = hits_924, p_resid_perm924 = hits_924 / 924,
    torin_minus_dual = mean(y_tor) - mean(y_dual),
    torin_welch_low = tt_t$conf.int[1], torin_welch_high = tt_t$conf.int[2], p_torin_welch = tt_t$p.value,
    torin_perm_hits_20 = hits_20, p_torin_perm20 = hits_20 / 20
  )
}))
bmdm_r8_perm[selection_status == "External_Primary_Module", `:=`(
  fdr_BH7_model = p.adjust(p_model_df8, "BH"),
  fdr_BH7_perm924 = p.adjust(p_resid_perm924, "BH")
)]
fwrite(bmdm_r8_perm, file.path(P$res_dir, "01_bmdm_2x2_permutation_and_welch.tsv"), sep = "\t", na = "NA")

# 9-rule discovery gating sensitivity grid (documenting 46/31, 57/34, 61/36, 61/38)
eval_disc_rule <- function(n1, n2, d_cut, fl_cut, keep_caf = TRUE, tag = "") {
  m_ok <- comp$n_pos_GSE197461 >= n1 & comp$n_pos_GSE297041d >= n2 &
          comp$delta_Myel_minus_Epi_GSE197461 > d_cut & comp$delta_Myel_minus_Epi_GSE297041d > d_cut &
          comp$mean_Myel_GSE297041d > fl_cut
  e_ok <- comp$n_pos_GSE197461 <= (8L - n1) & comp$n_pos_GSE297041d <= (5L - n2) &
          comp$delta_Myel_minus_Epi_GSE197461 < -d_cut & comp$delta_Myel_minus_Epi_GSE297041d < -d_cut &
          comp$mean_Epi_GSE297041d > fl_cut
  if (keep_caf) {
    m_ok <- m_ok & (comp$my_vs_caf_19 > 0) & (comp$my_vs_caf_29 > 0)
    e_ok <- e_ok & (comp$ep_vs_caf_19 > 0) & (comp$ep_vs_caf_29 > 0)
  }
  gM <- comp$gene[m_ok]; gE <- comp$gene[e_ok]
  # Check longitudinal GSE297041 7-contrast D_cross decline under each rule
  m_tmp <- colMeans(e29h[intersect(gM, rownames(e29h)), w29h$myeloid, drop = FALSE])
  d_tmp <- w29h$A_epi - m_tmp
  w_tmp <- copy(w29h)[, dt := d_tmp][, d_chg := dt - dt[timepoint == "pre_RT"], by = patient_id][timepoint != "pre_RT"]
  data.table(
    rule_id = tag, min_pos_GSE197461 = n1, min_pos_GSE297041d = n2, abs_delta_cutoff = d_cut,
    mean_expr_floor_297 = fl_cut, require_gt_CAF = keep_caf,
    n_Mtx_Mac = length(gM), n_Mtx_Epi = length(gE),
    jaccard_M46 = length(intersect(gM, Mtx_Mac)) / length(union(gM, Mtx_Mac)),
    jaccard_E31 = length(intersect(gE, Mtx_Epi)) / length(union(gE, Mtx_Epi)),
    heldout297_n_contrasts = nrow(w_tmp), heldout297_Dcross_decreases = sum(w_tmp$d_chg < 0),
    heldout297_mean_delta_Dcross = mean(w_tmp$d_chg)
  )
}
thresh9_dt <- rbindlist(list(
  eval_disc_rule(7, 5, 1.0, 2.0, TRUE,  "Primary_Frozen_46_31"),
  eval_disc_rule(6, 4, 1.0, 2.0, TRUE,  "Relax_Donor_6of8_4of5_57_34"),
  eval_disc_rule(7, 5, 0.5, 2.0, TRUE,  "Relax_Delta0.5_KeepCAF_Floor2_61_36"),
  eval_disc_rule(7, 5, 0.5, 1.0, TRUE,  "Relax_Delta0.5_KeepCAF_Floor1_61_38"),
  eval_disc_rule(6, 4, 0.5, 2.0, TRUE,  "Relax_Both_Donor_and_Delta0.5"),
  eval_disc_rule(7, 5, 1.0, 2.0, FALSE, "Drop_CAF_Requirement"),
  eval_disc_rule(7, 5, 1.5, 2.0, TRUE,  "Tight_Delta1.5"),
  eval_disc_rule(8, 5, 1.0, 2.0, TRUE,  "Tight_Donor_8of8_5of5"),
  eval_disc_rule(7, 5, 1.0, 3.0, TRUE,  "Tight_Floor3.0")
))
fwrite(thresh9_dt, file.path(P$res_dir, "01_discovery_threshold_grid_9rules.tsv"), sep = "\t", na = "NA")

# Export exact historical Hallmark mTORC1_SIGNALING & candidate-tier interaction denominator audit
leg_ora_fp <- file.path(P$dl_root, "mitoxyperilysis_core_rebuild_2026-07-26/tables/GSE235046_core_pathway_overrepresentation.tsv.gz")
leg_ora_dt <- fread(leg_ora_fp)
mtor_ov_up <- strsplit(leg_ora_dt[signature == "strict_core_full" & gene_set == "HALLMARK_MTORC1_SIGNALING", overlap_genes], ",")[[1]]
ku54 <- length(intersect(Mtx_Strict_Up54, mtor_ov_up))
kn40 <- length(intersect(Mtx_Strict_NonISR, mtor_ov_up))
cu_hm <- cu[human_mapped == TRUE & nzchar(human_symbol)]
cu_cf <- cu_hm[, .(nd = uniqueN(perturbation_direction)), by = human_symbol][nd > 1L, human_symbol]
cu_nc <- unique(cu_hm[!human_symbol %in% cu_cf], by = c("human_symbol", "perturbation_direction"))
n_up_abc <- nrow(cu_nc[perturbation_direction == "induced_by_dual_reversed_by_torin"])
n_up_ab  <- nrow(cu_nc[perturbation_direction == "induced_by_dual_reversed_by_torin" & tier_rank %in% c(1L, 2L)])
n_dn_abc <- nrow(cu_nc[perturbation_direction == "suppressed_by_dual_reversed_by_torin"])
n_dn_ab  <- nrow(cu_nc[perturbation_direction == "suppressed_by_dual_reversed_by_torin" & tier_rank %in% c(1L, 2L)])

leg_retract_dt <- data.table(
  audit_item = c("Hallmark_mTORC1_Up54_InducedOnly", "Hallmark_mTORC1_NonISR40_InducedOnly",
                 "Hallmark_mTORC1_Legacy97_UpPlusDown", "Hallmark_mTORC1_Legacy83_NonISR_UpPlusDown",
                 "Candidate_Interaction_Fraction_Induced_AB_over_ABC", "Candidate_Interaction_Fraction_Repressed_AB_over_ABC"),
  universe_or_denom = c(11894L, 11894L, 11894L, 11894L, n_up_abc, n_dn_abc),
  target_or_subset_n = c(length(Mtx_Strict_Up54), length(Mtx_Strict_NonISR), 97L, 83L, n_up_ab, n_dn_ab),
  overlap_or_hits = c(ku54, kn40, 12L, 2L, n_up_ab, n_dn_ab),
  stat_or_pct = c(
    phyper(ku54 - 1L, 193L, 11894L - 193L, length(Mtx_Strict_Up54), lower.tail = FALSE),
    phyper(kn40 - 1L, 193L, 11894L - 193L, length(Mtx_Strict_NonISR), lower.tail = FALSE),
    phyper(11L, 193L, 11894L - 193L, 97L, lower.tail = FALSE),
    phyper(1L,  193L, 11894L - 193L, 83L, lower.tail = FALSE),
    100 * n_up_ab / n_up_abc,
    100 * n_dn_ab / n_dn_abc
  ),
  note = c(
    "193 Hallmark mTORC1_SIGNALING genes in 11,894 historical background; significant before ISR removal",
    "NonISR40 retains only 2/40 Hallmark hits (one-sided hypergeometric P=0.1371; NOT significant — retracts prior 4.65e-4)",
    "Combined Up+Down 97-gene strict_core_full row from frozen 2026-07-26 table (12/97)",
    "Combined Up+Down 83-gene strict_core_nonISR row from frozen 2026-07-26 table (2/83, null)",
    "Within non-conflicting Tiers A+B, 552/552 (100%) meet interaction support by selection rule; 552/578 (95.5%) of Tiers A+B+C",
    "Within non-conflicting Tiers A+B, 651/651 (100%) meet interaction support by selection rule; 651/678 (96.0%) of Tiers A+B+C"
  )
)
fwrite(leg_retract_dt, file.path(P$res_dir, "01_legacy_hallmark_mtorc1_isr_retraction_audit.tsv"), sep = "\t", na = "NA")

cat("=== R10 SCRIPT 01 SUMMARY ===\n")
print(orth_diag[diagnostic_item %in% c("Raw_Count_Table_Total_Rows","Ortholog_Unique_Human_BaseMean_ge_25_NoConflict_SingleTable",
                                       "Ortholog_Unique_Human_BaseMean_ge_25_No1toManyMouse_NoConflict","ObservedUnion_Unique_All5PadjFinite",
                                       "Cbs_Raw_Total_Reads_Across_15_Samples","Gm49368_Ensembl_BioType")])
print(bmdm_r8_perm[module %in% c("Mtx_Mac","Mtx_Epi","Mac_Marker","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","mTORC2_Core"),
                   .(module, round(beta_LPSxCS, 3), signif(p_welch, 3), signif(p_resid_perm924, 4), round(torin_minus_dual, 3))])
print(thresh9_dt[, .(rule_id, n_Mtx_Mac, n_Mtx_Epi, heldout297_Dcross_decreases)])
print_runtime_footer("01_perturbation_and_compartment_discovery_R10.R")

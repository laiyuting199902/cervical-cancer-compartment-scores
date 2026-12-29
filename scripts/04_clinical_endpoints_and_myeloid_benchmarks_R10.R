#!/usr/bin/env Rscript
# Fit clinical endpoint models and compare the myeloid score with matched gene sets.
# Keep the original resampling seeds and endpoint-specific risk sets.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(survival)
  library(pROC)
  library(timeROC)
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
all_sets <- mods[c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8",
                   "mTORC1_Machinery","mTORC1_Spec","mTORC2_Core",
                   "Mtx_Strict_Up54","Mtx_Strict_NonISR","Mtx_Strict_ISR14","ISR11_NoOverlap","ISR10_StrictDisjoint","Mtx_Strict_Down43",
                   "Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core",
                   "Hypoxia_NoOverlap","MYC_NoOverlap","ROS_Antiox","amp3q_Proxy7","amp3q_NoPIK3CA6","amp3q_Strict3q26_4")]
all_sets$Hypoxia_X10_C7orf68 <- c(setdiff(mods$Hypoxia_NoOverlap, "HILPDA"), "C7orf68")
all_sets$Mtx_Epi_31_CCDC109A <- c(setdiff(mods$Mtx_Epi, "MCU"), "CCDC109A")

split_half_rho <- function(expr_mat, genes, B = 200, seed = 2026) {
  g <- resolve_module_genes(rownames(expr_mat), genes); if (length(g) < 4) return(NA_real_)
  sub <- expr_mat[g, , drop = FALSE]; sds <- apply(sub, 1, sd, na.rm = TRUE); sub <- sub[sds > 1e-8 & !is.na(sds), , drop = FALSE]
  if (nrow(sub) < 4) return(NA_real_)
  z <- t(scale(t(sub))); set.seed(seed)
  median(replicate(B, {
    ix <- sample(seq_len(nrow(z)), floor(nrow(z) / 2))
    suppressWarnings(cor(colMeans(z[ix, , drop = FALSE], na.rm = TRUE), colMeans(z[-ix, , drop = FALSE], na.rm = TRUE), method = "spearman"))
  }), na.rm = TRUE)
}

split_half_diff_rho <- function(expr_mat, up_g, dn_g, B = 200, seed = 2026) {
  u <- resolve_module_genes(rownames(expr_mat), up_g); d <- resolve_module_genes(rownames(expr_mat), dn_g)
  u <- u[apply(expr_mat[u, , drop = FALSE], 1, sd, na.rm = TRUE) > 1e-8]
  d <- d[apply(expr_mat[d, , drop = FALSE], 1, sd, na.rm = TRUE) > 1e-8]
  if (length(u) < 4 || length(d) < 4) return(NA_real_)
  zu <- t(scale(t(expr_mat[u, , drop = FALSE]))); zd <- t(scale(t(expr_mat[d, , drop = FALSE])))
  set.seed(seed)
  median(replicate(B, {
    iu <- sample(seq_len(nrow(zu)), floor(nrow(zu) / 2)); id <- sample(seq_len(nrow(zd)), floor(nrow(zd) / 2))
    suppressWarnings(cor(colMeans(zu[iu, , drop = FALSE]) - colMeans(zd[id, , drop = FALSE]),
                         colMeans(zu[-iu, , drop = FALSE]) - colMeans(zd[-id, , drop = FALSE]), method = "spearman"))
  }), na.rm = TRUE)
}

# 1. Load & Score TCGA-CESC, GSE44001, GSE151666, GSE168009
hi <- fread(file.path(P$r1, "immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz"))
mhi <- as.matrix(hi[, -1, with = FALSE]); rownames(mhi) <- hi[[1]]; mhi <- mhi[, grepl("-01$", colnames(mhi)), drop = FALSE]
surv <- fread(file.path(P$r1, "data/frozen_inputs/tcga_pancancer_survival__survival.tsv"))[`cancer type abbreviation` == "CESC"]
tcga_clin <- fread(file.path(P$r1, "manuscript_revision_v18_20260805_expert_major_revision/analysis/data/TCGA_CESC_Xena_clinicalMatrix.tsv"))
clin_cols <- intersect(c("sampleID","radiation_therapy","primary_therapy_outcome_success","treatment_outcome_first_course","chemotherapy_regimen_type","rt_pelvis_administered_total_dose"), names(tcga_clin))
surv <- merge(surv, tcga_clin[, ..clin_cols], by.x = "sample", by.y = "sampleID", all.x = TRUE)
abs_dt <- fread(file.path(P$r1, "bulk_gate/TCGA_CESC_fixed11_v1/cache/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))
abs_dt[, sample15 := substr(array, 1, 15)]
abs_uniq <- abs_dt[!duplicated(sample15), .(sample = sample15, ABSOLUTE_purity = purity, ABSOLUTE_ploidy = ploidy)]

ztcga <- merge(surv, score_z(mhi, all_sets), by.x = "sample", by.y = "sample_id")
ztcga <- merge(ztcga, abs_uniq, by = "sample", all.x = TRUE)
ztcga[, stage_bin := fifelse(grepl("III|IV", clinical_stage), "III_IV", fifelse(grepl("I|II", clinical_stage), "I_II", NA_character_))]
ztcga[, hist_grp  := fifelse(grepl("Squamous", histological_type), "SCC", fifelse(grepl("Adenocarcinoma", histological_type), "ADC", "Other"))]
ztcga[, hist_2    := fifelse(grepl("Squamous", histological_type), "SCC", "NonSCC")]
ztcga[, amp3q_z   := amp3q_Proxy7]
ztcga[, PIK3CA_expr := as.numeric(mhi["PIK3CA", sample])]
ztcga[, `:=`(
  Mtx_Balance = Mtx_Epi - Mtx_Mac, mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac, mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker,
  Mtx_Mac_residMac = resid(lm(Mtx_Mac ~ Mac_Marker)),
  Legacy_UpMinusDown43 = Mtx_Strict_Up54 - Mtx_Strict_Down43, Legacy_NonISR_UpMinusDown83 = Mtx_Strict_NonISR - Mtx_Strict_Down43,
  resp_bin = fifelse(primary_therapy_outcome_success == "Complete Remission/Response", "CR",
              fifelse(primary_therapy_outcome_success %in% c("Partial Remission/Response","Progressive Disease","Stable Disease"), "nonCR", NA_character_)),
  resp_first_course_bin = fifelse(treatment_outcome_first_course == "Complete Remission/Response", "CR",
                           fifelse(treatment_outcome_first_course %in% c("Partial Remission/Response","Progressive Disease","Stable Disease"), "nonCR", NA_character_))
)]
stopifnot(nrow(ztcga) == 302L, !anyDuplicated(ztcga$`_PATIENT`))
fwrite(ztcga, file.path(P$res_dir, "04_tcga_cesc_scores_and_clinical.tsv"), sep = "\t", na = "NA")

e44 <- readRDS(file.path(P$r2, "preprocessing/GSE44001/GSE44001_GPL14951_expression_matrix.rds"))
map44 <- fread(file.path(P$r2, "metadata/GPL14951_probe_to_symbol.tsv.gz"))[nzchar(Symbol) & ID %in% rownames(e44)]
dt_e44 <- as.data.table(e44[map44$ID, , drop = FALSE]); dt_e44[, Symbol := map44$Symbol]
dt_e44_sym <- dt_e44[, lapply(.SD, mean, na.rm = TRUE), by = Symbol]
mat44 <- as.matrix(dt_e44_sym[, -1, with = FALSE]); rownames(mat44) <- dt_e44_sym$Symbol
p44 <- fread(file.path(P$r2, "metadata/GSE44001_GPL14951_phenotype.tsv"))
p44[, `:=`(dfs_time = as.numeric(get("disease_free_survival_(dfs)_(months):ch1")), dfs_event = as.integer(get("status_of_dfs:ch1")),
           stage = get("Stage:ch1"), diam = as.numeric(get("largest diameter:ch1")))]
p44[, stage_grp := fifelse(stage %in% c("IA2","IB1"), "IA2_IB1", "IB2_IIA")]
z44 <- merge(p44[, .(geo_accession, dfs_time, dfs_event, stage, stage_grp, diam)], score_z(mat44, all_sets), by.x = "geo_accession", by.y = "sample_id")
z44[, `:=`(global_mean = colMeans(mat44, na.rm = TRUE)[geo_accession], Mtx_Balance = Mtx_Epi - Mtx_Mac,
           mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac, mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker,
           Legacy_UpMinusDown43 = Mtx_Strict_Up54 - Mtx_Strict_Down43, Legacy_NonISR_UpMinusDown83 = Mtx_Strict_NonISR - Mtx_Strict_Down43)]
fwrite(z44, file.path(P$res_dir, "04_gse44001_scores_and_clinical.tsv"), sep = "\t")

p15 <- fread(file.path(P$r2, "metadata/GSE151666_GPL21290_phenotype.tsv"))
e15 <- fread(file.path(P$r2, "raw/GSE151666/GSE151666_cervix_institute_68_fpkm.tsv.gz"))[nzchar(gene_name)]
e15_sym <- e15[, lapply(.SD, mean, na.rm = TRUE), by = gene_name, .SDcols = names(e15)[-(1:2)]]
mat15 <- log2(as.matrix(e15_sym[, -1, with = FALSE]) + 1); rownames(mat15) <- e15_sym$gene_name
p15[, file_key := sub("^.*/GSM[0-9]+_(.*)\\.fpkm\\.tsv\\.gz$", "\\1", supplementary_file_1)]
mat15_sub <- mat15[, p15$file_key, drop = FALSE]
z15 <- merge(p15[, .(geo_accession, file_key, stage = `figo 2009 stage:ch1`, hpv = `hpv genotype:ch1`)], score_z(mat15_sub, all_sets), by.x = "file_key", by.y = "sample_id")
z15[, `:=`(stage_num = fifelse(grepl("^IV", stage), 4L, fifelse(grepl("^III", stage), 3L, fifelse(grepl("^II", stage), 2L, 1L))),
           mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac, mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker, Mtx_Balance = Mtx_Epi - Mtx_Mac)]
fwrite(z15, file.path(P$res_dir, "04_gse151666_scores_and_stage.tsv"), sep = "\t")
stg15_dt <- rbindlist(lapply(c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","mTOR_Mtx_Div","mTOR_MacMarker_Div","Mac_Marker","CAF_Marker","Prolif_Core"), function(v) {
  ct <- suppressWarnings(cor.test(z15[[v]], z15$stage_num, method = "spearman"))
  data.table(module = v, n = nrow(z15), spearman_rho = as.numeric(ct$estimate), p = ct$p.value)
}))[, fdr := p.adjust(p, method = "BH")]
fwrite(stg15_dt, file.path(P$res_dir, "04_gse151666_stage_correlations.tsv"), sep = "\t")

c168 <- fread(file.path(P$r2, "raw/GSE168009/GSE168009_Raw_count.txt.gz"))
mat168 <- as.matrix(c168[, -1, with = FALSE]); rownames(mat168) <- c168[[1]]
z168 <- score_z(norm_logcpm(mat168), all_sets)
z168[, `:=`(resp = ifelse(grepl("^DCB", sample_id), "DCB", "NDB"), mTOR_Mtx_Div = mTORC1_MetabCore - Mtx_Mac,
            mTOR_MacMarker_Div = mTORC1_MetabCore - Mac_Marker, Mtx_Balance = Mtx_Epi - Mtx_Mac)]
fwrite(z168, file.path(P$res_dir, "04_gse168009_ccrt_response.tsv"), sep = "\t")
exact_2grp <- function(x, grp) { obs <- mean(x[grp=="NDB"]) - mean(x[grp=="DCB"]); cmbs <- combn(length(x), sum(grp=="NDB")); nulls <- apply(cmbs, 2, function(ix) mean(x[ix]) - mean(x[-ix])); list(diff=obs, p_two=mean(abs(nulls)>=abs(obs)-1e-12)) }
g168_dt <- rbindlist(lapply(c("mTORC1_MetabCore","Mtx_Mac","Mtx_Epi","mTOR_Mtx_Div","mTOR_MacMarker_Div","Mac_Marker"), function(v) {
  et <- exact_2grp(z168[[v]], z168$resp)
  data.table(module = v, n_DCB = sum(z168$resp=="DCB"), n_NDB = sum(z168$resp=="NDB"), mean_DCB = mean(z168[resp=="DCB"][[v]]),
             mean_NDB = mean(z168[resp=="NDB"][[v]]), diff_NDB_minus_DCB = et$diff, exact_perm_p = et$p_two,
             wilcox_p = wilcox.test(z168[resp=="NDB"][[v]], z168[resp=="DCB"][[v]])$p.value)
}))
fwrite(g168_dt, file.path(P$res_dir, "04_gse168009_exact_tests.tsv"), sep = "\t")

# Cross-Platform Gene Coverage Table (Explicit PKM2, C7orf68 [HILPDA], CCDC109A [MCU] Alias Annotations!)
g19_obj <- readRDS(file.path(P$r1, "immune_ecology/GSE197461_locked_axes_v1/preprocessing/GSE197461_patient_lineage_pseudobulk_singlet_counts.rds"))
g29_obj <- readRDS(file.path(P$r1, "preprocessing/GSE297041/GSE297041_patient_time_lineage_pseudobulk_counts.rds"))
sp_obj  <- readRDS(file.path(P$r1, "spatial_ecology/GSE316098_locked_axes_v1/data/processed/GSE316098_spatial_preprocessed.rds"))
cov_audit <- rbindlist(lapply(names(all_sets), function(mn) {
  ug <- unique(all_sets[[mn]])
  n_hgnc <- length(setdiff(ug, "PKM2"))
  cnt_in <- function(rn) length(resolve_module_genes(rn, ug))
  miss_lit <- setdiff(setdiff(ug, if ("PKM" %in% rownames(mhi) || "PKM2" %in% rownames(mhi)) "PKM2" else character()), rownames(mhi))
  if ("PKM" %in% miss_lit && "PKM2" %in% rownames(mhi)) miss_lit <- setdiff(miss_lit, "PKM")
  alias_note <- if (mn %in% c("mTORC1_MetabCore","mTOR_Glyco5")) "PKM measured via legacy alias PKM2 in TCGA"
                else if (mn == "Hypoxia_NoOverlap") "HILPDA absent literally; measured as C7orf68 (see Hypoxia_X10_C7orf68)"
                else if (mn == "Mtx_Epi") "MCU absent literally; measured as CCDC109A (see Mtx_Epi_31_CCDC109A)"
                else "Exact symbol match"
  data.table(module = mn, unique_HGNC_genes = n_hgnc,
             GSE197461_scRNA = cnt_in(rownames(g19_obj$counts)), GSE297041_scRNA = cnt_in(rownames(g29_obj$counts)),
             GSE316098_GeoMx = cnt_in(rownames(sp_obj$log2_q3)), TCGA_CESC_HiSeqV2 = cnt_in(rownames(mhi)),
             GSE44001_DASL = cnt_in(rownames(mat44)), GSE151666_RNAseq = cnt_in(rownames(mat15_sub)),
             GSE168009_RNAseq = cnt_in(rownames(mat168)),
             missing_in_TCGA_after_PKM2 = ifelse(length(miss_lit) == 0, "None", paste(miss_lit, collapse = ",")),
             alias_audit_note = alias_note)
}))
fwrite(cov_audit, file.path(P$res_dir, "04_platform_module_gene_coverage.tsv"), sep = "\t")

# 2. Split-Half Reliability (with PKM2 resolved so TCGA matched counts = 13/5/59/26!)
sh_mods <- c("Mtx_Mac","Mtx_Epi","Mtx_Epi_31_CCDC109A","mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","mTORC1_Machinery","mTORC1_Spec","mTORC2_Core","Mtx_Strict_Up54","Mtx_Strict_NonISR","Mac_Marker","CAF_Marker")
sh_dt <- rbindlist(lapply(sh_mods, function(m) {
  ug <- all_sets[[m]]
  data.table(module = m, n_unique_genes = length(setdiff(unique(ug), "PKM2")),
             TCGA_matched_genes = length(resolve_module_genes(rownames(mhi), ug)),
             TCGA_split_half = split_half_rho(mhi, ug), GSE44001_split_half = split_half_rho(mat44, ug), GSE151666_split_half = split_half_rho(mat15_sub, ug))
}))
sh_dt <- rbind(sh_dt,
  data.table(module = "mTOR_Mtx_Div", n_unique_genes = 59L,
             TCGA_matched_genes = length(resolve_module_genes(rownames(mhi), mods$mTORC1_MetabCore)) + length(resolve_module_genes(rownames(mhi), mods$Mtx_Mac)),
             TCGA_split_half = split_half_diff_rho(mhi, mods$mTORC1_MetabCore, mods$Mtx_Mac),
             GSE44001_split_half = split_half_diff_rho(mat44, mods$mTORC1_MetabCore, mods$Mtx_Mac),
             GSE151666_split_half = split_half_diff_rho(mat15_sub, mods$mTORC1_MetabCore, mods$Mtx_Mac)),
  data.table(module = "mTOR_MacMarker_Div", n_unique_genes = 26L,
             TCGA_matched_genes = length(resolve_module_genes(rownames(mhi), mods$mTORC1_MetabCore)) + length(resolve_module_genes(rownames(mhi), mods$Mac_Marker)),
             TCGA_split_half = split_half_diff_rho(mhi, mods$mTORC1_MetabCore, mods$Mac_Marker),
             GSE44001_split_half = split_half_diff_rho(mat44, mods$mTORC1_MetabCore, mods$Mac_Marker),
             GSE151666_split_half = split_half_diff_rho(mat15_sub, mods$mTORC1_MetabCore, mods$Mac_Marker)),
  data.table(module = "Legacy_NonISR_UpMinusDown83", n_unique_genes = 83L,
             TCGA_matched_genes = length(intersect(mods$Mtx_Strict_NonISR, rownames(mhi))) + length(intersect(mods$Mtx_Strict_Down43, rownames(mhi))),
             TCGA_split_half = split_half_diff_rho(mhi, mods$Mtx_Strict_NonISR, mods$Mtx_Strict_Down43),
             GSE44001_split_half = split_half_diff_rho(mat44, mods$Mtx_Strict_NonISR, mods$Mtx_Strict_Down43),
             GSE151666_split_half = split_half_diff_rho(mat15_sub, mods$Mtx_Strict_NonISR, mods$Mtx_Strict_Down43)),
  data.table(module = "Legacy_Up54_Minus_Down43", n_unique_genes = 97L,
             TCGA_matched_genes = length(intersect(mods$Mtx_Strict_Up54, rownames(mhi))) + length(intersect(mods$Mtx_Strict_Down43, rownames(mhi))),
             TCGA_split_half = split_half_diff_rho(mhi, mods$Mtx_Strict_Up54, mods$Mtx_Strict_Down43),
             GSE44001_split_half = split_half_diff_rho(mat44, mods$Mtx_Strict_Up54, mods$Mtx_Strict_Down43),
             GSE151666_split_half = split_half_diff_rho(mat15_sub, mods$Mtx_Strict_Up54, mods$Mtx_Strict_Down43))
)
fwrite(sh_dt, file.path(P$res_dir, "04_bulk_split_half_reliability.tsv"), sep = "\t")

# Purity-Adjusted Exact df=286 Rank-Partial & 10,000-Bootstrap Purity-Re-Ranked Sub-Arm Contrasts!
rank_partial_df <- function(x, y, z) {
  rx <- resid(lm(rank(x) ~ rank(z))); ry <- resid(lm(rank(y) ~ rank(z)))
  r <- cor(rx, ry); df <- length(x) - 3L; list(r = r, df = df, p = 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df = df))
}
rpart_fast <- function(x, y, z) {
  rx <- rank(x); ry <- rank(y); rz <- rank(z); rc <- rz - mean(rz); vz <- sum(rc^2)
  ex <- (rx - mean(rx)) - (sum((rx - mean(rx)) * rc) / vz) * rc
  ey <- (ry - mean(ry)) - (sum((ry - mean(ry)) * rc) / vz) * rc
  sum(ex * ey) / sqrt(sum(ex^2) * sum(ey^2))
}

za <- ztcga[!is.na(ABSOLUTE_purity)]
pur_vars <- c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mtx_Epi","Mtx_Epi_31_CCDC109A","mTORC1_Spec","mTORC2_Core","Mtx_Mac","Mac_Marker","mTOR_Mtx_Div","mTOR_MacMarker_Div","Hypoxia_NoOverlap","Hypoxia_X10_C7orf68")
pur_3q_dt <- rbindlist(lapply(pur_vars, function(w) {
  c_pur <- suppressWarnings(cor.test(za[[w]], za$ABSOLUTE_purity, method = "spearman"))
  c_pl  <- suppressWarnings(cor.test(za[[w]], za$ABSOLUTE_ploidy, method = "spearman"))
  c_3q7 <- suppressWarnings(cor.test(ztcga[[w]], ztcga$amp3q_z, method = "spearman"))
  c_3q6 <- suppressWarnings(cor.test(ztcga[[w]], ztcga$amp3q_NoPIK3CA6, method = "spearman"))
  c_3q4 <- suppressWarnings(cor.test(ztcga[[w]], ztcga$amp3q_Strict3q26_4, method = "spearman"))
  c_pik <- suppressWarnings(cor.test(ztcga[[w]], ztcga$PIK3CA_expr, method = "spearman"))
  c_hyp <- suppressWarnings(cor.test(ztcga[[w]], ztcga$Hypoxia_NoOverlap, method = "spearman"))
  rp7 <- rank_partial_df(za[[w]], za$amp3q_z, za$ABSOLUTE_purity)
  rp6 <- rank_partial_df(za[[w]], za$amp3q_NoPIK3CA6, za$ABSOLUTE_purity)
  rp4 <- rank_partial_df(za[[w]], za$amp3q_Strict3q26_4, za$ABSOLUTE_purity)
  data.table(module = w, n_tcga = nrow(ztcga), n_absolute = nrow(za), df_rank_partial = rp7$df,
             rho_ABSOLUTE_purity = as.numeric(c_pur$estimate), p_purity = c_pur$p.value,
             rho_ABSOLUTE_ploidy = as.numeric(c_pl$estimate),  p_ploidy = c_pl$p.value,
             rho_3q_7gene_raw = as.numeric(c_3q7$estimate), p_3q_7gene_raw = c_3q7$p.value,
             rho_3q_7gene_purity_rank_partial = rp7$r, p_3q_7gene_rp_df286 = rp7$p,
             rho_3q_6gene_NoPIK3CA_raw = as.numeric(c_3q6$estimate), p_3q_6gene_NoPIK3CA_raw = c_3q6$p.value,
             rho_3q_6gene_NoPIK3CA_purity_rank_partial = rp6$r, p_3q_6gene_NoPIK3CA_rp_df286 = rp6$p,
             rho_strict3q26_4gene_raw = as.numeric(c_3q4$estimate), rho_strict3q26_4gene_purity_rp = rp4$r, p_strict3q26_4gene_rp_df286 = rp4$p,
             rho_PIK3CA_raw = as.numeric(c_pik$estimate), p_PIK3CA_raw = c_pik$p.value,
             rho_Hypoxia_NoOverlap = as.numeric(c_hyp$estimate), p_Hypoxia_raw = c_hyp$p.value)
}))
fwrite(pur_3q_dt, file.path(P$res_dir, "04_tcga_purity_and_3q26_correlations.tsv"), sep = "\t")

# True legacy HGNC alias audit (without vs with legacy symbol in TCGA HiSeqV2)
alias_specs <- list(
  list(mod="mTORC1_MetabCore", leg="PKM2",     wo=setdiff(mods$mTORC1_MetabCore, c("PKM","PKM2")), wi=unique(c(setdiff(mods$mTORC1_MetabCore, "PKM"), "PKM2"))),
  list(mod="mTOR_Glyco5",      leg="PKM2",     wo=setdiff(mods$mTOR_Glyco5, c("PKM","PKM2")),      wi=unique(c(setdiff(mods$mTOR_Glyco5, "PKM"), "PKM2"))),
  list(mod="Hypoxia_NoOverlap",leg="C7orf68",  wo=setdiff(mods$Hypoxia_NoOverlap, "HILPDA"),       wi=c(setdiff(mods$Hypoxia_NoOverlap, "HILPDA"), "C7orf68")),
  list(mod="Mtx_Epi",          leg="CCDC109A", wo=setdiff(mods$Mtx_Epi, "MCU"),                    wi=c(setdiff(mods$Mtx_Epi, "MCU"), "CCDC109A"))
)
alias_dt <- rbindlist(lapply(alias_specs, function(s) {
  gwo <- intersect(s$wo, rownames(mhi)); gwi <- intersect(s$wi, rownames(mhi))
  vwo <- colMeans(t(scale(t(mhi[gwo, , drop=FALSE]))))[ztcga$sample]
  vwi <- colMeans(t(scale(t(mhi[gwi, , drop=FALSE]))))[ztcga$sample]
  data.table(module=s$mod, legacy_symbol=s$leg, n_without_legacy=length(gwo), n_with_legacy=length(gwi),
             legacy_sd_tcga=sd(mhi[s$leg, ztcga$sample]), spearman_without_vs_with=cor(vwo, vwi, method="spearman"))
}))
fwrite(alias_dt, file.path(P$res_dir, "04_tcga_legacy_alias_audit.tsv"), sep="\t")

# Both n=302 raw 3,000-boot AND n=289 purity-re-ranked 10,000-boot sub-arm contrasts (+ Direct Δ4−Δ6 & Bonf6!)
refs_sub <- list(Hypoxia_NoOverlap = "Hypoxia_NoOverlap", Hypoxia_X10_C7orf68 = "Hypoxia_X10_C7orf68",
                 PIK3CA_mRNA = "PIK3CA_expr", amp3q_Proxy7 = "amp3q_z", amp3q_NoPIK3CA6 = "amp3q_NoPIK3CA6", amp3q_Strict3q26_4 = "amp3q_Strict3q26_4")
set.seed(20261222); b3k <- replicate(3000, sample.int(nrow(ztcga), replace = TRUE))
set.seed(20261220); b10k <- matrix(sample.int(nrow(za), nrow(za) * 10000L, replace = TRUE), nrow = nrow(za))
bt10_list <- list()
subarm_boot_dt <- rbindlist(lapply(names(refs_sub), function(rn) {
  rc <- refs_sub[[rn]]; rv <- ztcga[[rc]]; rva <- za[[rc]]
  rg <- cor(ztcga$mTOR_Glyco5, rv, method = "spearman"); rl <- cor(ztcga$mTOR_Lipo8, rv, method = "spearman")
  bt3 <- apply(b3k, 2, function(ii) cor(ztcga$mTOR_Glyco5[ii], rv[ii], method = "spearman") - cor(ztcga$mTOR_Lipo8[ii], rv[ii], method = "spearman"))
  ci3 <- quantile(bt3, c(0.025, 0.975))
  rpg <- rpart_fast(za$mTOR_Glyco5, rva, za$ABSOLUTE_purity); rpl <- rpart_fast(za$mTOR_Lipo8, rva, za$ABSOLUTE_purity)
  bt10 <- apply(b10k, 2, function(ii) rpart_fast(za$mTOR_Glyco5[ii], rva[ii], za$ABSOLUTE_purity[ii]) - rpart_fast(za$mTOR_Lipo8[ii], rva[ii], za$ABSOLUTE_purity[ii]))
  bt10_list[[rn]] <<- bt10
  ci10 <- quantile(bt10, c(0.025, 0.975)); ci10b4 <- quantile(bt10, c(0.025/4, 1 - 0.025/4)); ci10b6 <- quantile(bt10, c(0.025/6, 1 - 0.025/6))
  data.table(reference = rn, n_raw = nrow(ztcga), rho_mTOR_Glyco5_raw = rg, rho_mTOR_Lipo8_raw = rl,
             diff_G_minus_L_raw = rg - rl, boot3000_raw_ci_low = ci3[1], boot3000_raw_ci_high = ci3[2],
             n_abs = nrow(za), rpart_Glyco5 = rpg, rpart_Lipo8 = rpl, diff_G_minus_L_purity_rp = rpg - rpl,
             boot10k_pur_ci_low = ci10[1], boot10k_pur_ci_high = ci10[2],
             boot10k_pur_bonf4_low = ci10b4[1], boot10k_pur_bonf4_high = ci10b4[2],
             boot10k_pur_bonf6_low = ci10b6[1], boot10k_pur_bonf6_high = ci10b6[2])
}))
d4m6_pt <- subarm_boot_dt[reference=="amp3q_Strict3q26_4", diff_G_minus_L_purity_rp] - subarm_boot_dt[reference=="amp3q_NoPIK3CA6", diff_G_minus_L_purity_rp]
d4m6_bt <- bt10_list[["amp3q_Strict3q26_4"]] - bt10_list[["amp3q_NoPIK3CA6"]]
d4m6_ci   <- quantile(d4m6_bt, c(0.025, 0.975))
d4m6_ci_b4 <- quantile(d4m6_bt, c(0.025/4, 1 - 0.025/4))
d4m6_ci_b6 <- quantile(d4m6_bt, c(0.025/6, 1 - 0.025/6))
subarm_boot_dt <- rbind(subarm_boot_dt, data.table(
  reference = "Direct_Strict3q26_4_minus_NoPIK3CA6", n_raw = NA_integer_,
  rho_mTOR_Glyco5_raw = NA_real_, rho_mTOR_Lipo8_raw = NA_real_, diff_G_minus_L_raw = NA_real_,
  boot3000_raw_ci_low = NA_real_, boot3000_raw_ci_high = NA_real_,
  n_abs = nrow(za), rpart_Glyco5 = NA_real_, rpart_Lipo8 = NA_real_, diff_G_minus_L_purity_rp = d4m6_pt,
  boot10k_pur_ci_low = d4m6_ci[1], boot10k_pur_ci_high = d4m6_ci[2],
  boot10k_pur_bonf4_low = d4m6_ci_b4[1], boot10k_pur_bonf4_high = d4m6_ci_b4[2],
  boot10k_pur_bonf6_low = d4m6_ci_b6[1], boot10k_pur_bonf6_high = d4m6_ci_b6[2]
))
fwrite(subarm_boot_dt, file.path(P$res_dir, "04_tcga_subarm_glyco5_vs_lipo8_bootstrap.tsv"), sep = "\t")

# 3. Matched-Size Random-Gene Cox Permutation Controls (B=1,000, +1 MC)
perm_cox_single <- function(expr_mat, df, id_col, time_col, event_col, mod_genes, B = 1000, seed = 2026) {
  g <- resolve_module_genes(rownames(expr_mat), mod_genes)
  sds <- apply(expr_mat[g, df[[id_col]], drop = FALSE], 1, sd, na.rm = TRUE); g <- g[sds > 1e-8 & !is.na(sds)]; k <- length(g)
  obs_sc <- colMeans(t(scale(t(expr_mat[g, df[[id_col]], drop = FALSE]))))
  obs_z  <- summary(coxph(Surv(df[[time_col]], df[[event_col]]) ~ scale(obs_sc)))$coefficients[1, "z"]
  pool_g <- rownames(expr_mat)[apply(expr_mat[, df[[id_col]], drop = FALSE], 1, sd, na.rm = TRUE) > 1e-8]
  set.seed(seed)
  null_z <- replicate(B, { rg <- sample(pool_g, k); summary(coxph(Surv(df[[time_col]], df[[event_col]]) ~ scale(colMeans(t(scale(t(expr_mat[rg, df[[id_col]], drop = FALSE])))))))$coefficients[1, "z"] })
  ne <- sum(abs(null_z) >= abs(obs_z))
  data.table(n_genes_matched = as.character(k), obs_z = obs_z, null_median_z = median(null_z), null_p025 = quantile(null_z, 0.025),
             null_p25 = quantile(null_z, 0.25), null_p75 = quantile(null_z, 0.75), null_p975 = quantile(null_z, 0.975),
             perm_p_twosided = ne / B, perm_p_mc_plus1 = (ne + 1) / (B + 1))
}
perm_cox_diff <- function(expr_mat, df, id_col, time_col, event_col, g_up, g_dn, B = 1000, seed = 2026) {
  u <- resolve_module_genes(rownames(expr_mat), g_up); d <- resolve_module_genes(rownames(expr_mat), g_dn)
  u <- u[apply(expr_mat[u, df[[id_col]], drop = FALSE], 1, sd, na.rm = TRUE) > 1e-8]; d <- d[apply(expr_mat[d, df[[id_col]], drop = FALSE], 1, sd, na.rm = TRUE) > 1e-8]
  ku <- length(u); kd <- length(d)
  obs_sc <- colMeans(t(scale(t(expr_mat[u, df[[id_col]], drop = FALSE])))) - colMeans(t(scale(t(expr_mat[d, df[[id_col]], drop = FALSE]))))
  obs_z  <- summary(coxph(Surv(df[[time_col]], df[[event_col]]) ~ scale(obs_sc)))$coefficients[1, "z"]
  pool_g <- rownames(expr_mat)[apply(expr_mat[, df[[id_col]], drop = FALSE], 1, sd, na.rm = TRUE) > 1e-8]
  set.seed(seed)
  null_z <- replicate(B, {
    ru <- sample(pool_g, ku); rd <- sample(setdiff(pool_g, ru), kd)
    rsc <- colMeans(t(scale(t(expr_mat[ru, df[[id_col]], drop = FALSE])))) - colMeans(t(scale(t(expr_mat[rd, df[[id_col]], drop = FALSE]))))
    summary(coxph(Surv(df[[time_col]], df[[event_col]]) ~ scale(rsc)))$coefficients[1, "z"]
  })
  ne <- sum(abs(null_z) >= abs(obs_z))
  data.table(n_genes_matched = paste0(ku, "-", kd), obs_z = obs_z, null_median_z = median(null_z), null_p025 = quantile(null_z, 0.025),
             null_p25 = quantile(null_z, 0.25), null_p75 = quantile(null_z, 0.75), null_p975 = quantile(null_z, 0.975),
             perm_p_twosided = ne / B, perm_p_mc_plus1 = (ne + 1) / (B + 1))
}
tcga_ok <- ztcga[!is.na(OS.time) & !is.na(PFI.time)]
perm_single <- rbindlist(lapply(c("mTORC1_MetabCore","Mtx_Mac","Mtx_Epi","Mtx_Strict_Up54","Mac_Marker","CAF_Marker","Prolif_Core"), function(m) {
  rbind(cbind(cohort="TCGA_OS", module=m, family="Single7", perm_cox_single(mhi, tcga_ok, "sample", "OS.time", "OS", mods[[m]], 1000, 101)),
        cbind(cohort="TCGA_PFI", module=m, family="Single7", perm_cox_single(mhi, tcga_ok, "sample", "PFI.time", "PFI", mods[[m]], 1000, 102)),
        cbind(cohort="GSE44001_DFS", module=m, family="Single7", perm_cox_single(mat44, z44, "geo_accession", "dfs_time", "dfs_event", mods[[m]], 1000, 103)))
}))[, fdr_prespecified_family := p.adjust(perm_p_mc_plus1, "BH"), by = cohort]
perm_comp <- rbind(
  cbind(cohort="TCGA_OS", module="mTOR_Mtx_Div", family="Composite2", perm_cox_diff(mhi, tcga_ok, "sample", "OS.time", "OS", mods$mTORC1_MetabCore, mods$Mtx_Mac, 1000, 201)),
  cbind(cohort="TCGA_PFI", module="mTOR_Mtx_Div", family="Composite2", perm_cox_diff(mhi, tcga_ok, "sample", "PFI.time", "PFI", mods$mTORC1_MetabCore, mods$Mtx_Mac, 1000, 202)),
  cbind(cohort="GSE44001_DFS", module="mTOR_Mtx_Div", family="Composite2", perm_cox_diff(mat44, z44, "geo_accession", "dfs_time", "dfs_event", mods$mTORC1_MetabCore, mods$Mtx_Mac, 1000, 203)),
  cbind(cohort="TCGA_OS", module="mTOR_MacMarker_Div", family="Composite2", perm_cox_diff(mhi, tcga_ok, "sample", "OS.time", "OS", mods$mTORC1_MetabCore, mods$Mac_Marker, 1000, 204)),
  cbind(cohort="TCGA_PFI", module="mTOR_MacMarker_Div", family="Composite2", perm_cox_diff(mhi, tcga_ok, "sample", "PFI.time", "PFI", mods$mTORC1_MetabCore, mods$Mac_Marker, 1000, 205)),
  cbind(cohort="GSE44001_DFS", module="mTOR_MacMarker_Div", family="Composite2", perm_cox_diff(mat44, z44, "geo_accession", "dfs_time", "dfs_event", mods$mTORC1_MetabCore, mods$Mac_Marker, 1000, 206))
)[, fdr_prespecified_family := p.adjust(perm_p_mc_plus1, "BH"), by = cohort]
perm_res <- rbind(perm_single, perm_comp)[, fdr_joint9_sensitivity := p.adjust(perm_p_mc_plus1, "BH"), by = cohort]
fwrite(perm_res, file.path(P$res_dir, "04_random_gene_permutation_nulls.tsv"), sep = "\t")

# 4. Cox Survival Models + Correlated-Endpoint Stacked Cox (Named-Term PH & ExpWeightBoot Warnings!) + Direct Lipo8 vs Glyco5 + Time-Varying RoR + IPCW-RMST
all_eval_vars <- c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","mTORC1_Spec","mTORC2_Core","Mtx_Mac","Mtx_Epi","Mtx_Epi_31_CCDC109A",
                   "mTOR_Mtx_Div","mTOR_MacMarker_Div","Mtx_Balance","Mtx_Strict_Up54","Mac_Marker","CAF_Marker","Prolif_Core",
                   "Hypoxia_NoOverlap","Hypoxia_X10_C7orf68","amp3q_z","Mtx_Mac_residMac","Legacy_UpMinusDown43","Legacy_NonISR_UpMinusDown83")
run_cox <- function(df, tcol, ecol, v, label, adj_str = NULL) {
  fml <- if (is.null(adj_str)) as.formula(sprintf("Surv(%s, %s) ~ scale(%s)", tcol, ecol, v)) else as.formula(sprintf("Surv(%s, %s) ~ scale(%s) + %s", tcol, ecol, v, adj_str))
  cfit <- coxph(fml, data = df); sfit <- summary(cfit)
  ztb <- tryCatch(cox.zph(cfit, terms = FALSE)$table, error = function(e) NULL)
  ph_term <- if (!is.null(ztb)) ztb[1, "p"] else NA_real_
  ph_glob <- if (!is.null(ztb)) ztb["GLOBAL", "p"] else NA_real_
  data.table(stratum = label, endpoint = tcol, module = v, adj = ifelse(is.null(adj_str), "Univariable", adj_str),
             n = sfit$n, events = sfit$nevent, df_slopes = length(coef(cfit)),
             HR = sfit$conf.int[1, 1], CI_low = sfit$conf.int[1, 3], CI_high = sfit$conf.int[1, 4],
             z = sfit$coefficients[1, "z"], p = sfit$coefficients[1, 5], concordance = sfit$concordance[1],
             schoenfeld_term_p = ph_term, schoenfeld_global_p = ph_glob, AIC = AIC(cfit))
}
cox_list <- list()
for (st in c("ALL","Rad_YES","Rad_NO","SCC","ADC")) {
  dsub <- switch(st, ALL = ztcga, Rad_YES = ztcga[radiation_therapy=="YES"], Rad_NO = ztcga[radiation_therapy=="NO"], SCC = ztcga[hist_grp=="SCC"], ADC = ztcga[hist_grp=="ADC"])
  for (v in all_eval_vars) { cox_list[[length(cox_list)+1]] <- run_cox(dsub, "OS.time", "OS", v, paste0("TCGA_", st)); cox_list[[length(cox_list)+1]] <- run_cox(dsub, "PFI.time", "PFI", v, paste0("TCGA_", st)) }
}
adj_base <- "age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + scale(Prolif_Core) + scale(CAF_Marker)"
adj_mac  <- paste0(adj_base, " + scale(Mac_Marker)")
adj_pur  <- paste0(adj_mac, " + ABSOLUTE_purity + ABSOLUTE_ploidy")
adj_j11  <- paste0(adj_pur, " + scale(MYC_NoOverlap) + scale(ROS_Antiox) + scale(ISR11_NoOverlap)")
adj_j10  <- paste0(adj_pur, " + scale(MYC_NoOverlap) + scale(ROS_Antiox) + scale(ISR10_StrictDisjoint)")
adj_j11h <- paste0(adj_j11, " + scale(Hypoxia_NoOverlap)")
for (v in c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","mTORC1_Spec","mTORC2_Core","Mtx_Mac","Mtx_Epi","mTOR_Mtx_Div","mTOR_MacMarker_Div","Mtx_Balance")) {
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "OS.time", "OS", v, "TCGA_BaseMV", adj_base)
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "PFI.time", "PFI", v, "TCGA_BaseMV", adj_base)
  if (v != "mTOR_MacMarker_Div") {
    cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "OS.time", "OS", v, "TCGA_BaseMV_plus_Mac", adj_mac)
    cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "PFI.time", "PFI", v, "TCGA_BaseMV_plus_Mac", adj_mac)
    cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "OS.time", "OS", v, "TCGA_ABSOLUTE_PurityPloidy", adj_pur)
    cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "PFI.time", "PFI", v, "TCGA_ABSOLUTE_PurityPloidy", adj_pur)
  }
}
for (v in c("mTORC1_MetabCore","mTOR_Mtx_Div","mTOR_Glyco5","mTOR_Lipo8")) {
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga[OS.time>0], "OS.time", "OS", v, "TCGA_NonZeroFollowUp", adj_mac)
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga[PFI.time>0], "PFI.time", "PFI", v, "TCGA_NonZeroFollowUp", adj_mac)
  for (cp in c("MYC_NoOverlap","ROS_Antiox","ISR11_NoOverlap","ISR10_StrictDisjoint","Hypoxia_NoOverlap","Hypoxia_X10_C7orf68")) {
    cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "OS.time", "OS", v, paste0("TCGA_SingleCompete_", cp), paste0(adj_mac, " + scale(", cp, ")"))
    cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "PFI.time", "PFI", v, paste0("TCGA_SingleCompete_", cp), paste0(adj_mac, " + scale(", cp, ")"))
  }
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "OS.time", "OS", v, "TCGA_TrueJoint_ABSOLUTE_MYC_ROS_ISR11", adj_j11)
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "PFI.time", "PFI", v, "TCGA_TrueJoint_ABSOLUTE_MYC_ROS_ISR11", adj_j11)
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "OS.time", "OS", v, "TCGA_TrueJoint_ABSOLUTE_MYC_ROS_ISR10", adj_j10)
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "PFI.time", "PFI", v, "TCGA_TrueJoint_ABSOLUTE_MYC_ROS_ISR10", adj_j10)
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "OS.time", "OS", v, "TCGA_TrueJoint_ABSOLUTE_MYC_ROS_ISR11_Hypoxia", adj_j11h)
  cox_list[[length(cox_list)+1]] <- run_cox(ztcga, "PFI.time", "PFI", v, "TCGA_TrueJoint_ABSOLUTE_MYC_ROS_ISR11_Hypoxia", adj_j11h)
}
for (v in setdiff(all_eval_vars, c("amp3q_z","Mtx_Mac_residMac","Hypoxia_X10_C7orf68","Mtx_Epi_31_CCDC109A"))) {
  cox_list[[length(cox_list)+1]] <- run_cox(z44, "dfs_time", "dfs_event", v, "GSE44001_Univariable")
}
for (v in c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mtx_Mac","Mtx_Epi","mTOR_Mtx_Div","mTOR_MacMarker_Div","Mac_Marker","Mtx_Balance")) {
  cox_list[[length(cox_list)+1]] <- run_cox(z44, "dfs_time", "dfs_event", v, "GSE44001_Multivariable", "stage_grp + diam + scale(CAF_Marker) + scale(Prolif_Core) + scale(global_mean)")
}
cox_dt <- rbindlist(cox_list, fill = TRUE)
orig12 <- c("mTORC1_MetabCore","Mtx_Mac","Mtx_Epi","mTOR_Mtx_Div","Mtx_Balance","Mtx_Strict_Up54","Mac_Marker","CAF_Marker","Prolif_Core","amp3q_z","Mtx_Mac_residMac","Legacy_UpMinusDown43")
cox_dt[adj == "Univariable" & stratum %in% c("TCGA_ALL","GSE44001_Univariable") & module %in% orig12, fdr_orig12 := p.adjust(p, "BH"), by = .(stratum, endpoint)]
fwrite(cox_dt, file.path(P$res_dir, "04_cox_survival_models.tsv"), sep = "\t")

# Stacked Correlated-Endpoint Cox (with FIXED named-term cox.zph(terms=FALSE) & logged ExpWeightBoot2000 warnings!)
fit_stacked_cox <- function(dt_in, score_col, hyp_col, cov_rhs, horizon_days = Inf, scale_within_subset = FALSE, label = "", run_exp_boot = FALSE) {
  vars_req <- unique(c("sample", "OS.time", "OS", "PFI.time", "PFI", score_col, hyp_col, all.vars(as.formula(paste("~", cov_rhs)))))
  d <- copy(dt_in)
  if (!scale_within_subset) { d[, `:=`(S_z = as.numeric(scale(get(score_col))), X_z = as.numeric(scale(get(hyp_col))))]; d <- d[complete.cases(d[, ..vars_req])] }
  else { d <- d[complete.cases(d[, ..vars_req])]; d[, `:=`(S_z = as.numeric(scale(get(score_col))), X_z = as.numeric(scale(get(hyp_col))))] }
  sd_n_lbl <- if (!scale_within_subset) sprintf("Full_Cohort_n%d_SD", nrow(dt_in)) else sprintf("Within_Subset_n%d_SD", nrow(d))
  score_sd_used <- if (!scale_within_subset) sd(dt_in[[score_col]], na.rm = TRUE) else sd(d[[score_col]], na.rm = TRUE)
  hyp_sd_used   <- if (!scale_within_subset) sd(dt_in[[hyp_col]], na.rm = TRUE) else sd(d[[hyp_col]], na.rm = TRUE)
  if (is.finite(horizon_days)) { d[, `:=`(OS = ifelse(OS.time > horizon_days, 0L, OS), OS.time = pmin(OS.time, horizon_days), PFI = ifelse(PFI.time > horizon_days, 0L, PFI), PFI.time = pmin(PFI.time, horizon_days))] }
  X_cov <- model.matrix(as.formula(paste("~ S_z + X_z +", cov_rhs)), data = d)[, -1, drop = FALSE]
  p <- ncol(X_cov); Z <- matrix(0, nrow(X_cov), p); W <- rbind(cbind(X_cov, Z), cbind(Z, X_cov))
  colnames(W) <- c(paste0("OS_", colnames(X_cov)), paste0("PFI_", colnames(X_cov)))
  long_dt <- data.table(id = rep(d$sample, 2), ep = rep(c("OS", "PFI"), each = nrow(d)), time = c(d$OS.time, d$PFI.time), status = c(d$OS, d$PFI))
  fit_st <- coxph(Surv(time, status) ~ W + strata(ep), cluster = id, data = long_dt)
  fit_os <- coxph(Surv(OS.time, OS) ~ X_cov, data = d); fit_pfi <- coxph(Surv(PFI.time, PFI) ~ X_cov, data = d)
  b <- coef(fit_st); V <- vcov(fit_st)
  zph_os  <- tryCatch(cox.zph(fit_os,  terms = FALSE)$table, error = function(e) NULL)
  zph_pfi <- tryCatch(cox.zph(fit_pfi, terms = FALSE)$table, error = function(e) NULL)
  w_c <- function(cv) { e <- sum(cv*b); s <- sqrt(drop(t(cv)%*%V%*%cv)); c(HR=exp(e), lo=exp(e-1.96*s), hi=exp(e+1.96*s), p=2*pnorm(-abs(e/s))) }
  c_S <- rep(0, 2*p); c_S[1] <- 1; c_S[p+1] <- -1; c_X <- rep(0, 2*p); c_X[2] <- 1; c_X[p+2] <- -1; c_dd <- c_X - c_S
  L2 <- rbind(c_S, c_X); d2 <- drop(L2 %*% b); p_2df <- pchisq(drop(t(d2) %*% solve(L2 %*% V %*% t(L2)) %*% d2), 2, lower.tail = FALSE)
  eb_lo <- NA_real_; eb_hi <- NA_real_; eb_d_lo <- NA_real_; eb_d_hi <- NA_real_; w_os_n <- NA_integer_; w_pf_n <- NA_integer_
  if (run_exp_boot) {
    set.seed(20261219); w_os_n <- 0L; w_pf_n <- 0L
    eb <- replicate(2000, {
      we <- rexp(nrow(d), 1); wo <- FALSE; wp <- FALSE
      fo <- withCallingHandlers(coxph(Surv(OS.time, OS) ~ X_cov, data = d, weights = we), warning = function(x) { wo <<- TRUE; invokeRestart("muffleWarning") })
      fp <- withCallingHandlers(coxph(Surv(PFI.time, PFI) ~ X_cov, data = d, weights = we), warning = function(x) { wp <<- TRUE; invokeRestart("muffleWarning") })
      if (wo) w_os_n <<- w_os_n + 1L; if (wp) w_pf_n <<- w_pf_n + 1L
      (coef(fo)[2] - coef(fo)[1]) - (coef(fp)[2] - coef(fp)[1])
    })
    eb_lo   <- unname(exp(quantile(eb, 0.025))); eb_hi   <- unname(exp(quantile(eb, 0.975)))
    eb_d_lo <- unname(quantile(exp(eb), 0.025)); eb_d_hi <- unname(quantile(exp(eb), 0.975))
  }
  rS <- w_c(c_S); rX <- w_c(c_X); rDD <- w_c(c_dd)
  data.table(
    analysis_status = "Exploratory_PostHoc_Stacked_Stratified_CorrelatedEndpoint_ClusterRobust_Cox",
    model_label = label, hypoxia_var = hyp_col,
    standardization = ifelse(scale_within_subset, "Within_Analysis_Subset_SD", "Full_Cohort_n302_SD"),
    sd_scale_label = sd_n_lbl, score_sd_used = score_sd_used, hyp_sd_used = hyp_sd_used,
    score = score_col, horizon = ifelse(is.finite(horizon_days), sprintf("AdminCensored_%.0fy", horizon_days / 365.25), "Full_FollowUp"),
    n_patients = nrow(d), OS_events = sum(d$OS), PFI_events = sum(d$PFI),
    OS_HR_Score = exp(b[1]), OS_CI_low_Score = summary(fit_os)$conf.int[1, 3], OS_CI_high_Score = summary(fit_os)$conf.int[1, 4], OS_p_Score = summary(fit_os)$coefficients[1, 5],
    PFI_HR_Score = exp(b[p+1]), PFI_CI_low_Score = summary(fit_pfi)$conf.int[1, 3], PFI_CI_high_Score = summary(fit_pfi)$conf.int[1, 4], PFI_p_Score = summary(fit_pfi)$coefficients[1, 5],
    OS_HR_Hypoxia = exp(b[2]), OS_CI_low_Hypoxia = summary(fit_os)$conf.int[2, 3], OS_CI_high_Hypoxia = summary(fit_os)$conf.int[2, 4], OS_p_Hypoxia = summary(fit_os)$coefficients[2, 5],
    PFI_HR_Hypoxia = exp(b[p+2]), PFI_CI_low_Hypoxia = summary(fit_pfi)$conf.int[2, 3], PFI_CI_high_Hypoxia = summary(fit_pfi)$conf.int[2, 4], PFI_p_Hypoxia = summary(fit_pfi)$coefficients[2, 5],
    Score_OS_over_PFI_HR = rS["HR"], Score_OS_over_PFI_CI_low = rS["lo"], Score_OS_over_PFI_CI_high = rS["hi"], Score_OS_over_PFI_p = rS["p"],
    Hypoxia_OS_over_PFI_HR = rX["HR"], Hypoxia_OS_over_PFI_CI_low = rX["lo"], Hypoxia_OS_over_PFI_CI_high = rX["hi"], Hypoxia_OS_over_PFI_p = rX["p"],
    Ratio_of_Ratios_HypOverScore_OS_vs_PFI = rDD["HR"], RoR_ClusterRobust_CI_low = rDD["lo"], RoR_ClusterRobust_CI_high = rDD["hi"], RoR_ClusterRobust_p = rDD["p"],
    RoR_ExpWeightBoot2000_CI_low = eb_lo, RoR_ExpWeightBoot2000_CI_high = eb_hi,
    RoR_ExpWeightBoot2000_DirectQuantile_low = eb_d_lo, RoR_ExpWeightBoot2000_DirectQuantile_high = eb_d_hi,
    ExpBoot_Warnings_OS = w_os_n, ExpBoot_Warnings_PFI = w_pf_n,
    Joint_2df_Endpoint_Equality_p = p_2df,
    zph_OS_Score_p = if (!is.null(zph_os)) zph_os["X_covS_z", "p"] else NA_real_,
    zph_PFI_Hypoxia_p = if (!is.null(zph_pfi)) zph_pfi["X_covX_z", "p"] else NA_real_,
    zph_OS_Global_p = if (!is.null(zph_os)) zph_os["GLOBAL", "p"] else NA_real_,
    zph_PFI_Global_p = if (!is.null(zph_pfi)) zph_pfi["GLOBAL", "p"] else NA_real_
  )
}

stacked_dt <- rbindlist(list(
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_NoOverlap",   adj_mac, Inf,        FALSE, "Primary_Base_plus_K_n295", TRUE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_NoOverlap",   adj_mac, Inf,        TRUE,  "Sensitivity_WithinSubsetSD_Base_plus_K_n295", TRUE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_NoOverlap",   adj_pur, Inf,        FALSE, "Sensitivity_Base_plus_K_ABSOLUTE_n283", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_NoOverlap",   adj_pur, Inf,        TRUE,  "Sensitivity_WithinSubsetSD_ABSOLUTE_n283", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_NoOverlap",   adj_j11, Inf,        FALSE, "Sensitivity_FullJoint14_ABSOLUTE_MYC_ROS_ISR11_n283", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_NoOverlap",   adj_mac, 5 * 365.25, FALSE, "Sensitivity_AdminCensor_5y_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_NoOverlap",   adj_mac, 3 * 365.25, FALSE, "Sensitivity_AdminCensor_3y_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTORC1_MetabCore",   "Hypoxia_NoOverlap",   adj_mac, Inf,        FALSE, "ScoreFamily_mTORC1_MetabCore_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Glyco5",        "Hypoxia_NoOverlap",   adj_mac, Inf,        FALSE, "ScoreFamily_mTOR_Glyco5_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Lipo8",         "Hypoxia_NoOverlap",   adj_mac, Inf,        FALSE, "ScoreFamily_mTOR_Lipo8_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_MacMarker_Div", "Hypoxia_NoOverlap",   adj_mac, Inf,        FALSE, "ScoreFamily_mTOR_MacMarker_Div_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_X10_C7orf68", adj_mac, Inf,        FALSE, "Alias_X10_C7orf68_D_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_X10_C7orf68", adj_pur, Inf,        FALSE, "Alias_X10_C7orf68_D_ABSOLUTE_n283", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Mtx_Div",       "Hypoxia_X10_C7orf68", adj_j11, Inf,        FALSE, "Alias_X10_C7orf68_D_FullJoint14_n283", FALSE),
  fit_stacked_cox(ztcga, "mTORC1_MetabCore",   "Hypoxia_X10_C7orf68", adj_mac, Inf,        FALSE, "Alias_X10_C7orf68_mTORC1_MetabCore_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Glyco5",        "Hypoxia_X10_C7orf68", adj_mac, Inf,        FALSE, "Alias_X10_C7orf68_Glyco5_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_Lipo8",         "Hypoxia_X10_C7orf68", adj_mac, Inf,        FALSE, "Alias_X10_C7orf68_Lipo8_Base_plus_K_n295", FALSE),
  fit_stacked_cox(ztcga, "mTOR_MacMarker_Div", "Hypoxia_X10_C7orf68", adj_mac, Inf,        FALSE, "Alias_X10_C7orf68_mTOR_MacMarker_Div_Base_plus_K_n295", FALSE)
))
fam5_mask <- stacked_dt$model_label %in% c("Primary_Base_plus_K_n295","ScoreFamily_mTORC1_MetabCore_Base_plus_K_n295",
                                           "ScoreFamily_mTOR_Glyco5_Base_plus_K_n295","ScoreFamily_mTOR_Lipo8_Base_plus_K_n295","ScoreFamily_mTOR_MacMarker_Div_Base_plus_K_n295")
fam5_x10_mask <- stacked_dt$model_label %in% c("Alias_X10_C7orf68_D_Base_plus_K_n295","Alias_X10_C7orf68_mTORC1_MetabCore_Base_plus_K_n295",
                                               "Alias_X10_C7orf68_Glyco5_Base_plus_K_n295","Alias_X10_C7orf68_Lipo8_Base_plus_K_n295","Alias_X10_C7orf68_mTOR_MacMarker_Div_Base_plus_K_n295")
stacked_dt[fam5_mask, RoR_q_5ScoreFamily_BH := p.adjust(RoR_ClusterRobust_p, "BH")]
stacked_dt[fam5_x10_mask, RoR_q_5ScoreFamily_BH := p.adjust(RoR_ClusterRobust_p, "BH")]
fwrite(stacked_dt, file.path(P$res_dir, "04_tcga_stacked_cox_endpoint_dissociation.tsv"), sep = "\t")

# Direct Same-Patient Lipo8 vs Glyco5 (Separate & Joint) for Figure 4A & Text!
d295_sub <- copy(ztcga)[complete.cases(ztcga[, .(sample, OS.time, OS, PFI.time, PFI, age_at_initial_pathologic_diagnosis, stage_bin, hist_grp, Prolif_Core, CAF_Marker, Mac_Marker, mTOR_Lipo8, mTOR_Glyco5, Hypoxia_NoOverlap)])]
d295_sub[, `:=`(zL = as.numeric(scale(ztcga$mTOR_Lipo8))[match(sample, ztcga$sample)],
                zG = as.numeric(scale(ztcga$mTOR_Glyco5))[match(sample, ztcga$sample)],
                zX = as.numeric(scale(ztcga$Hypoxia_NoOverlap))[match(sample, ztcga$sample)],
                zD = as.numeric(scale(ztcga$mTOR_Mtx_Div))[match(sample, ztcga$sample)])]
mk_j <- function(rhs) { X <- model.matrix(as.formula(paste("~", rhs)), data = d295_sub)[, -1, drop = FALSE]; list(fo=coxph(Surv(OS.time,OS)~X, data=d295_sub), fp=coxph(Surv(PFI.time,PFI)~X, data=d295_sub), p=ncol(X)) }
mL <- mk_j(paste("zL + zX +", adj_mac)); mG <- mk_j(paste("zG + zX +", adj_mac)); mJ <- mk_j(paste("zL + zG + zX +", adj_mac))
U4 <- cbind(residuals(mL$fo,"dfbeta"), residuals(mL$fp,"dfbeta"), residuals(mG$fo,"dfbeta"), residuals(mG$fp,"dfbeta"))
V4 <- crossprod(U4); b4 <- c(coef(mL$fo), coef(mL$fp), coef(mG$fo), coef(mG$fp))
cs <- rep(0, length(b4)); cs[c(2,1,mL$p+2,mL$p+1,2*mL$p+2,2*mL$p+1,3*mL$p+2,3*mL$p+1)] <- c(1,-1,-1,1,-1,1,1,-1)
es <- sum(cs*b4); ss <- sqrt(drop(t(cs)%*%V4%*%cs))
UJ <- cbind(residuals(mJ$fo,"dfbeta"), residuals(mJ$fp,"dfbeta")); VJ <- crossprod(UJ); bJ <- c(coef(mJ$fo), coef(mJ$fp))
cj <- rep(0, length(bJ)); cj[c(1,2,mJ$p+1,mJ$p+2)] <- c(-1,1,1,-1)
ej <- sum(cj*bJ); sj <- sqrt(drop(t(cj)%*%VJ%*%cj))
direct_lg_dt <- data.table(
  comparison = c("Separate_R_Lipo8_over_Glyco5_n295", "JointEntry_R_Lipo8_over_Glyco5_n295"),
  ratio = c(exp(es), exp(ej)), ci_low = c(exp(es - 1.96*ss), exp(ej - 1.96*sj)), ci_high = c(exp(es + 1.96*ss), exp(ej + 1.96*sj)),
  p_value = c(2*pnorm(-abs(es/ss)), 2*pnorm(-abs(ej/sj)))
)
fwrite(direct_lg_dt, file.path(P$res_dir, "04_tcga_direct_lipo8_vs_glyco5_ror.tsv"), sep = "\t")

# Complete 17-Spec Time-Varying log-RoR Audit (incl. shared_pooled_event_rank),
# Exact Denominator Chain (295->284->274/260), Jackknife LOO Warning Audit,
# Piecewise 1/2/3y Splits, & 500-Draw Patient Bootstrap (100% self-contained!)
d295_tv <- copy(ztcga)[complete.cases(ztcga[, .(sample, OS.time, OS, PFI.time, PFI, age_at_initial_pathologic_diagnosis, stage_bin, hist_grp, Prolif_Core, CAF_Marker, Mac_Marker, mTOR_Mtx_Div, Hypoxia_NoOverlap, Hypoxia_X10_C7orf68)])]
d295_tv[, `:=`(D=as.numeric(scale(mTOR_Mtx_Div)), X=as.numeric(scale(Hypoxia_NoOverlap)), X10=as.numeric(scale(Hypoxia_X10_C7orf68)),
               age=age_at_initial_pathologic_diagnosis, late=as.numeric(stage_bin=="III_IV"), h2=as.integer(hist_grp=="SCC"),
               P=as.numeric(scale(Prolif_Core)), C=as.numeric(scale(CAF_Marker)), K=as.numeric(scale(Mac_Marker)),
               u=ABSOLUTE_purity, v=ABSOLUTE_ploidy, MY=as.numeric(scale(MYC_NoOverlap)), ROS=as.numeric(scale(ROS_Antiox)), ISR=as.numeric(scale(ISR11_NoOverlap)))]
setorder(d295_tv, sample)
d284_tv <- d295_tv[OS.time > 0 & PFI.time > 0]
stopifnot(nrow(d295_tv) == 295L, nrow(d284_tv) == 284L)

fit_tv_spec <- function(k, split_yr = NA_real_) {
  q <- if (k %in% 12:13) as.data.frame(d284_tv[!is.na(u) & !is.na(v)]) else as.data.frame(d284_tv)
  if (k %in% 14:16) q$X <- q$X10
  h <- if (k %in% c(4, 16) || !is.na(split_yr)) "h2" else if (k == 5) NULL else "hist_grp"
  adj <- c("D","X","age","late", h, "P","C","K", if (k %in% 12:13) c("u","v"), if (k == 13) c("MY","ROS","ISR"))
  A <- model.matrix(reformulate(adj), q)[, -1]
  tau <- if (k == 10) 5 else if (k == 11) 3 else Inf
  chang <- c("D","X", if (k %in% c(2, 3, 15)) c("K","late"), if (k == 3) c("age","P","C"))
  common_t <- sort(unique(c(q$OS.time[q$OS==1L], q$PFI.time[q$PFI==1L])))
  f_ep <- function(ep) {
    tv <- q[[paste0(ep, ".time")]]; ev <- q[[ep]]
    ev_t <- sort(unique(tv[ev == 1L & tv <= tau * 365.25]))
    idx <- which(outer(tv, ev_t, ">="), arr.ind = TRUE)
    ii <- idx[, 1]; jj <- idx[, 2]; tm <- ev_t[jj]; yr <- tm / 365.25
    st <- as.numeric(ev[ii] == 1L & tv[ii] == tm)
    y <- Surv(jj - 1, jj, st)
    g <- if (!is.na(split_yr)) as.numeric(yr > split_yr) else if (k == 6) log(yr + 0.5) else if (k == 7) yr else if (k == 8) sqrt(yr) else
         if (k %in% c(9, 16)) (jj - 0.5) / length(ev_t) else if (k == 17) (match(tm, common_t) - 0.5) / length(common_t) else log(yr)
    B <- cbind(A[ii, , drop = FALSE], A[ii, chang, drop = FALSE] * g)
    nw <- 0L
    if (k == 5) {
      hh <- q$hist_grp[ii]
      fit <- withCallingHandlers(coxph(y ~ B + strata(hh), ties = "efron"),
                                 warning = function(w) { nw <<- nw + 1L; invokeRestart("muffleWarning") })
      # True stratum-matched event risk set (exclude global-time slices where that stratum has no event)
      ev_key <- paste(jj, hh, sep = "|")
      active_keys <- unique(ev_key[st == 1])
      event_risk_ids <- unique(ii[ev_key %in% active_keys])
    } else {
      fit <- withCallingHandlers(coxph(y ~ B, ties = "efron"),
                                 warning = function(w) { nw <<- nw + 1L; invokeRestart("muffleWarning") })
      event_risk_ids <- unique(ii)
    }
    U <- rowsum(unname(residuals(fit, type = "dfbeta")), ii)
    R <- matrix(0, nrow(q), ncol(B)); R[as.integer(rownames(U)), ] <- U
    vv <- c(1:2, ncol(A) + 1:2)
    list(b = unname(coef(fit)[vv]), I = R[, vv], risk_ids = unique(ii), event_risk_ids = event_risk_ids, ev = fit$nevent, nw = nw)
  }
  o <- f_ep("OS"); p <- f_ep("PFI"); bd <- o$b - p$b; Ud <- o$I - p$I
  # Dynamically count leave-one-patient-out convergence warnings for headline specs (no hardcoding!)
  loo_warn <- NA_integer_
  if (is.na(split_yr) && k %in% c(1L, 4L, 10L, 11L)) {
    loo_warn <- 0L
    for (ep_loo in c("OS", "PFI")) {
      tv_l <- q[[paste0(ep_loo, ".time")]]; ev_l <- q[[ep_loo]]
      ev_tl <- sort(unique(tv_l[ev_l == 1L & tv_l <= tau * 365.25]))
      idxl <- which(outer(tv_l, ev_tl, ">="), arr.ind = TRUE)
      iil <- idxl[, 1]; jjl <- idxl[, 2]; tml <- ev_tl[jjl]; yrl <- tml / 365.25
      stl <- as.numeric(ev_l[iil] == 1L & tv_l[iil] == tml)
      Bl <- cbind(A[iil, , drop = FALSE], A[iil, chang, drop = FALSE] * log(yrl))
      for (drop_i in seq_len(nrow(q))) {
        keep_r <- iil != drop_i
        j_kept <- jjl[keep_r]; st_kept <- stl[keep_r]
        if (sum(st_kept) == 0L) next
        nw_i <- 0L
        withCallingHandlers(
          coxph(Surv(j_kept - 1, j_kept, st_kept) ~ Bl[keep_r, , drop = FALSE], ties = "efron"),
          warning = function(w) { nw_i <<- nw_i + 1L; invokeRestart("muffleWarning") }
        )
        if (nw_i > 0L) loo_warn <- loo_warn + 1L
      }
    }
  }
  eff <- function(L) { es <- sum(L * bd); se <- sqrt(sum((Ud %*% L)^2)); c(es = es, se = se, ex = exp(es), lo = exp(es - 1.96*se), hi = exp(es + 1.96*se), pv = 2*pnorm(-abs(es/se))) }
  ev_s <- eff(c(0, 0, -1, 1))
  if (!is.na(split_yr)) {
    er <- eff(c(-1, 1, 0, 0)); lt <- eff(c(-1, 1, -1, 1))
    return(data.table(analysis_type=sprintf("Piecewise_Split_%gy", split_yr), split_yr=split_yr,
                      early_RoR=unname(er["ex"]), late_RoR=unname(lt["ex"]),
                      late_over_early_ratio=unname(ev_s["ex"]), ci_low=unname(ev_s["lo"]), ci_high=unname(ev_s["hi"]), p_value=unname(ev_s["pv"]),
                      n_boot=NA_integer_, warn_OS=o$nw, warn_PFI=p$nw))
  }
  lbls17 <- c("Base_logt_hist3","Plus_K_stage_logt","AllContinuousCov_logt","Base_logt_hist2_NoSepWarn","StrataByHist_logt",
              "Bounded_log_t_plus_0.5","Linear_t_years","Sqrt_t_years","Endpoint_EventRank",
              "AdminCensor_5y_logt","AdminCensor_3y_logt","Plus_ABSOLUTE_n283_logt",
              "FullJoint14_n283_logt","X10_C7orf68_logt","X10_Plus_K_stage_logt",
              "X10_Hist2_Endpoint_EventRank","SharedPooled_EventRank")
  tnames17 <- c("log(t)","log(t)","log(t)","log(t)","log(t)","log(t+0.5)","linear_t","sqrt(t)","endpoint_event_rank",
                "log(t)","log(t)","log(t)","log(t)","log(t)","log(t)","endpoint_event_rank","shared_pooled_event_rank")
  data.table(model_label = lbls17[k], time_transform = tnames17[k], tau_yr = tau,
             hist_spec = if (is.null(h)) "strata(hist_grp)" else h,
             n_initial = if (k %in% 12:13) 283L else 295L, n_pos_followup = nrow(q),
             n_risk_OS = length(o$event_risk_ids), n_risk_PFI = length(p$event_risk_ids), n_risk_union = length(union(o$event_risk_ids, p$event_risk_ids)),
             n_expanded_risk_OS = length(o$risk_ids), n_expanded_risk_PFI = length(p$risk_ids), n_expanded_risk_union = length(union(o$risk_ids, p$risk_ids)),
             events_OS = as.integer(o$ev), events_PFI = as.integer(p$ev),
             slope_logRoR = unname(ev_s["es"]), se_cluster = unname(ev_s["se"]),
             exp_slope = unname(ev_s["ex"]), ci_low = unname(ev_s["lo"]), ci_high = unname(ev_s["hi"]), p_slope = unname(ev_s["pv"]),
             n_warnings_orig = as.integer(o$nw + p$nw),
             n_warnings_loo_jackknife = loo_warn)
}
tv_dt <- rbindlist(lapply(1:17, fit_tv_spec))
fwrite(tv_dt, file.path(P$res_dir, "04_tcga_time_varying_ror_audit.tsv"), sep = "\t")

# 500-draw patient bootstrap (hist_2, log[t]) + 1/2/3y splits
one_tv_b <- function(ix) {
  w <- d284_tv[ix, ]; Xm <- model.matrix(~ D + X + age + late + h2 + P + C + K, w)[, -1]
  fe <- function(ep) { Dv <- w$D; Xv <- w$X; nw <- 0L
    ff <- withCallingHandlers(coxph(Surv(w[[paste0(ep,".time")]], w[[ep]]) ~ Xm + tt(Dv) + tt(Xv), tt=function(x,t,...) x*log(t/365.25)),
                              warning=function(wg){ nw <<- 1L; invokeRestart("muffleWarning") })
    c(diff(tail(unname(coef(ff)), 2)), nw) }
  o <- fe("OS"); p <- fe("PFI"); c(o[1]-p[1], o[2], p[2])
}
set.seed(20261220); bt_tv <- replicate(500L, one_tv_b(sample.int(nrow(d284_tv), replace = TRUE)))
bt_tv_row <- data.table(analysis_type="Boot500_hist2_logt", split_yr=NA_real_,
                        early_RoR=NA_real_, late_RoR=NA_real_,
                        late_over_early_ratio=exp(median(bt_tv[1,])),
                        ci_low=exp(quantile(bt_tv[1,], 0.025)), ci_high=exp(quantile(bt_tv[1,], 0.975)),
                        p_value=NA_real_, n_boot=500L, warn_OS=as.integer(sum(bt_tv[2,])), warn_PFI=as.integer(sum(bt_tv[3,])))
tv_split_dt <- rbind(rbindlist(lapply(c(1, 2, 3), function(sy) fit_tv_spec(4L, sy))), bt_tv_row)
fwrite(tv_split_dt, file.path(P$res_dir, "04_tcga_time_varying_boot500_and_splits.tsv"), sep = "\t")

# PH-Free IPCW-RMST (n=284 after excluding 11 zero-time censors; exports positive weights & exact Kish ESS)
rmst_ipcw <- function(tau_yr, B = 1000, seed = 301) {
  td <- tau_yr * 365.25; d <- copy(d295_sub)[OS.time > 0 & PFI.time > 0]
  d[, `:=`(D_z = as.numeric(scale(mTOR_Mtx_Div)), X_z = as.numeric(scale(Hypoxia_NoOverlap)))]
  est_one <- function(df, diagnostic = FALSE) {
    ep_f <- function(tv, ev) {
      y <- pmin(tv, td)/365.25; oi <- as.integer((tv<=td & ev==1L)|(tv>=td))
      sf <- survfit(Surv(tv, 1L-ev)~1); gi <- findInterval(ifelse(tv>=td, td, tv)-1e-8, sf$time)
      w <- oi / ifelse(gi==0, 1.0, pmax(sf$surv[pmax(gi,1)], 0.05))
      if (diagnostic) return(c(positive = sum(w > 0), ESS = sum(w)^2 / sum(w^2)))
      -coef(lm(y ~ D_z + X_z + age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + scale(Prolif_Core) + scale(CAF_Marker) + scale(Mac_Marker), data=df, weights=w))[c("D_z","X_z")]
    }
    lo <- ep_f(df$OS.time, df$OS); lp <- ep_f(df$PFI.time, df$PFI)
    if (diagnostic) return(list(positive_OS = as.integer(round(unname(lo[1]))),
                                positive_PFI = as.integer(round(unname(lp[1]))),
                                ESS_OS = unname(lo[2]), ESS_PFI = unname(lp[2])))
    c(OS_loss_D = unname(lo[1]), OS_loss_X = unname(lo[2]), PFI_loss_D = unname(lp[1]), PFI_loss_X = unname(lp[2]), DiD_years = unname((lo[2]-lo[1])-(lp[2]-lp[1])))
  }
  pt <- est_one(d); set.seed(seed); bt <- replicate(B, est_one(d[sample.int(nrow(d), replace=TRUE)]))
  ci <- t(apply(bt, 1, quantile, c(0.025, 0.975))); se <- apply(bt, 1, sd)
  diag0 <- est_one(d, diagnostic = TRUE)
  stopifnot(all(is.finite(unlist(diag0))), diag0$ESS_OS <= diag0$positive_OS, diag0$ESS_PFI <= diag0$positive_PFI)
  data.table(positive_OS = diag0$positive_OS, positive_PFI = diag0$positive_PFI,
             ESS_OS = diag0$ESS_OS, ESS_PFI = diag0$ESS_PFI,
             tau_years = tau_yr, n = nrow(d), quantity = names(pt), est_years = pt, boot_se = se, ci_low = ci[,1], ci_high = ci[,2], p_wald = 2*pnorm(-abs(pt/se)))
}
fwrite(rbind(rmst_ipcw(3, 1000, 301), rmst_ipcw(5, 1000, 302)), file.path(P$res_dir, "04_tcga_ipcw_rmst_audit.tsv"), sep = "\t")

# Symmetric Hypoxia vs Score Endpoint-Dissociation Table
sym_hyp_rows <- list()
for (ep in c("OS", "PFI")) {
  for (w in c("mTORC1_MetabCore","mTOR_Mtx_Div","mTOR_Glyco5","mTOR_Lipo8","mTOR_MacMarker_Div")) {
    for (m_nm in c("Base_plus_K_n295","Base_plus_K_ABSOLUTE_n283","FullJoint14_ABSOLUTE_MYC_ROS_ISR11_n283")) {
      cov_s <- switch(m_nm, Base_plus_K_n295 = adj_mac, Base_plus_K_ABSOLUTE_n283 = adj_pur, FullJoint14_ABSOLUTE_MYC_ROS_ISR11_n283 = adj_j11)
      cf <- coxph(as.formula(sprintf("Surv(%s.time, %s) ~ scale(%s) + scale(Hypoxia_NoOverlap) + %s", ep, ep, w, cov_s)), data = ztcga); sf <- summary(cf)
      sym_hyp_rows[[length(sym_hyp_rows)+1]] <- data.table(endpoint=ep, model_scope=m_nm, primary_term=w, n=sf$n, events=sf$nevent, df_slopes=length(coef(cf)),
        primary_effect_ratio=sf$conf.int[1,1], primary_ci_low=sf$conf.int[1,3], primary_ci_high=sf$conf.int[1,4], primary_p=sf$coefficients[1,5],
        hypoxia_effect_ratio=sf$conf.int[2,1], hypoxia_ci_low=sf$conf.int[2,3], hypoxia_ci_high=sf$conf.int[2,4], hypoxia_p=sf$coefficients[2,5])
    }
  }
}
sub_o <- copy(ztcga)[!is.na(resp_bin)][, nonCR := as.integer(resp_bin == "nonCR")]
for (w in c("mTORC1_MetabCore","mTOR_Mtx_Div","mTOR_Glyco5","mTOR_Lipo8")) {
  for (m_nm in c("PreTreatment_Base_n208","PreTreatment_Base_plus_K_n208","PreTreatment_Base_plus_K_ABSOLUTE_n200")) {
    cov_s <- switch(m_nm, PreTreatment_Base_n208 = adj_base, PreTreatment_Base_plus_K_n208 = adj_mac, PreTreatment_Base_plus_K_ABSOLUTE_n200 = adj_pur)
    gf <- glm(as.formula(sprintf("nonCR ~ scale(%s) + scale(Hypoxia_NoOverlap) + %s", w, cov_s)), data=sub_o, family=binomial()); sg <- summary(gf)$coefficients
    sym_hyp_rows[[length(sym_hyp_rows)+1]] <- data.table(endpoint="nonCR_Logit", model_scope=m_nm, primary_term=w, n=nobs(gf), events=sum(gf$y), df_slopes=nrow(sg)-1L,
      primary_effect_ratio=exp(sg[2,1]), primary_ci_low=exp(sg[2,1]-1.96*sg[2,2]), primary_ci_high=exp(sg[2,1]+1.96*sg[2,2]), primary_p=sg[2,4],
      hypoxia_effect_ratio=exp(sg[3,1]), hypoxia_ci_low=exp(sg[3,1]-1.96*sg[3,2]), hypoxia_ci_high=exp(sg[3,1]+1.96*sg[3,2]), hypoxia_p=sg[3,4])
  }
}
fwrite(rbindlist(sym_hyp_rows), file.path(P$res_dir, "04_tcga_symmetric_hypoxia_dissociation.tsv"), sep = "\t")

# 5. Primary Therapy Response ROC, DeLong, Logit, & UNIFIED 208-SD Two-Stage Bootstrap IPW (w/ Diagnostics!)
roc_vars <- c("mTORC1_MetabCore","mTOR_Glyco5","mTOR_Lipo8","Mtx_Mac","Mtx_Epi","mTOR_Mtx_Div","mTOR_MacMarker_Div","Mtx_Balance","Mac_Marker","CAF_Marker","Prolif_Core","Hypoxia_NoOverlap","Mtx_Strict_Up54")
resp_dt <- rbindlist(lapply(roc_vars, function(v) {
  cr_v <- sub_o[nonCR==0][[v]]; nc_v <- sub_o[nonCR==1][[v]]; dir_v <- if (v %in% c("Mtx_Mac","Mac_Marker")) ">" else "<"
  roc_obj <- suppressMessages(roc(sub_o$nonCR, sub_o[[v]], levels = c(0, 1), direction = dir_v, quiet = TRUE)); ci_auc <- as.numeric(ci.auc(roc_obj))
  data.table(module=v, n_CR=length(cr_v), n_nonCR=length(nc_v), mean_CR=mean(cr_v), mean_nonCR=mean(nc_v),
             diff_nonCR_minus_CR=mean(nc_v)-mean(cr_v), wilcox_p=wilcox.test(nc_v,cr_v)$p.value, ROC_AUC=as.numeric(auc(roc_obj)), AUC_CI_low=ci_auc[1], AUC_CI_high=ci_auc[3])
}))[, fdr_all := p.adjust(wilcox_p, "BH")]
fwrite(resp_dt, file.path(P$res_dir, "04_tcga_primary_therapy_response.tsv"), sep = "\t")

delong_one <- function(dset, ycol, scope_lbl) {
  rD <- roc(dset[[ycol]], dset$mTOR_Mtx_Div, levels=c(0,1), direction="<", quiet=TRUE)
  rH <- roc(dset[[ycol]], dset$mTOR_MacMarker_Div, levels=c(0,1), direction="<", quiet=TRUE)
  rA <- roc(dset[[ycol]], dset$mTORC1_MetabCore, levels=c(0,1), direction="<", quiet=TRUE)
  tDH <- roc.test(rD, rH, paired=TRUE, method="delong"); tDA <- roc.test(rD, rA, paired=TRUE, method="delong")
  rbind(
    data.table(scope=scope_lbl, comparison="D_minus_H", n=nrow(dset), events=sum(dset[[ycol]]), spearman_rho_DH=cor(dset$mTOR_Mtx_Div, dset$mTOR_MacMarker_Div, method="spearman"),
               AUC_primary=as.numeric(auc(rD)), AUC_comparator=as.numeric(auc(rH)), delta_AUC=as.numeric(auc(rD)-auc(rH)), ci_low=tDH$conf.int[1], ci_high=tDH$conf.int[2], p_value=tDH$p.value),
    data.table(scope=scope_lbl, comparison="D_minus_A", n=nrow(dset), events=sum(dset[[ycol]]), spearman_rho_DH=cor(dset$mTOR_Mtx_Div, dset$mTORC1_MetabCore, method="spearman"),
               AUC_primary=as.numeric(auc(rD)), AUC_comparator=as.numeric(auc(rA)), delta_AUC=as.numeric(auc(rD)-auc(rA)), ci_low=tDA$conf.int[1], ci_high=tDA$conf.int[2], p_value=tDA$p.value)
  )
}
sub_fc <- copy(ztcga)[!is.na(resp_first_course_bin)][, nonCR_fc := as.integer(resp_first_course_bin=="nonCR")]
fwrite(rbindlist(list(
  delong_one(sub_o, "nonCR", "PrimaryResponse_AllEvaluable_n210"),
  delong_one(sub_o[radiation_therapy=="YES"], "nonCR", "PrimaryResponse_RadYES_n147"),
  delong_one(sub_o[radiation_therapy=="YES" & grepl("platin", chemotherapy_regimen_type, ignore.case=TRUE)], "nonCR", "PrimaryResponse_RadYES_PlatinumRecorded_n83"),
  delong_one(sub_o[radiation_therapy=="NO"], "nonCR", "PrimaryResponse_RadNO_n58"),
  delong_one(sub_fc, "nonCR_fc", "FirstCourseOutcomeField_n216_Same210Plus6CR")
)), file.path(P$res_dir, "04_delong_paired_roc.tsv"), sep = "\t")

fit_logit_row <- function(dset, fml_str, term_idx, model_lbl, score_lbl) {
  f <- glm(as.formula(fml_str), data = dset, family = binomial()); cf <- summary(f)$coefficients
  data.table(model_group=model_lbl, evaluated_term=score_lbl, formula=fml_str, n=nobs(f), events=sum(f$y), df_slopes=nrow(cf)-1L,
             OR_per_SD=exp(cf[term_idx,1]), CI_low=exp(cf[term_idx,1]-1.96*cf[term_idx,2]), CI_high=exp(cf[term_idx,1]+1.96*cf[term_idx,2]), p_value=cf[term_idx,4], AIC=AIC(f))
}
b_str  <- "age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + Prolif_Core + CAF_Marker"
bk_str <- paste(b_str, "+ Mac_Marker"); bp_str <- paste(bk_str, "+ ABSOLUTE_purity + ABSOLUTE_ploidy")
sub_203 <- copy(sub_o)[radiation_therapy %in% c("YES","NO") & !is.na(stage_bin)]
logit_rows <- rbindlist(list(
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTOR_Mtx_Div) +", b_str), 2, "Primary_PreTreatment_Baseline_n208", "mTOR_Mtx_Div (D)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTOR_MacMarker_Div) +", b_str), 2, "Primary_PreTreatment_Baseline_n208", "mTOR_MacMarker_Div (H)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTORC1_MetabCore) +", b_str), 2, "Primary_PreTreatment_Baseline_n208", "mTORC1_MetabCore (A)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTOR_Mtx_Div) +", bk_str), 2, "PreTreatment_Plus_MacMarker_n208", "mTOR_Mtx_Div (D | K)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTOR_Mtx_Div) + scale(Hypoxia_NoOverlap) +", bk_str), 2, "PreTreatment_Plus_MacMarker_plus_Hypoxia_n208", "mTOR_Mtx_Div (D | K, Hypoxia)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTOR_Mtx_Div) + scale(Hypoxia_X10_C7orf68) +", bk_str), 2, "Alias_X10_C7orf68_Plus_MacMarker_plus_Hypoxia_n208", "mTOR_Mtx_Div (D | K, X10)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTORC1_MetabCore) +", bk_str), 2, "PreTreatment_Plus_MacMarker_n208", "mTORC1_MetabCore (A | K)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(Mtx_Mac) + mTORC1_MetabCore +", bk_str), 2, "PreTreatment_Incremental_M_given_AK_n208", "Mtx_Mac (M | A, K)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTOR_Mtx_Div) +", bp_str), 2, "Sensitivity_ABSOLUTE_PurityPloidy_n200", "mTOR_Mtx_Div (D | K, Purity, Ploidy)"),
  fit_logit_row(sub_o, paste("nonCR ~ scale(mTOR_Mtx_Div) + scale(Hypoxia_NoOverlap) +", bp_str), 2, "Sensitivity_ABSOLUTE_plus_Hypoxia_n200", "mTOR_Mtx_Div (D | K, Purity, Ploidy, Hypoxia)"),
  fit_logit_row(sub_203, paste("nonCR ~ scale(mTOR_Mtx_Div) +", bk_str), 2, "ConstantSample_n203_Baseline_plus_K", "mTOR_Mtx_Div (D | K, no rad)"),
  fit_logit_row(sub_203, paste("nonCR ~ scale(mTOR_Mtx_Div) +", bk_str, "+ radiation_therapy"), 2, "ConstantSample_n203_Baseline_plus_K_plus_Rad", "mTOR_Mtx_Div (D | K + rad)"),
  fit_logit_row(sub_203, "nonCR ~ scale(mTOR_Mtx_Div) + Mac_Marker + stage_bin + hist_grp + CAF_Marker + radiation_therapy", 2, "ConstantSample_n203_LegacyCovariates_plus_Rad", "mTOR_Mtx_Div (D | K + legacy + rad)")
))

# UNIFIED 208-SD & 210-SD separated response + IPW models (hist_grp & hist_2 dynamic bootstrap diagnostics!)
u_ipw <- copy(ztcga)[!is.na(stage_bin)]; u_ipw[, R_obs := as.integer(!is.na(resp_bin))]
pr_mod <- glm(R_obs ~ age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + Prolif_Core + CAF_Marker + mTOR_Mtx_Div, data = u_ipw, family = binomial())
v_208 <- copy(u_ipw)[R_obs == 1]
v_208[, `:=`(ipw_w = 1 / fitted(pr_mod)[u_ipw$R_obs == 1], Y = as.integer(resp_bin == "nonCR"),
             zD_208 = mTOR_Mtx_Div / sd(mTOR_Mtx_Div), zD_210 = mTOR_Mtx_Div / sd(sub_o$mTOR_Mtx_Div),
             zK_208 = Mac_Marker / sd(Mac_Marker), zX9_208 = Hypoxia_NoOverlap / sd(Hypoxia_NoOverlap), zX10_208 = Hypoxia_X10_C7orf68 / sd(Hypoxia_X10_C7orf68))]

# Unweighted exact 208-SD comparator rows (paired against 210-SD rows above for apples-to-apples comparison)
unw_208_rows <- rbindlist(list(
  fit_logit_row(v_208, paste("Y ~ zD_208 +", b_str), 2, "Unweighted_Unified208SD_Base_n208", "mTOR_Mtx_Div (D, 208-SD)"),
  fit_logit_row(v_208, paste("Y ~ zD_208 +", bk_str), 2, "Unweighted_Unified208SD_Plus_K_n208", "mTOR_Mtx_Div (D | K, 208-SD)"),
  fit_logit_row(v_208, paste("Y ~ zD_208 + zX9_208 +", bk_str), 2, "Unweighted_Unified208SD_Plus_K_Hypoxia_n208", "mTOR_Mtx_Div (D | K, X9, 208-SD)"),
  fit_logit_row(v_208, paste("Y ~ zD_208 + zX10_208 +", bk_str), 2, "Unweighted_Unified208SD_Plus_K_X10_n208", "mTOR_Mtx_Div (D | K, X10, 208-SD)")
))

fit_sw_ipw <- function(fml_str, lbl, term_lbl) {
  ff <- glm(as.formula(fml_str), data = v_208, weights = ipw_w, family = quasibinomial())
  Xm <- model.matrix(ff); inv_m <- solve(crossprod(Xm, Xm * as.numeric(ff$weights)))
  vc_m <- inv_m %*% crossprod(Xm * as.numeric(v_208$ipw_w * (v_208$Y - fitted(ff)))) %*% inv_m
  se_m <- sqrt(vc_m[2, 2]); b_m <- unname(coef(ff)[2])
  data.table(model_group = lbl, evaluated_term = term_lbl, formula = fml_str,
             n = nrow(v_208), events = sum(v_208$Y), df_slopes = ncol(Xm) - 1L,
             OR_per_SD = exp(b_m), CI_low = exp(b_m - 1.96 * se_m), CI_high = exp(b_m + 1.96 * se_m),
             p_value = 2 * pnorm(-abs(b_m / se_m)), AIC = NA_real_)
}
sw_208 <- fit_sw_ipw("Y ~ zD_208 + age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + Prolif_Core + CAF_Marker",
                     sprintf("Sensitivity_IPW_FixedWeightSandwich_Unified208SD (87/295 missing; ESS=%.1f, w=%.2f-%.2f)", sum(v_208$ipw_w)^2/sum(v_208$ipw_w^2), min(v_208$ipw_w), max(v_208$ipw_w)),
                     "mTOR_Mtx_Div (D, unified 208-SD, fixed-weight sandwich SE; no two-stage bootstrap)")
sw_210 <- fit_sw_ipw("Y ~ zD_210 + age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + Prolif_Core + CAF_Marker",
                     sprintf("Sensitivity_IPW_FixedWeightSandwich_210SD (87/295 missing; ESS=%.1f, w=%.2f-%.2f)", sum(v_208$ipw_w)^2/sum(v_208$ipw_w^2), min(v_208$ipw_w), max(v_208$ipw_w)),
                     "mTOR_Mtx_Div (D, 210-SD, fixed-weight sandwich SE; no two-stage bootstrap)")
sw_kx9 <- fit_sw_ipw("Y ~ zD_208 + zK_208 + zX9_208 + age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + Prolif_Core + CAF_Marker",
                     "Sensitivity_IPW_FixedBaselineWeights_Plus_K_Hypoxia_208SD",
                     "mTOR_Mtx_Div (D | K, X9, fixed baseline IPW weights, sandwich SE)")
sw_kx10 <- fit_sw_ipw("Y ~ zD_208 + zK_208 + zX10_208 + age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + Prolif_Core + CAF_Marker",
                      "Sensitivity_IPW_FixedBaselineWeights_Plus_K_X10_208SD",
                      "mTOR_Mtx_Div (D | K, X10, fixed baseline IPW weights, sandwich SE)")

run_ipw_boot_diag <- function(hist_col, seed_val = 20261221L, B = 2000L) {
  d_loc <- copy(u_ipw)
  d_loc[, h_use := get(hist_col)]
  X_fx <- model.matrix(~ mTOR_Mtx_Div + age_at_initial_pathologic_diagnosis + stage_bin + h_use + Prolif_Core + CAF_Marker, data = d_loc)
  Y_all <- as.integer(d_loc$resp_bin == "nonCR")
  obs_all <- !is.na(Y_all)
  pr_pt <- glm.fit(X_fx, as.integer(obs_all), family = binomial())
  w_pt <- 1 / pr_pt$fitted.values[obs_all]
  sd_pt <- sd(X_fx[obs_all, 2])
  ou_pt <- glm.fit(X_fx[obs_all, , drop = FALSE], Y_all[obs_all], weights = w_pt, family = quasibinomial())
  pt_b <- unname(ou_pt$coefficients[[2]]) * sd_pt

  set.seed(seed_val)
  bm <- suppressWarnings(replicate(B, {
    ix <- sample.int(nrow(X_fx), replace = TRUE)
    Xi <- X_fx[ix, , drop = FALSE]; Yi <- Y_all[ix]; oi <- !is.na(Yi)
    m1 <- glm.fit(Xi, as.integer(oi), family = binomial())
    wi <- 1 / pmax(m1$fitted.values[oi], 0.05)
    m2 <- glm.fit(Xi[oi, , drop = FALSE], Yi[oi], weights = wi, family = quasibinomial())
    c(b = unname(m2$coefficients[[2]]) * sd(Xi[oi, 2]),
      rank_def = as.numeric(anyNA(m1$coefficients) || anyNA(m2$coefficients)),
      alias = as.numeric(anyNA(m2$coefficients)),
      boundary = as.numeric(any(m2$fitted.values < 1e-8 | m2$fitted.values > 1 - 1e-8)))
  }))
  vf <- bm["b", is.finite(bm["b", ])]
  n_rk <- as.integer(sum(bm["rank_def", ]))
  n_al <- as.integer(sum(bm["alias", ]))
  n_bn <- as.integer(sum(bm["boundary", ]))
  n_bo <- as.integer(sum(bm["alias", ] == 1 & bm["boundary", ] == 1))
  n_cl <- as.integer(sum(bm["alias", ] == 0 & bm["boundary", ] == 0))
  list(hist_col = hist_col, B = B, n_ok = length(vf), n_err = as.integer(B - length(vf)),
       n_rank = n_rk, n_bnd = n_bn, n_alias = n_al, n_both = n_bo, n_clean = n_cl,
       pt_b = pt_b, vals = vf,
       ess = sum(w_pt)^2 / sum(w_pt^2), w_min = min(w_pt), w_max = max(w_pt))
}
ipw_h3 <- run_ipw_boot_diag("hist_grp", 20261221L, 2000L)
ipw_h2 <- run_ipw_boot_diag("hist_2",   20261221L, 2000L)

ipw_diag_dt <- rbindlist(lapply(list(ipw_h3, ipw_h2), function(z) {
  data.table(histology_spec = z$hist_col, seed = 20261221L, B = z$B, n_finite = z$n_ok, n_error = z$n_err,
             n_rank_deficient = z$n_rank, n_boundary_fitted = z$n_bnd, n_fixedX_alias_or_sparse = z$n_alias,
             n_boundary_and_alias_overlap = z$n_both, n_clean_no_flag = z$n_clean,
             ess = z$ess, w_min = z$w_min, w_max = z$w_max,
             OR_per_208SD = exp(z$pt_b), boot_CI_low = exp(quantile(z$vals, 0.025)), boot_CI_high = exp(quantile(z$vals, 0.975)),
             boot_Wald_p = 2 * pnorm(-abs(z$pt_b / sd(z$vals))))
}))
fwrite(ipw_diag_dt, file.path(P$res_dir, "04_tcga_ipw_bootstrap_diagnostics.tsv"), sep = "\t")

ipw_rows <- rbind(
  data.table(model_group = sprintf("Sensitivity_IPW_TwoStageBootstrap2000_Unified208SD_hist3 (rank_def=%d, boundary=%d, fixedX_alias=%d, overlap=%d, clean=%d)",
                                   ipw_h3$n_rank, ipw_h3$n_bnd, ipw_h3$n_alias, ipw_h3$n_both, ipw_h3$n_clean),
             evaluated_term = sprintf("mTOR_Mtx_Div (D, unified 208-patient SD=%.4f under baseline MAR)", sd(v_208$mTOR_Mtx_Div)),
             formula = "Refit propensity R_obs (hist_grp) + weighted outcome model across B=2,000 resamples",
             n = nrow(v_208), events = sum(v_208$Y), df_slopes = ncol(model.matrix(pr_mod)) - 1L,
             OR_per_SD = exp(ipw_h3$pt_b), CI_low = unname(exp(quantile(ipw_h3$vals, 0.025))), CI_high = unname(exp(quantile(ipw_h3$vals, 0.975))),
             p_value = unname(2 * pnorm(-abs(ipw_h3$pt_b / sd(ipw_h3$vals)))), AIC = NA_real_),
  data.table(model_group = sprintf("Sensitivity_IPW_TwoStageBootstrap2000_Unified208SD_hist2 (rank_def=%d, boundary=%d, fixedX_alias=%d, overlap=%d, clean=%d)",
                                   ipw_h2$n_rank, ipw_h2$n_bnd, ipw_h2$n_alias, ipw_h2$n_both, ipw_h2$n_clean),
             evaluated_term = sprintf("mTOR_Mtx_Div (D, unified 208-patient SD=%.4f, hist_2 SCC vs NonSCC)", sd(v_208$mTOR_Mtx_Div)),
             formula = "Refit propensity R_obs (hist_2) + weighted outcome model across B=2,000 resamples",
             n = nrow(v_208), events = sum(v_208$Y), df_slopes = ncol(model.matrix(pr_mod)) - 2L,
             OR_per_SD = exp(ipw_h2$pt_b), CI_low = unname(exp(quantile(ipw_h2$vals, 0.025))), CI_high = unname(exp(quantile(ipw_h2$vals, 0.975))),
             p_value = unname(2 * pnorm(-abs(ipw_h2$pt_b / sd(ipw_h2$vals)))), AIC = NA_real_),
  sw_208, sw_210, sw_kx9, sw_kx10
)
fwrite(rbind(logit_rows, unw_208_rows, ipw_rows), file.path(P$res_dir, "04_tcga_response_multivariable_logit.tsv"), sep = "\t")

# 6. Per-Design VIF_Mtx_Mac & Exact 1-df Nested LRTs!
d_mv <- ztcga[complete.cases(ztcga[, .(OS.time, OS, PFI.time, PFI, age_at_initial_pathologic_diagnosis, stage_bin, hist_grp, Prolif_Core, CAF_Marker, mTORC1_MetabCore, Mtx_Mac, Mac_Marker)])]
d_lr <- sub_o[complete.cases(sub_o[, .(nonCR, age_at_initial_pathologic_diagnosis, stage_bin, hist_grp, Prolif_Core, CAF_Marker, mTORC1_MetabCore, Mtx_Mac, Mac_Marker)])]
lrt_row <- function(f0, f1, df_used, rhs_null, ep_lbl, cmp_lbl, m_term_idx) {
  stat <- as.numeric(2 * (logLik(f1) - logLik(f0)))
  df_d <- attr(logLik(f1), "df") - attr(logLik(f0), "df")
  cf <- summary(f1)$coefficients; est <- cf[m_term_idx, 1]; se <- cf[m_term_idx, ifelse(inherits(f1, "coxph"), 3, 2)]
  vif_exact <- 1 / (1 - summary(lm(as.formula(paste("Mtx_Mac ~", rhs_null)), data = df_used))$r.squared)
  data.table(endpoint = ep_lbl, comparison = cmp_lbl, n = if (inherits(f1,"coxph")) f1$n else nobs(f1),
             events = if (inherits(f1,"coxph")) f1$nevent else sum(f1$y), df = as.integer(df_d),
             M_effect_per_SD = exp(est), M_ci_low = exp(est - 1.96*se), M_ci_high = exp(est + 1.96*se),
             LR_chisq_stat = stat, delta_AIC = AIC(f1) - AIC(f0), p_LRT = pchisq(stat, df_d, lower.tail = FALSE),
             VIF_Mtx_Mac_PerDesign = vif_exact)
}
rhs_a <- paste("mTORC1_MetabCore +", b_str); rhs_ak <- paste("mTORC1_MetabCore +", bk_str)
lrt_list <- list()
for (ep in c("OS", "PFI")) {
  lhs <- sprintf("Surv(%s.time, %s)", ep, ep)
  lrt_list[[length(lrt_list)+1]] <- lrt_row(coxph(as.formula(paste(lhs,"~",rhs_a)), data=d_mv), coxph(as.formula(paste(lhs,"~ scale(Mtx_Mac) +",rhs_a)), data=d_mv), d_mv, rhs_a, paste0("TCGA_",ep), "Add_Mtx_Mac_to_Base_plus_A", 1)
  lrt_list[[length(lrt_list)+1]] <- lrt_row(coxph(as.formula(paste(lhs,"~",rhs_ak)), data=d_mv), coxph(as.formula(paste(lhs,"~ scale(Mtx_Mac) +",rhs_ak)), data=d_mv), d_mv, rhs_ak, paste0("TCGA_",ep), "Add_Mtx_Mac_to_Base_plus_A_plus_K", 1)
}
lrt_list[[length(lrt_list)+1]] <- lrt_row(glm(as.formula(paste("nonCR ~",rhs_a)), data=d_lr, family=binomial()), glm(as.formula(paste("nonCR ~ scale(Mtx_Mac) +",rhs_a)), data=d_lr, family=binomial()), d_lr, rhs_a, "TCGA_nonCR_Baseline", "Add_Mtx_Mac_to_Base_plus_A", 2)
lrt_list[[length(lrt_list)+1]] <- lrt_row(glm(as.formula(paste("nonCR ~",rhs_ak)), data=d_lr, family=binomial()), glm(as.formula(paste("nonCR ~ scale(Mtx_Mac) +",rhs_ak)), data=d_lr, family=binomial()), d_lr, rhs_ak, "TCGA_nonCR_Baseline", "Add_Mtx_Mac_to_Base_plus_A_plus_K", 2)
fwrite(rbindlist(lrt_list), file.path(P$res_dir, "04_nested_lrt_diagnostics.tsv"), sep = "\t")

# 7. Strict In-Fold 50 x 5-Fold Ridge CV & Calibration Audit
expr_t <- t(mhi)
cv_sets <- lapply(list(A=mods$mTORC1_MetabCore, M=mods$Mtx_Mac, K=mods$Mac_Marker, P=mods$Prolif_Core, C=mods$CAF_Marker), function(gs) resolve_module_genes(colnames(expr_t), gs))
expr_cv_all <- expr_t[, unique(unlist(cv_sets)), drop = FALSE]
score_fold <- function(xmat, tr_mask) {
  zz <- scale(xmat, colMeans(xmat[tr_mask, , drop=FALSE]), apply(xmat[tr_mask, , drop=FALSE], 2, sd))
  q <- sapply(cv_sets, function(g) rowMeans(zz[, g, drop=FALSE])); cbind(q, D = q[,"A"]-q[,"M"], H = q[,"A"]-q[,"K"])
}
q_full303 <- score_fold(expr_cv_all, rep(TRUE, nrow(expr_cv_all)))[d_lr$sample, , drop = FALSE]
genes_208 <- expr_cv_all[d_lr$sample, , drop = FALSE]
cov_mat <- model.matrix(~ age_at_initial_pathologic_diagnosis + stage_bin + hist_grp, data = d_lr)[, -1, drop = FALSE]
clin_cols_cv <- colnames(cov_mat); base_cols_cv <- c(clin_cols_cv, "P", "C"); y_208 <- d_lr$nonCR
cv_specs <- list(Stage_Only="stage_binIII_IV", Clinical_Only=clin_cols_cv, Base_Clin_TME=base_cols_cv,
                 Base_plus_A=c(base_cols_cv,"A"), Base_plus_M=c(base_cols_cv,"M"), Base_plus_K=c(base_cols_cv,"K"),
                 Base_plus_D=c(base_cols_cv,"D"), Base_plus_H=c(base_cols_cv,"H"), Base_plus_AK=c(base_cols_cv,"A","K"),
                 Base_plus_AM=c(base_cols_cv,"A","M"), Base_plus_AKM=c(base_cols_cv,"A","K","M"),
                 Clinical_plus_D=c(clin_cols_cv,"D"), Clinical_plus_H=c(clin_cols_cv,"H"), D_Only="D", H_Only="H")
fit_ridge_oof <- function(Xmat, tr_mask, yvec) {
  ss <- apply(Xmat[tr_mask, , drop=FALSE], 2, sd); ss[ss==0] <- 1
  Xs <- cbind(1, scale(Xmat, colMeans(Xmat[tr_mask, , drop=FALSE]), ss)); Xt <- Xs[tr_mask, , drop=FALSE]
  b <- rep(0, ncol(Xt)); pen <- diag(c(0, rep(1, ncol(Xt)-1)))
  for (it in 1:50) { p <- plogis(drop(Xt%*%b)); step <- solve(crossprod(Xt, Xt*(p*(1-p))) + pen, crossprod(Xt, yvec[tr_mask]-p) - pen%*%b); b <- b + step; if (max(abs(step)) < 1e-8) break }
  plogis(drop(Xs[!tr_mask, , drop=FALSE] %*% b))
}
set.seed(20261217)
cv_splits <- replicate(50, { f <- integer(length(y_208)); for (kl in 0:1) f[y_208==kl] <- sample(rep(1:5, length.out=sum(y_208==kl))); f })
run_cv_scheme <- function(infold_gene_scaling) {
  scheme_lbl <- ifelse(infold_gene_scaling, "Strict_InFold_Gene_And_Design_Scaling", "FullCohort303_Gene_Plus_InFold_Design_Scaling")
  oof_accum <- matrix(0, nrow=length(y_208), ncol=length(cv_specs), dimnames=list(d_lr$sample, names(cv_specs)))
  rep_list <- vector("list", ncol(cv_splits))
  for (r_i in seq_len(ncol(cv_splits))) {
    oof <- matrix(NA_real_, nrow=length(y_208), ncol=length(cv_specs), dimnames=list(NULL, names(cv_specs)))
    for (f_j in 1:5) {
      tr <- cv_splits[, r_i] != f_j; X_all <- cbind(cov_mat, if (infold_gene_scaling) score_fold(genes_208, tr) else q_full303)
      for (mn in names(cv_specs)) oof[!tr, mn] <- fit_ridge_oof(X_all[, cv_specs[[mn]], drop=FALSE], tr, y_208)
    }
    oof_accum <- oof_accum + oof / ncol(cv_splits)
    rep_list[[r_i]] <- rbindlist(lapply(names(cv_specs), function(mn) {
      pr <- oof[, mn]; n1 <- sum(y_208); cal_f <- coef(glm(y_208 ~ qlogis(pr), family=binomial()))
      data.table(rep=r_i, model=mn, AUC=(sum(rank(pr)[y_208==1])-n1*(n1+1)/2)/(n1*sum(1-y_208)),
                 Brier=mean((pr-y_208)^2), cal_intercept=unname(cal_f[1]), cal_slope=unname(cal_f[2]))
    }))
  }
  if (infold_gene_scaling) fwrite(as.data.table(oof_accum, keep.rownames="sample")[, `:=`(nonCR=y_208, stage_bin=d_lr$stage_bin)], file.path(P$res_dir, "04_tcga_ridge_cv_oof_predictions.tsv"), sep="\t")
  nb <- mean(y_208)*(1-mean(y_208))
  rbindlist(rep_list)[, .(scaling_scheme=scheme_lbl, n=length(y_208), events=sum(y_208), n_slope_params=length(cv_specs[[model[1]]]),
                          mean_AUC=mean(AUC), fold_split_q025_AUC=quantile(AUC,0.025), fold_split_q975_AUC=quantile(AUC,0.975),
                          mean_Brier=mean(Brier), null_prevalence_Brier=nb, mean_cal_intercept=mean(cal_intercept), mean_cal_slope=mean(cal_slope)), by = model]
}
fwrite(rbind(run_cv_scheme(TRUE), run_cv_scheme(FALSE)), file.path(P$res_dir, "04_tcga_ridge_cv_and_calibration.tsv"), sep = "\t")

# 8. PH, Continuous tt(), Piecewise, Apparent timeROC, & 2x2 Quadrants
xx <- copy(d_mv)[, `:=`(zD=as.numeric(scale(mTOR_Mtx_Div)), zA=as.numeric(scale(mTORC1_MetabCore)), late=as.integer(stage_bin=="III_IV"))]
sp_os <- survSplit(Surv(OS.time, OS) ~ zD + age_at_initial_pathologic_diagnosis + late + hist_grp + Prolif_Core + CAF_Marker + Mac_Marker,
                   data=as.data.frame(xx), cut=365.25, start="t0", episode="period", zero=-0.01)
pw_os <- coxph(Surv(t0, OS.time, OS) ~ age_at_initial_pathologic_diagnosis + hist_grp + Prolif_Core + CAF_Marker + factor(period):zD + factor(period):Mac_Marker + factor(period):late, data=sp_os)
j_pw <- grep(":zD", names(coef(pw_os))); h_v <- c(1,-1)
wald_pw_p <- 2*pnorm(-abs(sum(h_v*coef(pw_os)[j_pw]) / sqrt(drop(h_v%*%vcov(pw_os)[j_pw,j_pw]%*%h_v))))
ft_tt <- coxph(Surv(OS.time, OS) ~ zD + age_at_initial_pathologic_diagnosis + late + hist_grp + Prolif_Core + CAF_Marker + Mac_Marker + tt(zD) + tt(late) + tt(Mac_Marker), data=xx, tt=function(x,t,...) x*log(t/365.25))
f_os_noX_ph <- coxph(Surv(OS.time, OS) ~ zD + age_at_initial_pathologic_diagnosis + late + hist_grp + Prolif_Core + CAF_Marker + Mac_Marker, data=xx)
zph_noX_p <- cox.zph(f_os_noX_ph, terms = FALSE)$table["zD", "p"]
zph_noX_glob <- cox.zph(f_os_noX_ph, terms = FALSE)$table["GLOBAL", "p"]
stt <- summary(ft_tt)$coefficients; b_tt <- coef(ft_tt)[c("zD","tt(zD)")]; V_tt <- vcov(ft_tt)[c("zD","tt(zD)"), c("zD","tt(zD)")]
tg <- seq(0.25, 5.5, by=0.05); ltg <- log(tg); lp_t <- b_tt[1]+b_tt[2]*ltg; se_t <- sqrt(V_tt[1,1]+ltg^2*V_tt[2,2]+2*ltg*V_tt[1,2])
fwrite(data.table(time_years=tg, HR_t=exp(lp_t), CI_low=exp(lp_t-1.96*se_t), CI_high=exp(lp_t+1.96*se_t)), file.path(P$res_dir, "04_ph_tt_hr_trajectory_curve.tsv"), sep="\t")
fwrite(rbind(
  data.table(analysis="Piecewise_1y_Cox_OS", term="Year_0_to_1 (20 deaths)", n=nrow(xx), events=20L, HR=summary(pw_os)$conf.int[j_pw[1],1], CI_low=summary(pw_os)$conf.int[j_pw[1],3], CI_high=summary(pw_os)$conf.int[j_pw[1],4], p_value=summary(pw_os)$coefficients[j_pw[1],5], interaction_or_diff_p=wald_pw_p, note=sprintf("Inter-period Wald p=%.3f; no-X9 D_OS PH p=%.5f (global %.4f)", wald_pw_p, zph_noX_p, zph_noX_glob)),
  data.table(analysis="Piecewise_1y_Cox_OS", term="After_Year_1 (51 deaths)", n=nrow(xx), events=51L, HR=summary(pw_os)$conf.int[j_pw[2],1], CI_low=summary(pw_os)$conf.int[j_pw[2],3], CI_high=summary(pw_os)$conf.int[j_pw[2],4], p_value=summary(pw_os)$coefficients[j_pw[2],5], interaction_or_diff_p=wald_pw_p, note=sprintf("Inter-period Wald p=%.3f; no-X9 D_OS PH p=%.5f (global %.4f)", wald_pw_p, zph_noX_p, zph_noX_glob)),
  data.table(analysis="Continuous_LogTime_tt_OS", term="zD_at_1year_reference", n=nrow(xx), events=sum(xx$OS), HR=exp(stt["zD",1]), CI_low=exp(stt["zD",1]-1.96*stt["zD",3]), CI_high=exp(stt["zD",1]+1.96*stt["zD",3]), p_value=stt["zD",5], interaction_or_diff_p=stt["tt(zD)",5], note=sprintf("tt(zD) slope=%.3f, p=%.3f; no-X9 D_OS PH p=%.5f", stt["tt(zD)",1], stt["tt(zD)",5], zph_noX_p)),
  data.table(analysis="NamedTerm_PH_NoX9_OS", term="zD_without_Hypoxia_X9", n=nrow(xx), events=sum(xx$OS), HR=exp(coef(f_os_noX_ph)["zD"]), CI_low=summary(f_os_noX_ph)$conf.int["zD",3], CI_high=summary(f_os_noX_ph)$conf.int["zD",4], p_value=zph_noX_p, interaction_or_diff_p=zph_noX_glob, note=sprintf("Fig4D matched PH model (no X9); global=%.4f", zph_noX_glob))
), file.path(P$res_dir, "04_ph_piecewise_and_tt_diagnostics.tsv"), sep="\t")

t_os <- copy(ztcga)[!is.na(OS.time) & !is.na(stage_bin)]; t_os[, `:=`(stage_num=ifelse(stage_bin=="III_IV",1,0), lp_comb=predict(coxph(Surv(OS.time,OS)~ifelse(stage_bin=="III_IV",1,0)+scale(mTOR_Mtx_Div), data=t_os), type="lp"))]
r_d <- timeROC(t_os$OS.time/365.25, t_os$OS, t_os$mTOR_Mtx_Div, cause=1, times=c(1,3,5), iid=TRUE)
r_s <- timeROC(t_os$OS.time/365.25, t_os$OS, t_os$stage_num, cause=1, times=c(1,3,5), iid=TRUE)
r_c <- timeROC(t_os$OS.time/365.25, t_os$OS, t_os$lp_comb, cause=1, times=c(1,3,5), iid=TRUE)
fwrite(data.table(evaluation_type="Apparent_InSample_Fit", horizon_years=c(1,3,5), AUC_mTOR_Mtx_Div=as.numeric(r_d$AUC), SE_Div=as.numeric(r_d$inference$vect_sd_1),
                  AUC_StageOnly=as.numeric(r_s$AUC), SE_Stage=as.numeric(r_s$inference$vect_sd_1), AUC_StagePlusDiv_Apparent=as.numeric(r_c$AUC), SE_Combined=as.numeric(r_c$inference$vect_sd_1)),
       file.path(P$res_dir, "04_tcga_timeROC_OS.tsv"), sep="\t")

zt_q <- copy(ztcga)[!is.na(OS.time) & !is.na(PFI.time)]
zt_q[, quadrant := factor(paste(fifelse(mTORC1_MetabCore>=median(mTORC1_MetabCore),"mTOR_Hi","mTOR_Lo"), fifelse(Mtx_Mac>=median(Mtx_Mac),"MtxMac_Hi","MtxMac_Lo"), sep="_"),
                          levels=c("mTOR_Lo_MtxMac_Hi","mTOR_Lo_MtxMac_Lo","mTOR_Hi_MtxMac_Hi","mTOR_Hi_MtxMac_Lo"))]
sf_os_all <- survfit(Surv(OS.time/365.25, OS) ~ quadrant, data=zt_q)
nar_os <- summary(sf_os_all, times=c(0,1,3,5,8), extend=TRUE)
fwrite(data.table(quadrant=sub("^quadrant=","",as.character(nar_os$strata)), time_years=nar_os$time, n_risk=nar_os$n.risk, surv=nar_os$surv), file.path(P$res_dir, "04_tcga_2x2_quadrant_nar_table.tsv"), sep="\t")
sf5_os <- summary(sf_os_all, times=5); sf5_pfi <- summary(survfit(Surv(PFI.time/365.25, PFI) ~ quadrant, data=zt_q), times=5)
quad_sum <- zt_q[, .(n=.N, OS_events=sum(OS), PFI_events=sum(PFI), n_resp_eval=sum(!is.na(resp_bin)), n_CR=sum(resp_bin=="CR",na.rm=TRUE), CR_rate=mean(resp_bin=="CR",na.rm=TRUE)), by=quadrant][order(quadrant)]
quad_sum[, `:=`(OS_5y_pct=round(sf5_os$surv*100,1), PFI_5y_pct=round(sf5_pfi$surv*100,1), logrank_4grp_OS_p=pchisq(survdiff(Surv(OS.time,OS)~quadrant,data=zt_q)$chisq,3,lower.tail=FALSE), logrank_4grp_PFI_p=pchisq(survdiff(Surv(PFI.time,PFI)~quadrant,data=zt_q)$chisq,3,lower.tail=FALSE))]
fwrite(quad_sum, file.path(P$res_dir, "04_tcga_2x2_quadrant_summary.tsv"), sep="\t")
q_models <- list(Univariable="quadrant", Base_MV=paste("quadrant +",adj_base), Full_MV_plus_Mac=paste("quadrant +",adj_mac), Full_MV_plus_Mac_plus_ABSOLUTE=paste("quadrant +",adj_pur))
fwrite(rbindlist(unlist(lapply(c("OS","PFI"), function(ep) lapply(names(q_models), function(mn) {
  f <- summary(coxph(as.formula(sprintf("Surv(%s.time,%s)~%s",ep,ep,q_models[[mn]])), data=zt_q)); rn <- grep("^quadrant",rownames(f$coefficients),value=TRUE)
  data.table(endpoint=ep, model_tier=mn, term=sub("^quadrant","",rn), reference="mTOR_Lo_MtxMac_Hi", n=f$n, events=f$nevent, HR=f$conf.int[rn,1], CI_low=f$conf.int[rn,3], CI_high=f$conf.int[rn,4], p_value=f$coefficients[rn,5])
})), recursive=FALSE)), file.path(P$res_dir, "04_tcga_2x2_quadrant_cox_models.tsv"), sep="\t")

# 9. Complete 37-Feature Deconvolution, 3-Level K-M2 Collinearity, Strict-Matching Grid, Unified n=298 PanImmune & EXHAUSTIVE C(46,5) Deletions!
m19 <- copy(g19_obj$metadata)[n_cells>=20]; e19 <- norm_logcpm(g19_obj$counts[, m19$pseudobulk_id, drop=FALSE])
m29d <- copy(g29_obj$metadata)[n_cells>=20 & timepoint=="pre_RT" & patient_id %in% c("324","325","327","330","332")]; e29d <- norm_logcpm(g29_obj$counts[, m29d$pseudobulk_id, drop=FALSE])
cu <- fread(file.path(P$r1, "tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz"))
orth_h_11974 <- unique(fread(P$orth_path)[nzchar(human_symbol) & !is.na(human_symbol), human_symbol])
pats19 <- intersect(m19[lineage=="myeloid"]$patient, m19[lineage=="epithelial"]$patient); pats29d <- intersect(m29d[broad_lineage=="myeloid"]$patient_id, m29d[broad_lineage=="epithelial_tumor_candidate"]$patient_id)
my19 <- sapply(pats19, function(p) m19[patient==p & lineage=="myeloid"]$pseudobulk_id[1]); ep19 <- sapply(pats19, function(p) m19[patient==p & lineage=="epithelial"]$pseudobulk_id[1]); ca19 <- sapply(pats19, function(p) m19[patient==p & lineage=="CAF"]$pseudobulk_id[1])
my29 <- sapply(pats29d, function(p) m29d[patient_id==p & broad_lineage=="myeloid"]$pseudobulk_id[1]); ep29 <- sapply(pats29d, function(p) m29d[patient_id==p & broad_lineage=="epithelial_tumor_candidate"]$pseudobulk_id[1]); ca29 <- sapply(pats29d, function(p) m29d[patient_id==p & broad_lineage=="CAF_candidate"]$pseudobulk_id[1])
gg <- Reduce(intersect, list(rownames(e19), rownames(e29d), rownames(mhi)))
f_lin <- function(e,my,ep,ca){ x<-e[gg,my]; d<-x-e[gg,ep]; cbind(my=rowMeans(x), dif=rowMeans(d), n=rowSums(d>0), caf=rowMeans(x-e[gg,ca])) }
s19 <- f_lin(e19,my19,ep19,ca19); s29 <- f_lin(e29d,my29,ep29,ca29); sdx <- apply(mhi[gg,],1,sd); mux <- rowMeans(mhi[gg,])
core13_mods <- mods[c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTORC1_Machinery","Mtx_Strict_Up54","Mtx_Strict_NonISR","Mtx_Strict_ISR14","Mtx_Strict_Down43","Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core")]
pool <- setdiff(gg[which(s19[,"n"]>=7 & s29[,"n"]==5 & s19[,"dif"]>1 & s29[,"dif"]>1 & s19[,"caf"]>0 & s29[,"caf"]>0 & s29[,"my"]>2 & sdx>1e-8)], unique(c(unlist(core13_mods), cu$human_symbol)))
pool803 <- intersect(pool, orth_h_11974); stopifnot(length(pool)==926L, length(pool803)==803L)

M <- mods$Mtx_Mac; five_inf <- c("CCL3","CXCL2","OSM","AQP9","NLRP3"); M41 <- setdiff(M, five_inf)
idx <- c(pool, M); z_tcga <- t(scale(t(mhi[idx,])))[, ztcga$sample]; rk <- cor(t(z_tcga), ztcga$Mac_Marker, method="spearman")[idx,1]
ft6 <- cbind(s19[idx,1], s29[idx,1], s19[idx,2], s29[idx,2], sdx[idx], rk); rownames(ft6) <- idx; ft7 <- cbind(ft6, mux[idx]); rownames(ft7) <- idx
draw_nn_sets <- function(tg, pg, fm, B=1000, seed=7282) { fs <- scale(fm[c(pg,tg),,drop=FALSE]); nb <- lapply(tg, function(m) names(sort(rowSums(sweep(fs[pg,,drop=FALSE],2,fs[m,],"-")^2)))); set.seed(seed); replicate(B, { s<-character(); for(i in sample(seq_along(tg))) s<-c(s, sample(head(setdiff(nb[[i]],s),20),1)); s }, simplify=FALSE) }
sets_nn5k <- draw_nn_sets(M, pool, ft6, 5000, 7282); sets_nn <- sets_nn5k[1:1000]
sets_nn7d <- draw_nn_sets(M, pool, ft7, 1000, 7282); sets_nn803 <- draw_nn_sets(M, pool803, ft6, 1000, 7282)
sets_m41_5k <- draw_nn_sets(M41, pool, ft6, 5000, 7282); sets_nn_m41 <- sets_m41_5k[1:1000]
set.seed(20261218); sets_uni <- replicate(1000, sample(pool, length(M), replace=FALSE), simplify=FALSE)

m_nn5k_mat <- sapply(sets_nn5k, function(s) colMeans(z_tcga[s,])); m_nn_mat <- m_nn5k_mat[, 1:1000]
m_nn7d_mat <- sapply(sets_nn7d, function(s) colMeans(z_tcga[s,])); m_nn803_mat <- sapply(sets_nn803, function(s) colMeans(z_tcga[s,]))
m_m41_5k_mat <- sapply(sets_m41_5k, function(s) colMeans(z_tcga[s,])); m_m41_mat <- m_m41_5k_mat[, 1:1000]
m_uni_mat <- sapply(sets_uni, function(s) colMeans(z_tcga[s,])); m41_vec <- colMeans(z_tcga[M41,])

# Fixed-A clinical comparator summary
eval_clin_set <- function(m_vec) {
  Dv <- ztcga$mTORC1_MetabCore - m_vec; y <- as.integer(ztcga$resp_bin=="nonCR"); r <- rank(Dv[!is.na(y)]); yk <- na.omit(y); n1 <- sum(yk)
  c(AUC=(sum(r[yk==1])-n1*(n1+1)/2)/(n1*sum(yk==0)), OS_z=unname(summary(coxph(Surv(OS.time,OS)~Dv,data=ztcga))$coef[1,4]),
    PFI_z=unname(summary(coxph(Surv(PFI.time,PFI)~Dv,data=ztcga))$coef[1,4]), rhoK=cor(m_vec,ztcga$Mac_Marker,method="spearman"),
    SD=sd(m_vec), rhoD=cor(Dv,ztcga$mTOR_Mtx_Div,method="spearman"), rhoM=cor(m_vec,ztcga$Mtx_Mac,method="spearman"))
}
obs_c <- eval_clin_set(ztcga$Mtx_Mac); q_nn <- t(apply(m_nn_mat,2,eval_clin_set)); q_uni <- t(apply(m_uni_mat,2,eval_clin_set))
k376 <- abs(q_nn[,"rhoK"]-obs_c["rhoK"])<=0.05 & abs(q_nn[,"SD"]/obs_c["SD"]-1)<=0.10
sum_cq <- function(qm, lbl) data.table(benchmark=lbl, n_sets=nrow(qm), obs_AUC=obs_c["AUC"], median_ctrl_AUC=median(qm[,"AUC"]), frac_AUC_ge_obs=mean(qm[,"AUC"]>=obs_c["AUC"]-1e-10),
                                       median_rho_Dstar_D=median(qm[,"rhoD"]), median_rho_Mstar_M=median(qm[,"rhoM"]), median_rho_Mstar_K=median(qm[,"rhoK"]),
                                       frac_OS_z_ge_obs=mean(qm[,"OS_z"]>=obs_c["OS_z"]-1e-10), frac_PFI_z_ge_obs=mean(qm[,"PFI_z"]>=obs_c["PFI_z"]-1e-10))
fwrite(rbind(sum_cq(q_nn,"6D_NN20_Matched_All1000"), sum_cq(q_nn[k376,],"6D_NN20_Matched_Restricted376_rhoK005_SD10pct"), sum_cq(q_uni,"Uniform_926MyeloidPool_All1000")),
       file.path(P$res_dir, "04_matched_myeloid_comparator_benchmark.tsv"), sep="\t")

# 37 Deconvolution outputs + M41 re-matched + 803 + 7D
e_til <- new.env(); load(file.path(P$r1, "immune_ecology/TCGA_CESC_locked_axes_v1/data/raw/tcga_TIL.rda"), envir=e_til)
til_dt <- as.data.table(e_til[[ls(e_til)[1]]]); til_dt[, sample := substr(get(colnames(til_dt)[1]), 1, 15)]
zt_til <- merge(ztcga, til_dt[!duplicated(sample)], by="sample")[match(ztcga$sample, sample)]
my_cols_all <- setdiff(grep("Macrophage|Monocyte|Neutrophil|Dendritic|Myeloid", colnames(til_dt), ignore.case=TRUE, value=TRUE), c("Mtx_Mac","Mac_Marker"))
pol_dt <- rbindlist(lapply(my_cols_all, function(mc) {
  v <- as.numeric(zt_til[[mc]]); cM <- suppressWarnings(cor.test(zt_til$Mtx_Mac, v, method="spearman")); cM41 <- suppressWarnings(cor(m41_vec, v, method="spearman"))
  cK <- suppressWarnings(cor.test(zt_til$Mac_Marker, v, method="spearman")); cA <- suppressWarnings(cor.test(zt_til$mTORC1_MetabCore, v, method="spearman"))
  r_nn <- as.numeric(cor(m_nn_mat, v, method="spearman")); r_7d <- as.numeric(cor(m_nn7d_mat, v, method="spearman")); r_803 <- as.numeric(cor(m_nn803_mat, v, method="spearman"))
  r_m41c <- as.numeric(cor(m_m41_mat, v, method="spearman")); r_uni <- as.numeric(cor(m_uni_mat, v, method="spearman")); ro <- as.numeric(cM$estimate)
  data.table(deconv_feature=mc, algorithm=sub("^.*_","",mc), n=sum(!is.na(v)), rho_Mtx_Mac=ro, p_Mtx_Mac=cM$p.value, rho_M41_NoInflam5=cM41,
             rho_Mac_Marker=as.numeric(cK$estimate), p_Mac_Marker=cK$p.value, diff_rho_MtxMac_minus_MacMarker=ro-as.numeric(cK$estimate),
             nn1000_median_rho=median(r_nn), nn1000_q025_rho=quantile(r_nn,0.025), nn1000_q975_rho=quantile(r_nn,0.975),
             nn1000_frac_higher_than_M=mean(r_nn>ro), nn1000_mc_plus1_lower_p=(sum(r_nn<=ro)+1)/1001,
             nn1000_7D_frac_higher_than_M=mean(r_7d>ro), nn1000_803OrthPool_frac_higher_than_M=mean(r_803>ro),
             rematched_M41_nn1000_median_rho=median(r_m41c), rematched_M41_nn1000_frac_higher_than_M41=mean(r_m41c>cM41),
             unif1000_median_rho=median(r_uni), unif1000_frac_higher_than_M=mean(r_uni>ro), rho_mTORC1_MetabCore=as.numeric(cA$estimate))
}))
pol_dt[, nn1000_mc_plus1_twosided_p := pmin(1, 2 * pmin(nn1000_mc_plus1_lower_p, (1000 * nn1000_frac_higher_than_M + 1) / 1001))]
pol_dt[, nn1000_q37_onesided_BH := p.adjust(nn1000_mc_plus1_lower_p, method = "BH")]
pol_dt[, nn1000_q37_twosided_BH := p.adjust(nn1000_mc_plus1_twosided_p, method = "BH")]
m2_mask_p <- pol_dt$deconv_feature %in% paste0("Macrophage M2_", c("QUANTISEQ","CIBERSORT","CIBERSORT-ABS","XCELL"))
pol_dt[m2_mask_p, nn1000_q4_M2family_onesided_BH := p.adjust(nn1000_mc_plus1_lower_p, method = "BH")]
pol_dt[m2_mask_p, nn1000_q4_M2family_twosided_BH := p.adjust(nn1000_mc_plus1_twosided_p, method = "BH")]
stopifnot(!anyNA(pol_dt$nn1000_q37_twosided_BH), all(is.finite(pol_dt$nn1000_q37_twosided_BH)),
          !anyNA(pol_dt[m2_mask_p]$nn1000_q4_M2family_twosided_BH))
fwrite(pol_dt[order(-diff_rho_MtxMac_minus_MacMarker)], file.path(P$res_dir, "04_tcga_multi_algorithm_myeloid_polarization.tsv"), sep="\t")

# Paired M1/M2 bootstrap (B=3,000)
algs_m12 <- c("QUANTISEQ","CIBERSORT","CIBERSORT-ABS","XCELL"); feats_m12 <- c(paste0("Macrophage M1_", algs_m12), paste0("Macrophage M2_", algs_m12))
z_m12 <- as.matrix(zt_til[, c("Mtx_Mac","Mac_Marker",feats_m12), with=FALSE])
calc_m12 <- function(mat){ cm<-cor(mat[,1:2],mat[,-(1:2)],method="spearman"); i<-seq_along(algs_m12); j<-i+4; dm1<-cm[1,i]-cm[2,i]; dm2<-cm[1,j]-cm[2,j]; c(cm[1,i],cm[2,i],dm1,cm[1,j],cm[2,j],dm2,dm1-dm2,cm[1,i]-cm[1,j]) }
set.seed(20261218); est_m12 <- calc_m12(z_m12); boot_m12 <- replicate(3000, calc_m12(z_m12[sample.int(nrow(z_m12),replace=TRUE),])); ci_m12 <- t(apply(boot_m12,1,quantile,c(0.025,0.975)))
fwrite(data.table(bootstrap_replicates=3000L, algorithm=rep(algs_m12,8), contrast=rep(c("rho(M,M1)","rho(K,M1)","rho(M,M1)-rho(K,M1)","rho(M,M2)","rho(K,M2)","rho(M,M2)-rho(K,M2)","diff_M1_minus_diff_M2","rho(M,M1)-rho(M,M2)"),each=4),
                  estimate=est_m12, boot_ci_low=ci_m12[,1], boot_ci_high=ci_m12[,2]), file.path(P$res_dir, "04_tcga_m1_m2_paired_bootstrap.tsv"), sep="\t")

# Three-Level K-M2 Proxy Collinearity & Strict-Matching Threshold Grid!
m2_four <- paste0("Macrophage M2_", algs_m12); m2_mat <- as.matrix(zt_til[, ..m2_four])
g_rho_K <- cor(t(z_tcga[pool,]), ztcga$Mac_Marker, method="spearman")[,1]; g_rho_m2 <- cor(t(z_tcga[pool,]), m2_mat, method="spearman")
s_rho_K <- as.numeric(cor(m_nn5k_mat, ztcga$Mac_Marker, method="spearman")); s_rho_m2 <- cor(m_nn5k_mat, m2_mat, method="spearman")
fwrite(data.table(m2_feature=m2_four,
                  gene_level_926_spear=sapply(m2_four, function(mc) cor(g_rho_K, g_rho_m2[,mc], method="spearman")),
                  set_level_5000_spear=sapply(m2_four, function(mc) cor(s_rho_K, s_rho_m2[,mc], method="spearman")),
                  patient_level_302_spear=sapply(m2_four, function(mc) cor(ztcga$Mac_Marker, m2_mat[,mc], method="spearman"))),
       file.path(P$res_dir, "04_tcga_k_m2_three_level_collinearity.tsv"), sep="\t")

# Self-contained strict-matching denominator grid + 3,000 paired patient bootstrap CIs vs comparator mean
obs_M_m2   <- as.numeric(cor(ztcga$Mtx_Mac, m2_mat, method="spearman"))
obs_M41_m2 <- as.numeric(cor(m41_vec, m2_mat, method="spearman"))
obs_rK_M   <- cor(ztcga$Mtx_Mac, ztcga$Mac_Marker, method="spearman")
obs_sd_M   <- sd(ztcga$Mtx_Mac)
obs_rK_M41 <- cor(m41_vec, ztcga$Mac_Marker, method="spearman")
obs_sd_M41 <- sd(m41_vec)

s_sd_M5k   <- apply(m_nn5k_mat, 2, sd)
s_rK_M41   <- as.numeric(cor(m_m41_5k_mat, ztcga$Mac_Marker, method="spearman"))
s_sd_M41   <- apply(m_m41_5k_mat, 2, sd)
s_m2_M41   <- cor(m_m41_5k_mat, m2_mat, method="spearman")

grid_row <- function(scheme_lbl, rule_lbl, mat_m2, obs_vec, rK_vec, keep_idx) {
  sub_m2 <- mat_m2[keep_idx, , drop = FALSE]
  pcts <- sapply(seq_along(m2_four), function(j) 100 * mean(sub_m2[, j] > obs_vec[j]))
  names(pcts) <- paste0(sub("^Macrophage M2_", "", m2_four), "_pct_gt")
  data.table(scheme = scheme_lbl, rule = rule_lbl, n_sets = length(keep_idx),
             median_rho_K = median(rK_vec[keep_idx]),
             QUANTISEQ_pct_gt = unname(pcts[1]), CIBERSORT_pct_gt = unname(pcts[2]),
             CIBERSORT_ABS_pct_gt = unname(pcts[3]), XCELL_pct_gt = unname(pcts[4]))
}
k01_M      <- which(abs(s_rho_K - obs_rK_M) <= 0.01)
k01sd_M    <- which(abs(s_rho_K - obs_rK_M) <= 0.01 & abs(s_sd_M5k / obs_sd_M - 1) <= 0.05)
k01_M41    <- which(abs(s_rK_M41 - obs_rK_M41) <= 0.01)
k01sd_M41  <- which(abs(s_rK_M41 - obs_rK_M41) <= 0.01 & abs(s_sd_M41 / obs_sd_M41 - 1) <= 0.05)

strict_grid_dt <- rbindlist(list(
  grid_row("M46_seed7282_refK", "all",      s_rho_m2, obs_M_m2,   s_rho_K,  seq_len(ncol(m_nn5k_mat))),
  grid_row("M46_seed7282_refK", "K01",      s_rho_m2, obs_M_m2,   s_rho_K,  k01_M),
  grid_row("M46_seed7282_refK", "K01_sd05", s_rho_m2, obs_M_m2,   s_rho_K,  k01sd_M),
  grid_row("M41_seed7282_refK", "all",      s_m2_M41, obs_M41_m2, s_rK_M41, seq_len(ncol(m_m41_5k_mat))),
  grid_row("M41_seed7282_refK", "K01",      s_m2_M41, obs_M41_m2, s_rK_M41, k01_M41),
  grid_row("M41_seed7282_refK", "K01_sd05", s_m2_M41, obs_M41_m2, s_rK_M41, k01sd_M41)
))
fwrite(strict_grid_dt, file.path(P$res_dir, "04_tcga_strict_matching_m2_grid.tsv"), sep="\t")

set.seed(20261224)
b_m2_ix <- replicate(3000, sample.int(nrow(ztcga), replace = TRUE))
boot_diff_m2 <- function(tg_vec, cmp_mat, lbl) {
  cmp_m <- rowMeans(cmp_mat)
  est_d <- as.numeric(cor(tg_vec, m2_mat, method="spearman")) - colMeans(cor(cmp_mat, m2_mat, method="spearman"))
  bt_d <- apply(b_m2_ix, 2, function(ii) {
    as.numeric(cor(tg_vec[ii], m2_mat[ii, ], method="spearman")) - colMeans(cor(cmp_mat[ii, , drop=FALSE], m2_mat[ii, , drop=FALSE], method="spearman"))
  })
  ci_d <- t(apply(bt_d, 1, quantile, c(0.025, 0.975)))
  data.table(scheme = lbl, M2_output = m2_four, n_sets = ncol(cmp_mat),
             n_patients = nrow(ztcga), bootstrap_replicates = 3000L,
             diff_est = est_d, ci_low = ci_d[, 1], ci_high = ci_d[, 2])
}
m2_diff_boot_dt <- rbindlist(list(
  boot_diff_m2(ztcga$Mtx_Mac, m_nn_mat,                  "NN20_1000"),
  boot_diff_m2(m41_vec,       m_m41_mat,                 "NN20_M41_1000"),
  boot_diff_m2(ztcga$Mtx_Mac, m_nn5k_mat[, k01sd_M],     sprintf("tight_M_%d", length(k01sd_M))),
  boot_diff_m2(m41_vec,       m_m41_5k_mat[, k01sd_M41], sprintf("tight_M41_%d", length(k01sd_M41)))
))
fwrite(m2_diff_boot_dt, file.path(P$res_dir, "04_tcga_m2_comparator_diff_boot3000.tsv"), sep="\t")

# PanImmune UNIFIED on n=298 (+ 302-fit comparison column) + Exact C(46,5) Exhaustive Deletion Audit!
e_pan <- new.env(); load(file.path(P$r1, "immune_ecology/TCGA_CESC_locked_axes_v1/data/raw/tcga_pan_immune_signature.rda"), envir=e_pan)
pis <- e_pan$tcga_pan_immune_signature; pis_mat <- t(as.matrix(pis[,-(1:2)])); colnames(pis_mat) <- make.unique(as.character(pis$SetName))
pis_dt <- as.data.table(pis_mat, keep.rownames="barcode")[, sample := substr(barcode,1,15)][!duplicated(sample)]
zt_pis <- merge(ztcga[, .(sample, Mtx_Mac, Mac_Marker)], pis_dt, by="sample", all.x=TRUE)[match(ztcga$sample, sample)]
ok_p <- which(!is.na(zt_pis$IL8_21978456))
resid_K <- function(Y, kv) { X <- cbind(1, kv); Y - X %*% (solve(crossprod(X)) %*% crossprod(X, Y)) }

# Primary: fit K-residualization on exact n=298 PanImmune subset (matching bootstrap estimand!)
M_r298 <- as.numeric(resid_K(ztcga$Mtx_Mac[ok_p], ztcga$Mac_Marker[ok_p]))
M41_r298 <- as.numeric(resid_K(m41_vec[ok_p], ztcga$Mac_Marker[ok_p]))
Mnn_r298 <- resid_K(m_nn_mat[ok_p,], ztcga$Mac_Marker[ok_p])
Mm41_r298 <- resid_K(m_m41_mat[ok_p,], ztcga$Mac_Marker[ok_p])
Mun_r298 <- resid_K(m_uni_mat[ok_p,], ztcga$Mac_Marker[ok_p])
M_r302_sub <- as.numeric(resid_K(ztcga$Mtx_Mac, ztcga$Mac_Marker))[ok_p]
M41_r302_sub <- as.numeric(resid_K(m41_vec, ztcga$Mac_Marker))[ok_p]

pan_axes <- c("IL8_21978456","GRANS_PCA_16704732","Neutrophils","CSF1_response","Macrophages.M2","Macrophages.M1","IFNG_score_21050467","TGFB_score_21050467")
rk_K_ok <- rank(ztcga$Mac_Marker[ok_p]); rres_ok <- function(Y) resid_K(apply(as.matrix(Y), 2, rank), rk_K_ok)
M_rres <- as.numeric(rres_ok(ztcga$Mtx_Mac[ok_p])); Mnn_rres <- rres_ok(m_nn_mat[ok_p,])
set.seed(20261220); b_ix_p <- replicate(3000, sample(ok_p, length(ok_p), replace=TRUE))
b_pan <- sapply(seq_len(ncol(b_ix_p)), function(b) { ii <- b_ix_p[,b]; as.numeric(cor(as.numeric(resid_K(ztcga$Mtx_Mac[ii],ztcga$Mac_Marker[ii])), as.matrix(zt_pis[ii,..pan_axes]), method="spearman")) - colMeans(cor(resid_K(m_nn_mat[ii,],ztcga$Mac_Marker[ii]), as.matrix(zt_pis[ii,..pan_axes]), method="spearman")) })
b_pan_ci <- t(apply(b_pan, 1, quantile, c(0.025, 0.975)))

afree_pan_dt <- rbindlist(lapply(seq_along(pan_axes), function(i) {
  ax <- pan_axes[i]; y <- as.numeric(zt_pis[[ax]][ok_p])
  ro <- cor(M_r298, y, method="spearman"); r41 <- cor(M41_r298, y, method="spearman")
  rnn <- as.numeric(cor(Mnn_r298, y, method="spearman")); rc41 <- as.numeric(cor(Mm41_r298, y, method="spearman")); run <- as.numeric(cor(Mun_r298, y, method="spearman"))
  yr <- as.numeric(rres_ok(y)); rpo <- cor(M_rres, yr); rpnn <- as.numeric(cor(Mnn_rres, yr))
  p1n <- (sum(rnn>=ro)+1)/1001; p2n <- min(1, 2*min(p1n, (sum(rnn<=ro)+1)/1001))
  p1u <- (sum(run>=ro)+1)/1001; p2u <- min(1, 2*min(p1u, (sum(run<=ro)+1)/1001))
  p1rp <- (sum(rpnn>=rpo)+1)/1001; p2rp <- min(1, 2*min(p1rp, (sum(rpnn<=rpo)+1)/1001))
  data.table(pan_immune_axis=ax, n=length(ok_p), rho_M_given_K_298fit=ro, rho_M_given_K_302fit=cor(M_r302_sub,y,method="spearman"),
             nn1000_median=median(rnn), nn1000_q025=quantile(rnn,0.025), nn1000_q975=quantile(rnn,0.975),
             nn1000_p_plus1_onesided_ge=p1n, nn1000_p_plus1_twosided=p2n,
             rank_partial_M_given_K=rpo, rank_partial_nn1000_median=median(rpnn),
             rank_partial_nn1000_p_plus1_ge=p1rp, rank_partial_nn1000_p_plus1_twosided=p2rp,
             rho_M41_NoInflam5_298fit=r41, rho_M41_NoInflam5_302fit=cor(M41_r302_sub,y,method="spearman"),
             rematched_M41_nn1000_median=median(rc41), rematched_M41_nn1000_p_plus1_ge=(sum(rc41>=r41)+1)/1001,
             patient_boot3000_diff_vs_NNmean=ro-mean(rnn), patient_boot3000_ci_low=b_pan_ci[i,1], patient_boot3000_ci_high=b_pan_ci[i,2],
             unif1000_median=median(run), unif1000_p_plus1_onesided_ge=p1u, unif1000_p_plus1_twosided=p2u)
}))
afree_pan_dt[, `:=`(nn1000_q8_onesided_BH=p.adjust(nn1000_p_plus1_onesided_ge,"BH"),
                    nn1000_q8_twosided_BH=p.adjust(nn1000_p_plus1_twosided,"BH"),
                    unif1000_q8_onesided_BH=p.adjust(unif1000_p_plus1_onesided_ge,"BH"),
                    unif1000_q8_twosided_BH=p.adjust(unif1000_p_plus1_twosided,"BH"),
                    rank_partial_nn1000_q8_BH=p.adjust(rank_partial_nn1000_p_plus1_ge,"BH"),
                    rank_partial_nn1000_q8_twosided_BH=p.adjust(rank_partial_nn1000_p_plus1_twosided,"BH"))]
stopifnot(!anyNA(afree_pan_dt$nn1000_q8_onesided_BH), !anyNA(afree_pan_dt$unif1000_q8_onesided_BH),
          !anyNA(afree_pan_dt$rank_partial_nn1000_q8_BH), !anyNA(afree_pan_dt$rank_partial_nn1000_q8_twosided_BH))
fwrite(afree_pan_dt, file.path(P$res_dir, "04_tcga_afree_myeloid_specificity_benchmark.tsv"), sep="\t")

# UNIFIED 298-fit Exhaustive C(46,5) = 1,370,754 (PRIMARY) + 302-fit sensitivity + joint combo gene names!
Rcpp::cppFunction('
List exh_d5_r5(NumericMatrix Z, NumericMatrix R3, NumericVector sa, NumericVector thr){
  int n=Z.nrow(),p=Z.ncol(),c0=0,c1=0,c2=0,cj=0; long long tot=0;
  double mn0=10.0,mn1=10.0,mn2=10.0;
  std::vector<int> idx(n); std::vector<double> vals(n),rks(n),d0(n),d1(n),d2(n),s1(n),s2(n),s3(n),s4(n);
  double m0=0,m1=0,m2=0,ss0=0,ss1=0,ss2=0; for(int t=0;t<n;++t){m0+=R3(t,0);m1+=R3(t,1);m2+=R3(t,2);} m0/=n;m1/=n;m2/=n;
  for(int t=0;t<n;++t){d0[t]=R3(t,0)-m0;d1[t]=R3(t,1)-m1;d2[t]=R3(t,2)-m2;ss0+=d0[t]*d0[t];ss1+=d1[t]*d1[t];ss2+=d2[t]*d2[t];}
  double i0=1/std::sqrt(ss0),i1=1/std::sqrt(ss1),i2=1/std::sqrt(ss2),im=1/std::sqrt((double)n*((double)n*n-1)/12.0),mr=0.5*(n+1);
  std::vector< std::vector<int> > jidx;
  for(int a=0;a<p-4;++a){const double*pa=&Z(0,a);for(int t=0;t<n;++t)s1[t]=sa[t]-pa[t];
   for(int b=a+1;b<p-3;++b){const double*pb=&Z(0,b);for(int t=0;t<n;++t)s2[t]=s1[t]-pb[t];
    for(int c=b+1;c<p-2;++c){const double*pc=&Z(0,c);for(int t=0;t<n;++t)s3[t]=s2[t]-pc[t];
     for(int d=c+1;d<p-1;++d){const double*pd=&Z(0,d);for(int t=0;t<n;++t)s4[t]=s3[t]-pd[t];
      for(int e=d+1;e<p;++e){const double*pe=&Z(0,e);for(int t=0;t<n;++t){vals[t]=s4[t]-pe[t];idx[t]=t;}
       std::sort(idx.begin(),idx.end(),[&](int u,int v){return vals[u]<vals[v];});
       int t=0;bool ht=false;double ssx=0;while(t<n){int u=t+1;while(u<n&&vals[idx[u]]==vals[idx[t]])++u;double rk=0.5*(t+u+1);if(u-t>1)ht=true;for(int k=t;k<u;++k)rks[idx[k]]=rk-mr;t=u;}
       double ix=im;if(ht){for(int k=0;k<n;++k)ssx+=rks[k]*rks[k];ix=1/std::sqrt(ssx);}
       double dt0=0,dt1=0,dt2=0;for(int k=0;k<n;++k){double rk=rks[k];dt0+=rk*d0[k];dt1+=rk*d1[k];dt2+=rk*d2[k];}
       double r0=dt0*ix*i0,r1=dt1*ix*i1,r2=dt2*ix*i2;
       if(r0<mn0)mn0=r0;if(r1<mn1)mn1=r1;if(r2<mn2)mn2=r2;
       bool b0=r0<=thr[0]+1e-12,b1=r1<=thr[1]+1e-12,b2=r2<=thr[2]+1e-12;
       if(b0)++c0;if(b1)++c1;if(b2)++c2;if(b0&&b1&&b2){++cj; jidx.push_back({a+1,b+1,c+1,d+1,e+1});}++tot;}}}}}
  IntegerMatrix jm(jidx.size(), 5);
  for(size_t i=0;i<jidx.size();++i) for(int k=0;k<5;++k) jm(i,k)=jidx[i][k];
  return List::create(_["total"]=tot,_["counts"]=IntegerVector::create(c0,c1,c2,cj),_["mins"]=NumericVector::create(mn0,mn1,mn2),_["joint_idx"]=jm);
}')
t3 <- c("IL8_21978456","Neutrophils","GRANS_PCA_16704732")
R3 <- sapply(t3, function(ax) rank(as.numeric(zt_pis[[ax]][ok_p])))
Z46_298 <- resid_K(t(z_tcga[M, ok_p, drop=FALSE]), ztcga$Mac_Marker[ok_p])
Z46_302 <- apply(t(z_tcga[M,]), 2, function(g) as.numeric(resid_K(g, ztcga$Mac_Marker)))[ok_p,]
th_298 <- sapply(t3, function(ax) cor(M41_r298, as.numeric(zt_pis[[ax]][ok_p]), method="spearman"))
th_302 <- sapply(t3, function(ax) cor(M41_r302_sub, as.numeric(zt_pis[[ax]][ok_p]), method="spearman"))
ex298 <- exh_d5_r5(Z46_298, R3, rowSums(Z46_298), th_298)
ex302 <- exh_d5_r5(Z46_302, R3, rowSums(Z46_302), th_302)
fmt_j <- function(jm) paste(apply(jm, 1, function(r) paste(M[r], collapse="+")), collapse=" ; ")
fwrite(rbind(
  data.table(fit_population="Primary_298fit_298eval", pan_axis=t3, rho_M41=th_298, min_across_all_1370754=ex298$mins,
             n_le_M41=ex298$counts[1:3], total_combos=ex298$total, exact_freq=ex298$counts[1:3]/ex298$total,
             n_joint_all3=ex298$counts[4], joint_combo_list=fmt_j(ex298$joint_idx)),
  data.table(fit_population="Sensitivity_302fit_298eval", pan_axis=t3, rho_M41=th_302, min_across_all_1370754=ex302$mins,
             n_le_M41=ex302$counts[1:3], total_combos=ex302$total, exact_freq=ex302$counts[1:3]/ex302$total,
             n_joint_all3=ex302$counts[4], joint_combo_list=fmt_j(ex302$joint_idx))
), file.path(P$res_dir, "04_tcga_exhaustive_c46_5_deletions.tsv"), sep="\t")

# Fixed-5 M - M41 paired patient bootstrap (n=298, B=3,000, K re-fit)
bt_m41_mat <- sapply(seq_len(ncol(b_ix_p)), function(b) {
  ii <- b_ix_p[, b]
  rm <- as.numeric(resid_K(ztcga$Mtx_Mac[ii], ztcga$Mac_Marker[ii]))
  r41 <- as.numeric(resid_K(m41_vec[ii], ztcga$Mac_Marker[ii]))
  YY <- as.matrix(zt_pis[ii, ..t3])
  as.numeric(cor(rm, YY, method="spearman") - cor(r41, YY, method="spearman"))
})
pt_m41_diff <- sapply(t3, function(ax) cor(M_r298, as.numeric(zt_pis[[ax]][ok_p]), method="spearman") - cor(M41_r298, as.numeric(zt_pis[[ax]][ok_p]), method="spearman"))
ci_m41_diff <- t(apply(bt_m41_mat, 1, quantile, c(0.025, 0.975)))
fwrite(data.table(pan_axis=t3, n=length(ok_p), bootstrap_replicates=3000L, diff_M_minus_M41=pt_m41_diff, ci_low=ci_m41_diff[,1], ci_high=ci_m41_diff[,2]),
       file.path(P$res_dir, "04_tcga_m_minus_m41_boot3000_n298.tsv"), sep="\t")

# Re-matched true M45 (-CXCL2) & M44 (-CXCL2,-SERPINB9) myeloid specificity sensitivity
M45_t <- mods$Mtx_Mac_45_NoCXCL2; M44_t <- mods$Mtx_Mac_44_NoCXCL2_SERPINB9
stopifnot(length(M45_t)==45L, length(M44_t)==44L)
m45_44_dt <- rbindlist(lapply(list(list("M46_Primary", M), list("M45_NoCXCL2_bg10660", M45_t), list("M44_NoCXCL2_SERPINB9_bg10654", M44_t)), function(pr) {
  nm <- pr[[1]]; gs <- pr[[2]]
  mv <- colMeans(z_tcga[gs, ]); sets_t <- draw_nn_sets(gs, pool, ft6, 1000, 7282)
  nn_m <- sapply(sets_t, function(s) colMeans(z_tcga[s, ]))
  pct_m2 <- 100 * colMeans(sweep(cor(nn_m, m2_mat, method="spearman"), 2, as.numeric(cor(mv, m2_mat, method="spearman"))) > 0)
  mr <- as.numeric(resid_K(mv[ok_p], ztcga$Mac_Marker[ok_p])); nnr <- resid_K(nn_m[ok_p, ], ztcga$Mac_Marker[ok_p])
  rp <- as.numeric(cor(mr, as.matrix(zt_pis[ok_p, ..pan_axes]), method="spearman"))
  rn <- cor(nnr, as.matrix(zt_pis[ok_p, ..pan_axes]), method="spearman")
  p1 <- (colSums(sweep(rn, 2, rp) >= 0) + 1) / 1001; q8 <- p.adjust(p1, "BH")[1:3]
  data.table(module=nm, n_genes=length(gs), dropped_genes=paste(setdiff(M, gs), collapse=","),
             QUANTISEQ_M2_pct_gt=pct_m2[1], CIBERSORT_M2_pct_gt=pct_m2[2], CIBERSORT_ABS_M2_pct_gt=pct_m2[3], XCELL_M2_pct_gt=pct_m2[4],
             IL8_NN20_1sided_q8=q8[1], GRANS_NN20_1sided_q8=q8[2], Neutrophils_NN20_1sided_q8=q8[3])
}))
fwrite(m45_44_dt, file.path(P$res_dir, "04_tcga_m45_m44_myeloid_sensitivity.tsv"), sep="\t")

# TCGA missingness & DGIdb
ztcga[, rad_clean := fifelse(is.na(radiation_therapy)|!nzchar(radiation_therapy),"Missing",fifelse(radiation_therapy%in%c("YES","NO"),radiation_therapy,"Discrepancy"))]
ztcga[, chemo_recorded := !is.na(chemotherapy_regimen_type)&nzchar(chemotherapy_regimen_type)]
fwrite(rbind(
  ztcga[, .(group_type="By_Primary_Response_Availability", group=ifelse(is_miss[1],"Missing_Primary_Response","Evaluable_Primary_Response"), n_total=.N, OS_events=sum(OS,na.rm=TRUE), PFI_events=sum(PFI,na.rm=TRUE), n_resp_evaluable=sum(!is.na(resp_bin)), n_nonCR=sum(resp_bin=="nonCR",na.rm=TRUE), pct_stage_III_IV=round(mean(stage_bin=="III_IV",na.rm=TRUE)*100,1), mean_mTOR_Mtx_Div=mean(mTOR_Mtx_Div,na.rm=TRUE), n_chemo_recorded=sum(chemo_recorded,na.rm=TRUE)), by=.(is_miss=is.na(resp_bin))][,-"is_miss"],
  ztcga[, .(group_type="By_Radiation_Record", group=rad_clean[1], n_total=.N, OS_events=sum(OS,na.rm=TRUE), PFI_events=sum(PFI,na.rm=TRUE), n_resp_evaluable=sum(!is.na(resp_bin)), n_nonCR=sum(resp_bin=="nonCR",na.rm=TRUE), pct_stage_III_IV=round(mean(stage_bin=="III_IV",na.rm=TRUE)*100,1), mean_mTOR_Mtx_Div=mean(mTOR_Mtx_Div,na.rm=TRUE), n_chemo_recorded=sum(chemo_recorded,na.rm=TRUE)), by=rad_clean][,-"rad_clean"]
), file.path(P$res_dir, "04_tcga_missingness_and_treatment_audit.tsv"), sep="\t")
file.copy(file.path(P$ref_dir, "dgidb_module_interactions_ref.tsv"), file.path(P$res_dir, "04_dgidb_module_drug_interactions.tsv"), overwrite = TRUE)

# ==========================================================
# 9. Sensitivity analyses:
#    (a) Complete TCGA Denominator Flow (303/302/295/284/289/283/210/208)
#    (b) Variance Decomposition of D = A - M & 3,000-Bootstrap CIs
#    (c) Direct A vs M vs D vs Free A+M Cox Comparison & Exact Standardized Constraint Test
#    (d) Same-Patient 4-Model Direct Test of R(D) vs R(A) (X9, X10, ABS, Joint13)
#    (e) GSE44001 Sequential Adjustment Trajectory & Excluded Legacy Cohorts Audit
#    (f) Purity-Adjusted (n=289) M-K / M-Strict127 Bonf4 CIs & 100,000-Draw Strict Matching q37
# ==========================================================
ok_b295 <- complete.cases(ztcga[, .(age_at_initial_pathologic_diagnosis, stage_bin, hist_grp, Prolif_Core, CAF_Marker)])
ok_a289 <- complete.cases(ztcga[, .(ABSOLUTE_purity, ABSOLUTE_ploidy)])
ok_j283 <- ok_b295 & ok_a289
ok_p284 <- ok_b295 & ztcga$OS.time > 0 & ztcga$PFI.time > 0
ok_r210 <- !is.na(ztcga$resp_bin)
ok_r208 <- ok_b295 & ok_r210

denom_flow_r8 <- rbindlist(list(
  data.table(subset_id = "Primary_HiSeqV2_303", n = ncol(mhi), OS_events = NA_integer_, PFI_events = NA_integer_, nonCR_events = NA_integer_, SD_A = NA_real_, SD_M = NA_real_, SD_D = NA_real_, note = "All -01 primary tumors for within-cohort gene-wise z standardization"),
  data.table(subset_id = "Survival_CDR_302", n = nrow(ztcga), OS_events = sum(ztcga$OS), PFI_events = sum(ztcga$PFI), nonCR_events = sum(ztcga$resp_bin == "nonCR", na.rm = TRUE), SD_A = sd(ztcga$mTORC1_MetabCore), SD_M = sd(ztcga$Mtx_Mac), SD_D = sd(ztcga$mTOR_Mtx_Div), note = "CDR survival cohort & primary 302-SD scaling reference"),
  data.table(subset_id = "Baseline_Complete_295", n = sum(ok_b295), OS_events = sum(ztcga$OS[ok_b295]), PFI_events = sum(ztcga$PFI[ok_b295]), nonCR_events = sum(ztcga$resp_bin[ok_b295] == "nonCR", na.rm = TRUE), SD_A = sd(ztcga$mTORC1_MetabCore[ok_b295]), SD_M = sd(ztcga$Mtx_Mac[ok_b295]), SD_D = sd(ztcga$mTOR_Mtx_Div[ok_b295]), note = "7 missing FIGO stage excluded; Base/Base+K/Stacked-RoR cohort"),
  data.table(subset_id = "Positive_FollowUp_284", n = sum(ok_p284), OS_events = sum(ztcga$OS[ok_p284]), PFI_events = sum(ztcga$PFI[ok_p284]), nonCR_events = sum(ztcga$resp_bin[ok_p284] == "nonCR", na.rm = TRUE), SD_A = sd(ztcga$mTORC1_MetabCore[ok_p284]), SD_M = sd(ztcga$Mtx_Mac[ok_p284]), SD_D = sd(ztcga$mTOR_Mtx_Div[ok_p284]), note = "11 zero-time censors excluded from n=295; time-varying RoR & IPCW-RMST"),
  data.table(subset_id = "ABSOLUTE_Matched_289", n = sum(ok_a289), OS_events = sum(ztcga$OS[ok_a289]), PFI_events = sum(ztcga$PFI[ok_a289]), nonCR_events = sum(ztcga$resp_bin[ok_a289] == "nonCR", na.rm = TRUE), SD_A = sd(ztcga$mTORC1_MetabCore[ok_a289]), SD_M = sd(ztcga$Mtx_Mac[ok_a289]), SD_D = sd(ztcga$mTOR_Mtx_Div[ok_a289]), note = "13 missing ABSOLUTE calls excluded; purity-adjusted 3q & M2 partial-rank cohort"),
  data.table(subset_id = "Joint_Complete_283", n = sum(ok_j283), OS_events = sum(ztcga$OS[ok_j283]), PFI_events = sum(ztcga$PFI[ok_j283]), nonCR_events = sum(ztcga$resp_bin[ok_j283] == "nonCR", na.rm = TRUE), SD_A = sd(ztcga$mTORC1_MetabCore[ok_j283]), SD_M = sd(ztcga$Mtx_Mac[ok_j283]), SD_D = sd(ztcga$mTOR_Mtx_Div[ok_j283]), note = "Intersection of n=295 & n=289 (6 missing-stage cases in n=289 have 0 OS/PFI events)"),
  data.table(subset_id = "Response_Evaluable_210", n = sum(ok_r210), OS_events = sum(ztcga$OS[ok_r210]), PFI_events = sum(ztcga$PFI[ok_r210]), nonCR_events = sum(ztcga$resp_bin[ok_r210] == "nonCR"), SD_A = sd(ztcga$mTORC1_MetabCore[ok_r210]), SD_M = sd(ztcga$Mtx_Mac[ok_r210]), SD_D = sd(ztcga$mTOR_Mtx_Div[ok_r210]), note = "Apparent response ROC & DeLong cohort"),
  data.table(subset_id = "Response_BaseComplete_208", n = sum(ok_r208), OS_events = sum(ztcga$OS[ok_r208]), PFI_events = sum(ztcga$PFI[ok_r208]), nonCR_events = sum(ztcga$resp_bin[ok_r208] == "nonCR"), SD_A = sd(ztcga$mTORC1_MetabCore[ok_r208]), SD_M = sd(ztcga$Mtx_Mac[ok_r208]), SD_D = sd(ztcga$mTOR_Mtx_Div[ok_r208]), note = "50x5-fold ridge CV & 208-SD two-stage IPW (86 blank + 1 discrepancy missing in n=295)")
))
fwrite(denom_flow_r8, file.path(P$res_dir, "04_tcga_denominator_flow.tsv"), sep = "\t", na = "NA")

# (b) Variance decomposition of D = A - M
vdecomp_fn <- function(df_in) {
  vA <- var(df_in$mTORC1_MetabCore); vM <- var(df_in$Mtx_Mac); vD <- var(df_in$mTOR_Mtx_Div)
  cAM <- cov(df_in$mTORC1_MetabCore, df_in$Mtx_Mac)
  c(SD_A = sqrt(vA), SD_M = sqrt(vM), SD_D = sqrt(vD),
    share_VarA = vA / vD, share_VarM = vM / vD, share_neg2CovAM = -2 * cAM / vD,
    equal_split_A = cov(df_in$mTOR_Mtx_Div, df_in$mTORC1_MetabCore) / vD,
    R2_D_explained_by_A = cor(df_in$mTOR_Mtx_Div, df_in$mTORC1_MetabCore)^2,
    r_DA = cor(df_in$mTOR_Mtx_Div, df_in$mTORC1_MetabCore),
    r_DM = cor(df_in$mTOR_Mtx_Div, df_in$Mtx_Mac),
    r_AM = cor(df_in$mTORC1_MetabCore, df_in$Mtx_Mac))
}
set.seed(20260804L)
v_obs <- vdecomp_fn(ztcga)
v_bt  <- replicate(3000L, vdecomp_fn(ztcga[sample.int(nrow(ztcga), replace = TRUE)]))
fwrite(data.table(metric = names(v_obs), estimate = as.numeric(v_obs),
                  ci_low = apply(v_bt, 1, quantile, 0.025), ci_high = apply(v_bt, 1, quantile, 0.975)),
       file.path(P$res_dir, "04_tcga_D_variance_decomposition.tsv"), sep = "\t", na = "NA")

# (c) Direct A vs M vs D vs Free A+M Cox comparison (n=283 Joint13 & Joint14 + BaseK n=295)
z302_fn <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
zt_cmp <- copy(ztcga)
for (cn in c("mTORC1_MetabCore","Mtx_Mac","mTOR_Mtx_Div","mTOR_MacMarker_Div","Mac_Marker","Prolif_Core","CAF_Marker","MYC_NoOverlap","ROS_Antiox","ISR11_NoOverlap","Hypoxia_NoOverlap")) {
  zt_cmp[[paste0("z_", cn)]] <- z302_fn(ztcga[[cn]])
}
cmp_specs <- list(
  BaseK_295   = c("age_at_initial_pathologic_diagnosis","stage_bin","hist_grp","z_Prolif_Core","z_CAF_Marker","z_Mac_Marker"),
  Joint13_283 = c("age_at_initial_pathologic_diagnosis","stage_bin","hist_grp","z_Prolif_Core","z_CAF_Marker","z_Mac_Marker","ABSOLUTE_purity","ABSOLUTE_ploidy","z_MYC_NoOverlap","z_ROS_Antiox","z_ISR11_NoOverlap"),
  Joint14_283 = c("age_at_initial_pathologic_diagnosis","stage_bin","hist_grp","z_Prolif_Core","z_CAF_Marker","z_Mac_Marker","ABSOLUTE_purity","ABSOLUTE_ploidy","z_MYC_NoOverlap","z_ROS_Antiox","z_ISR11_NoOverlap","z_Hypoxia_NoOverlap")
)
amd_rows <- list()
for (ep_i in c("OS", "PFI")) {
  tc_i <- paste0(ep_i, ".time")
  for (sp_nm in names(cmp_specs)) {
    cv_i <- cmp_specs[[sp_nm]]
    d_i  <- zt_cmp[complete.cases(zt_cmp[, c(tc_i, ep_i, cv_i), with = FALSE])]
    fA  <- coxph(reformulate(c("z_mTORC1_MetabCore", cv_i), response = sprintf("Surv(%s,%s)", tc_i, ep_i)), data = d_i)
    fM  <- coxph(reformulate(c("z_Mtx_Mac", cv_i),          response = sprintf("Surv(%s,%s)", tc_i, ep_i)), data = d_i)
    fD  <- coxph(reformulate(c("z_mTOR_Mtx_Div", cv_i),     response = sprintf("Surv(%s,%s)", tc_i, ep_i)), data = d_i)
    fAM <- coxph(reformulate(c("z_mTORC1_MetabCore","z_Mtx_Mac", cv_i), response = sprintf("Surv(%s,%s)", tc_i, ep_i)), data = d_i)
    bAM <- coef(fAM)[1:2]; VAM <- vcov(fAM)[1:2, 1:2]
    w_exact <- c(1 / sd(ztcga$mTORC1_MetabCore), 1 / sd(ztcga$Mtx_Mac))
    z_w <- sum(w_exact * bAM) / sqrt(as.numeric(t(w_exact) %*% VAM %*% w_exact))
    sA <- summary(fA); sD <- summary(fD); sAM <- summary(fAM)
    amd_rows[[length(amd_rows) + 1L]] <- data.table(
      endpoint = ep_i, specification = sp_nm, n = fD$n, events = fD$nevent, n_slopes_single = length(coef(fD)),
      A_HR = sA$conf.int[1,1], A_CI_low = sA$conf.int[1,3], A_CI_high = sA$conf.int[1,4], A_p = sA$coefficients[1,5], A_AIC = AIC(fA),
      D_HR = sD$conf.int[1,1], D_CI_low = sD$conf.int[1,3], D_CI_high = sD$conf.int[1,4], D_p = sD$coefficients[1,5], D_AIC = AIC(fD),
      free_A_in_AM_HR = sAM$conf.int[1,1], free_M_in_AM_HR = sAM$conf.int[2,1],
      free_M_CI_low = sAM$conf.int[2,3], free_M_CI_high = sAM$conf.int[2,4], free_M_p = sAM$coefficients[2,5], AM_AIC = AIC(fAM),
      LRT_AM_vs_A_p = pchisq(as.numeric(2*(logLik(fAM)-logLik(fA))), 1, lower.tail = FALSE),
      LRT_AM_vs_D_chisq = as.numeric(2*(logLik(fAM)-logLik(fD))),
      LRT_AM_vs_D_p = pchisq(as.numeric(2*(logLik(fAM)-logLik(fD))), 1, lower.tail = FALSE),
      Wald_exact_constraint_p = 2 * pnorm(-abs(z_w))
    )
  }
}
fwrite(rbindlist(amd_rows), file.path(P$res_dir, "04_cox_A_M_D_AM_direct_comparison.tsv"), sep = "\t", na = "NA")

# (d) Same-patient 4-model direct test of R(D) vs R(A)
set(zt_cmp, j = "z_X10", value = z302_fn(zt_cmp$Hypoxia_X10_C7orf68))
set(zt_cmp, j = "z_L8",  value = z302_fn(zt_cmp$mTOR_Lipo8))
set(zt_cmp, j = "z_G5",  value = z302_fn(zt_cmp$mTOR_Glyco5))
ror_1score <- function(s_col, x_col, cv_i) {
  d_i <- zt_cmp[complete.cases(zt_cmp[, c("OS.time","OS","PFI.time","PFI", cv_i), with = FALSE])]
  fo <- coxph(reformulate(c(s_col, x_col, cv_i), response = "Surv(OS.time,OS)"), data = d_i, x = TRUE)
  fp <- coxph(reformulate(c(s_col, x_col, cv_i), response = "Surv(PFI.time,PFI)"), data = d_i, x = TRUE)
  bo <- unname(coef(fo)[x_col] - coef(fo)[s_col]); bp <- unname(coef(fp)[x_col] - coef(fp)[s_col])
  io <- residuals(fo, type = "dfbeta")[, 2] - residuals(fo, type = "dfbeta")[, 1]
  ip <- residuals(fp, type = "dfbeta")[, 2] - residuals(fp, type = "dfbeta")[, 1]
  list(id = d_i$sample, n = nrow(d_i), OS = fo$nevent, PFI = fp$nevent, b = bo - bp, I = io - ip, se = sqrt(sum((io - ip)^2)))
}
ror_2cmp <- function(sl, sr, xc, lbl, cv_i) {
  L <- ror_1score(sl, xc, cv_i); R <- ror_1score(sr, xc, cv_i)
  stopifnot(identical(L$id, R$id))
  dl <- L$b - R$b; se <- sqrt(sum((L$I - R$I)^2))
  data.table(comparison = lbl, left_score = sl, right_score = sr, hypoxia = xc,
             n = L$n, OS_events = L$OS, PFI_events = L$PFI,
             RoR_left = exp(L$b), RoR_left_CI_low = exp(L$b - qnorm(0.975)*L$se), RoR_left_CI_high = exp(L$b + qnorm(0.975)*L$se), RoR_left_p = 2*pnorm(-abs(L$b/L$se)),
             RoR_right = exp(R$b), RoR_right_CI_low = exp(R$b - qnorm(0.975)*R$se), RoR_right_CI_high = exp(R$b + qnorm(0.975)*R$se), RoR_right_p = 2*pnorm(-abs(R$b/R$se)),
             direct_ratio_left_over_right = exp(dl), direct_CI_low = exp(dl - qnorm(0.975)*se), direct_CI_high = exp(dl + qnorm(0.975)*se),
             direct_p = 2 * pnorm(-abs(dl / se)))
}
ror_da_dt <- rbindlist(list(
  ror_2cmp("z_mTOR_Mtx_Div", "z_mTORC1_MetabCore", "z_Hypoxia_NoOverlap", "R(D)_vs_R(A)_BaseK_X9", cmp_specs$BaseK_295),
  ror_2cmp("z_mTOR_Mtx_Div", "z_mTORC1_MetabCore", "z_X10",               "R(D)_vs_R(A)_BaseK_X10", cmp_specs$BaseK_295),
  ror_2cmp("z_mTOR_Mtx_Div", "z_mTORC1_MetabCore", "z_Hypoxia_NoOverlap", "R(D)_vs_R(A)_ABS_X9", c(cmp_specs$BaseK_295, "ABSOLUTE_purity", "ABSOLUTE_ploidy")),
  ror_2cmp("z_mTOR_Mtx_Div", "z_mTORC1_MetabCore", "z_Hypoxia_NoOverlap", "R(D)_vs_R(A)_Joint13_X9", cmp_specs$Joint13_283),
  ror_2cmp("z_L8",           "z_G5",               "z_Hypoxia_NoOverlap", "R(Lipo8)_vs_R(Glyco5)_BaseK_X9", cmp_specs$BaseK_295)
))
fwrite(ror_da_dt, file.path(P$res_dir, "04_tcga_same_patient_RoR_D_vs_A.tsv"), sep = "\t", na = "NA")

# (e) GSE44001 sequential adjustment & excluded legacy cohorts audit
z44_dt <- fread(file = file.path(P$res_dir, "04_gse44001_scores_and_clinical.tsv"), na.strings = c("", "NA"))
for (cn in c("mTORC1_MetabCore","Mtx_Mac","mTOR_Mtx_Div","Prolif_Core","CAF_Marker","global_mean")) z44_dt[[paste0("z_", cn)]] <- z302_fn(z44_dt[[cn]])
set(z44_dt, j = "stage_hi", value = as.integer(z44_dt$stage %in% c("IB2", "IIA")))
g44_specs <- list(Univ = character(), Stage_Diam = c("stage_hi","diam"),
                  Stage_Diam_Pro_CAF = c("stage_hi","diam","z_Prolif_Core","z_CAF_Marker"),
                  Full_MV_GlobalMean = c("stage_hi","diam","z_Prolif_Core","z_CAF_Marker","z_global_mean"))
g44_traj <- rbindlist(lapply(names(g44_specs), function(sp_nm) {
  cv_g <- g44_specs[[sp_nm]]
  rbindlist(lapply(c("z_mTOR_Mtx_Div","z_mTORC1_MetabCore","z_Mtx_Mac"), function(tm) {
    fg <- coxph(reformulate(c(tm, cv_g), response = "Surv(dfs_time, dfs_event)"), data = z44_dt)
    sg <- summary(fg)
    data.table(cohort = "GSE44001", specification = sp_nm, score = sub("^z_", "", tm),
               n = fg$n, events = fg$nevent, HR = sg$conf.int[1,1], CI_low = sg$conf.int[1,3], CI_high = sg$conf.int[1,4], p_value = sg$coefficients[1,5])
  }))
}))
fwrite(g44_traj, file.path(P$res_dir, "04_gse44001_adjustment_trajectory.tsv"), sep = "\t", na = "NA")

# (f) Purity-adjusted (n=289) M-K & M-Strict127 Bonf4 CIs + 100,000-draw strict matching q37
rk_cols <- function(X) { out <- matrixStats::colRanks(as.matrix(X), ties.method = "average", preserveShape = TRUE); colnames(out) <- colnames(X); out }
rk_res  <- function(X, zv) qr.resid(qr(cbind(1, rank(zv))), rk_cols(X))

keep_p289 <- which(is.finite(ztcga$ABSOLUTE_purity))
pur_v <- ztcga$ABSOLUTE_purity
M_v <- ztcga$Mtx_Mac; K_v <- ztcga$Mac_Marker
nn5k_mat <- m_nn5k_mat
rhoK_target <- cor(M_v, K_v, method = "spearman"); sdM_target <- sd(M_v)
tight127_ix <- which(abs(drop(cor(nn5k_mat, K_v, method = "spearman")) - rhoK_target) <= 0.01 &
                     abs(matrixStats::colSds(nn5k_mat) / sdM_target - 1) <= 0.05)
stopifnot(length(tight127_ix) == 127L)

# Fast 100,000-draw strict sampling
ft6_scaled <- scale(ft6[c(pool, M), , drop = FALSE])
ranks_p926 <- apply(as.matrix(dist(ft6_scaled))[pool, M], 2, order)[1:65, ]
zz_p926    <- t(z_tcga[pool, ])
set.seed(480127L)
sims_100k_strict <- do.call(cbind, lapply(1:40, function(bi) {
  dm <- replicate(2500L, {
    used <- logical(length(pool)); ch <- integer(46L); ord <- sample.int(46L); rv <- sample.int(20L, 46L, replace = TRUE)
    for (j in ord) { opt <- ranks_p926[, j]; pk <- opt[!used[opt]][rv[j]]; ch[j] <- pk; used[pk] <- TRUE }
    ch
  })
  vm <- as.matrix(zz_p926 %*% Matrix::sparseMatrix(i = c(dm), j = rep(seq_len(2500L), each = 46L), x = 1/46, dims = c(length(pool), 2500L)))
  c1 <- which(abs(matrixStats::colSds(vm) / sdM_target - 1) <= 0.05)
  c2 <- which(abs(drop(cor(vm[, c1, drop = FALSE], K_v, method = "spearman")) - rhoK_target) <= 0.01)
  vm[, c1[c2], drop = FALSE]
}))
stopifnot(ncol(sims_100k_strict) == 2493L)

Y37_all <- as.matrix(zt_til[, ..my_cols_all])
m2_4names <- c("Macrophage M2_QUANTISEQ", "Macrophage M2_CIBERSORT", "Macrophage M2_CIBERSORT-ABS", "Macrophage M2_XCELL")

eval_37_r8 <- function(null_m, adj_p, lbl) {
  ii <- if (adj_p) keep_p289 else seq_along(M_v)
  tr <- function(mm) if (adj_p) rk_res(mm[ii, , drop = FALSE], pur_v[ii]) else rk_cols(mm[ii, , drop = FALSE])
  R  <- cor(tr(cbind(M_v, K_v, null_m)), tr(Y37_all))
  rM <- R[1, ]; rK <- R[2, ]; rN <- R[-(1:2), , drop = FALSE]; Bn <- nrow(rN)
  gt <- colSums(sweep(rN, 2, rM, "-") > 0)
  p2 <- pmin(1, 2 * (1 + pmin(gt, Bn - gt)) / (Bn + 1))
  dt <- data.table(scheme = lbl, n = length(ii), purity_adjusted = adj_p, n_null_sets = Bn,
                   deconv_output = colnames(Y37_all), rho_M = rM, rho_K = rK,
                   null_mean = colMeans(rN), diff_M_minus_null = rM - colMeans(rN),
                   frac_null_gt_M = gt / Bn, p_twosided = p2, q37_BH = p.adjust(p2, "BH"))
  dt[deconv_output %in% m2_4names, q4_BH := p.adjust(p_twosided, "BH")]
  dt
}
m2_r8_emp <- rbindlist(list(
  eval_37_r8(nn5k_mat[, 1:1000], FALSE, "NN20_1000_Raw302"),
  eval_37_r8(nn5k_mat[, 1:1000], TRUE,  "NN20_1000_Purity289"),
  eval_37_r8(sims_100k_strict,   FALSE, "Strict100k_2493_Raw302"),
  eval_37_r8(sims_100k_strict,   TRUE,  "Strict100k_2493_Purity289")
))
fwrite(m2_r8_emp, file.path(P$res_dir, "04_tcga_m2_purity_and_100k_strict.tsv"), sep = "\t", na = "NA")

# Export per-set purity-adjusted (n=289) correlations for M, K, and all 2,493 strict-matched sets (for Fig. 5A real KDEs!)
R_strict2493_pur <- cor(rk_res(cbind(M_v, K_v, sims_100k_strict)[keep_p289, , drop = FALSE], pur_v[keep_p289]),
                        rk_res(Y37_all[keep_p289, m2_4names, drop = FALSE], pur_v[keep_p289]))
stopifnot(nrow(R_strict2493_pur) == 2495L, ncol(R_strict2493_pur) == 4L)
nulls2493_dt <- as.data.table(R_strict2493_pur)
nulls2493_dt[, set_id := c("M", "K", sprintf("StrictSet_%04d", seq_len(ncol(sims_100k_strict))))]
setcolorder(nulls2493_dt, c("set_id", m2_4names))
fwrite(nulls2493_dt, file.path(P$res_dir, "04_tcga_m2_strict2493_purity289_nulls.tsv"), sep = "\t", na = "NA")

# Purity-adjusted & unadjusted 3,000 patient-level bootstrap replicates for Bonf4 CIs for (M - K) and (M - Strict127Mean)
v_s127_mat <- nn5k_mat[, tight127_ix, drop = FALSE]
boot_m2_r8 <- rbindlist(lapply(c(FALSE, TRUE), function(adj_p) {
  ii <- if (adj_p) keep_p289 else seq_along(M_v)
  fn1 <- function(ix) {
    tr <- function(mm) if (adj_p) rk_res(mm[ix, , drop = FALSE], pur_v[ix]) else rk_cols(mm[ix, , drop = FALSE])
    R  <- cor(tr(cbind(M_v, K_v, v_s127_mat)), tr(Y37_all[, m2_4names]))
    c(setNames(R[1, ], paste0("rhoM__", m2_4names)),
      setNames(R[2, ], paste0("rhoK__", m2_4names)),
      setNames(R[1, ] - R[2, ], paste0("M_minus_K__", m2_4names)),
      setNames(R[1, ] - colMeans(R[-(1:2), , drop = FALSE]), paste0("M_minus_Strict127Mean__", m2_4names)))
  }
  set.seed(20261224L)
  obs <- fn1(ii); bm <- replicate(3000L, fn1(sample(ii, replace = TRUE)))
  qb <- t(apply(bm, 1, quantile, probs = c(0.025, 0.975, 0.025/4, 1 - 0.025/4), names = FALSE))
  data.table(n = length(ii), purity_adjusted = adj_p, contrast_id = names(obs),
             estimate = as.numeric(obs), ci95_low = qb[,1], ci95_high = qb[,2], bonf4_low = qb[,3], bonf4_high = qb[,4])
}))
fwrite(boot_m2_r8, file.path(P$res_dir, "04_tcga_m2_purity_boot3000_bonf4.tsv"), sep = "\t", na = "NA")

cat("=== R10 SCRIPT 04 SUMMARY ===\n")
print(ror_da_dt[, .(comparison, n, round(RoR_left, 4), round(RoR_right, 4), round(direct_ratio_left_over_right, 4), round(direct_CI_low, 4), round(direct_CI_high, 4), signif(direct_p, 4))])
print(m2_r8_emp[deconv_output %in% m2_4names, .(scheme, n, n_null_sets, deconv_output, round(rho_M, 3), round(q4_BH, 4), round(q37_BH, 4))])
print_runtime_footer("04_clinical_endpoints_and_myeloid_benchmarks_R10.R")

# Data inputs

The production pipeline starts from a **prepared input directory**. It reads deposited matrices and study-specific derivatives, including pseudobulk counts, annotations, ortholog tables and processed spatial data. The external data tree is separate from the code. Downloading the accession records alone leaves some of these inputs missing. Obtain or recreate the corresponding preprocessing outputs before running the full workflow.

Pass the absolute path of the directory containing the four folders below to the runner, or set `MTOR_DATA_ROOT` to that path. The directory names follow `scripts/00_config.R`. Keep spelling, case, compression and filenames unchanged. Use a fresh working copy of the code if any input changes, as derived cell summaries can be reused from the local `cache/` directory.

## Data sources

| Analysis | Source identifiers |
| --- | --- |
| Macrophage perturbation and ortholog mapping | GEO GSE235046 |
| Cell lineage and longitudinal analysis | GEO GSE197461, GSE297041, GSE236738 |
| Single-cell progression and external comparisons | GEO GSE208653, OMIX001005, OMIX002494, ArrayExpress E-MTAB-11948 |
| Spatial expression | GEO GSE208654 (Visium), GSE316098 (GeoMx) |
| Paired bulk expression | GEO GSE297038, with the gene annotation from GSE151666 |
| Additional expression and outcome cohorts | GEO GSE44001 (GPL14951), GSE151666, GSE168009 |
| Tumor expression, clinical endpoints, purity and immune estimates | TCGA-CESC, UCSC Xena, TCGA-CDR, ABSOLUTE, TIMER2.0 and PanCanAtlas immune signatures |

Follow the source repositories’ access and reuse conditions. Keep the external inputs, generated case-level tables and logs outside version control.

## Production input layout

Each heading is a directory relative to `MTOR_DATA_ROOT`. Paths in the blocks are relative to that directory. The production snapshot contains 29 individually named files and 67 files in the grouped inputs below, about 5.95 GB total. This count covers the subset used by the workflow, including four images counted for the spatial file inventory.

### `cesc_specific_candidate_reboot_2026-07-28/`

```text
bulk_gate/TCGA_CESC_fixed11_v1/cache/TCGA_mastercalls.abs_tables_JSedit.fixed.txt
data/frozen_inputs/gse235046_all_gene_evidence__GSE235046_all_genes_five_contrast_evidence.tsv.gz
data/frozen_inputs/gse235046_core_gene_sets__mitoxyperilysis_core_gene_sets_long.tsv
data/frozen_inputs/gse235046_raw_counts__GSE235046_Count_table.txt.gz
data/frozen_inputs/gse235046_sample_design__GSE235046_sample_design.csv
data/frozen_inputs/tcga_pancancer_survival__survival.tsv
immune_ecology/GSE197461_locked_axes_v1/preprocessing/GSE197461_patient_lineage_pseudobulk_singlet_counts.rds
immune_ecology/TCGA_CESC_locked_axes_v1/data/raw/tcga_TIL.rda
immune_ecology/TCGA_CESC_locked_axes_v1/data/raw/tcga_pan_immune_signature.rda
immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz
manuscript_revision_v18_20260805_expert_major_revision/analysis/data/TCGA_CESC_Xena_clinicalMatrix.tsv
preprocessing/GSE297041/GSE297041_cell_metadata_minimal.tsv.gz
preprocessing/GSE297041/GSE297041_patient_time_cluster_pseudobulk_counts.rds
preprocessing/GSE297041/GSE297041_patient_time_lineage_pseudobulk_counts.rds
spatial_ecology/GSE316098_locked_axes_v1/data/processed/GSE316098_spatial_preprocessed.rds
tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz
tables/GSE297041_patient_time_cell_composition.tsv
```

The `cache/` folder inside the external ABSOLUTE path contains a required upstream file. The runner writes its own cache under the project directory.

The same root contains the following four folders under `progression_ecology/raw/`.

| Subdirectory | Files used |
| --- | --- |
| `GSE208653/extracted/` | Nine matched sets with suffixes `.matrix.mtx.gz`, `.features.tsv.gz` and `.barcodes.tsv.gz`. Preserve source prefixes because the code assigns stages from filenames. |
| `GSE208654/extracted/` | Four matched sets with the same suffixes and four `.jpg.gz` images. The inventory counts all nonhidden files. The analysis does not use image coordinates. |
| `OMIX001005/extracted/` | 13 `*.count.txt` matrices, cells in rows. The input list is defined by `om1_samples` in script 02. |
| `OMIX002494/extracted/` | Five post-treatment `*.1.txt` matrices, genes in rows. Script 02 selects the files listed in `om2_samples`. |

### `cesc_crt_mitoxy_2026-07-28/`

```text
metadata/GPL14951_probe_to_symbol.tsv.gz
metadata/GSE151666_GPL21290_phenotype.tsv
metadata/GSE44001_GPL14951_phenotype.tsv
preprocessing/E-MTAB-11948/E_MTAB_11948_patient_tissue_lineage_pseudobulk_counts.rds
preprocessing/GSE236738/GSE236738_cell_metadata_minimal.tsv.gz
preprocessing/GSE236738/GSE236738_patient_treatment_lineage_pseudobulk_counts.rds
preprocessing/GSE44001/GSE44001_GPL14951_expression_matrix.rds
raw/GSE151666/GSE151666_cervix_institute_68_fpkm.tsv.gz
raw/GSE168009/GSE168009_Raw_count.txt.gz
raw/GSE297038/GSE297038_17pairs_counts_merged.tsv.gz
```

Under `raw/E-MTAB-11948/`, provide the three pairs matching `sample[1-3]matrix.mtx.gz` and `sample[1-3]features.tsv.gz`.

### `stad_sc_reboot_2026-07-27/`

```text
candidate_discovery_v1/patient_level_lineage_screen/GSE235046_human_ortholog_evidence.tsv.gz
```

### `mitoxyperilysis_core_rebuild_2026-07-26/`

```text
tables/GSE235046_core_pathway_overrepresentation.tsv.gz
```

## Reference assets

Relative to the project root, script 04 reads `ref_data/dgidb_module_interactions_ref.tsv`. Script 05 uses the archived `ref_data/frozen_p2_assets/Fig4.pdf` and `ref_data/frozen_p2_assets/Graphical_Abstract.svg` directly. These two graphics are copied into the output set.

## Additional inputs for independent checks

Run the eight independent checks after generating the production results. The primary runner does not require the additional paths in this section. All paths below are relative to `MTOR_DATA_ROOT`.

| Script prefix | Additional dependencies beyond the production inputs and outputs |
| --- | --- |
| `iv00_round10` | None |
| `iv00_round9` | GSE235046 counts, design and core gene sets at the original paths |
| `iv01` | None |
| `iv02` | Optional CGCI-HTMCP-CC and GSE52903 records listed below |
| `iv03` | GSE316098 raw linear counts and metadata |
| `iv04` | None |
| `iv05` | GSE235046 counts and design at the original paths, plus GSE297038 phenotype data |
| `iv06` | None |

```text
GSE235046/GSE235046_Count_table.txt.gz
GSE235046/seed_signature/GSE235046_sample_design.csv
mitoxyperilysis_core_rebuild_2026-07-26/tables/mitoxyperilysis_core_gene_sets_long.tsv
cesc_crt_mitoxy_2026-07-28/metadata/GSE297038_GPL24676_phenotype.tsv
cesc_specific_candidate_reboot_2026-07-28/spatial_ecology/GSE316098_locked_axes_v1/data/raw/GSE316098_raw.counts.linear.formatted.csv.gz
cesc_specific_candidate_reboot_2026-07-28/spatial_ecology/GSE316098_locked_axes_v1/tables/GSE316098_sample_metadata.tsv
```

The first three files match the corresponding copies under `data/frozen_inputs/` byte for byte in the reference snapshot. The optional excluded-cohort audit in `iv02` also looks under `cesc_specific_candidate_reboot_2026-07-28/` for the following historical records.

```text
external_validation/CGCI_HTMCP_CC_locked_once_v1/tables/CGCI_HTMCP_CC_locked_scores_and_clinical.tsv.gz
external_validation/GSE52903_locked_once_v1/tables/GSE52903_locked_scores_and_OS.tsv.gz
manifests/CGCI_HTMCP_CC/CGCI_HTMCP_CC_STAR_Counts_manifest.tsv
data/raw/CGCI_HTMCP_CC/**/*star_gene_counts.tsv
```

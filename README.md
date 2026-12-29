# Cervical cancer compartment scores

Analysis code for *Compartment-specific metabolic and myeloid transcription in cervical cancer and the limits of bulk scoring during chemoradiotherapy*.

This study examines how epithelial and myeloid expression patterns contribute to scores measured in mixed tumor samples. The workflow connects macrophage perturbation data, single-cell and spatial profiles, paired specimens collected during chemoradiotherapy, and clinical cohorts.

## Getting started

1. Prepare the input files listed in [DATA.md](DATA.md). The pipeline uses study-specific annotations, mapped gene sets, processed matrices and clinical tables alongside deposited data. These files are not distributed here.
2. Set up the [software environment](README_REPRODUCIBILITY.md). Use a fresh checkout for each input snapshot.
3. Run the statistical analysis from the repository root.

~~~bash
export MTOR_DATA_ROOT="/absolute/path/to/prepared_inputs"
bash run_analysis.sh "$MTOR_DATA_ROOT"
python3 checks/compare_tables.py --analysis-only
~~~

The checksum check covers the 118 analysis outputs before figure assembly. The analysis writes tables to `results/` and progress logs to `logs/`. It does not require the manuscript or pre-rendered graphics. To run the eight independent checks, prepare the extra files listed in [DATA.md](DATA.md) and run the following command.

~~~bash
bash run_validation.sh "$MTOR_DATA_ROOT"
~~~

## Reproduce the figures and supplements

The complete pipeline includes the statistical analysis, so you can run it directly. Figure 4 and the graphical abstract are preserved reference assets. To restore them from the study's Additional file 7, use the import command below. The importer verifies both checksums before writing to the reference directory.

~~~bash
python3 tools/import_assets.py /path/to/Additional_file_7_Reproducible_Code_Archive.zip
bash run_all_R10.sh "$MTOR_DATA_ROOT"
python3 checks/verify_package_integrity_R10_hardened.py --mode post-production --root .
python3 checks/compare_tables.py
~~~

The figure builder renders Figures 1–3 and 5 and Supplementary Figures S1–S3. It checks that reordering source rows leaves the plots unchanged. The full pipeline generates 119 result files, including the figure provenance table. The full checksum check covers these files and 31 figure assets. Word export is optional and requires local manuscript Markdown files. The repository excludes patient-level datasets, analysis outputs, author records and editorial correspondence.

## Source map

| Path | Purpose |
| --- | --- |
| [scripts/00](scripts/00_config.R) | Shared paths, score definitions and statistical helpers |
| [scripts/01](scripts/01_perturbation_and_compartment_discovery_R10.R) | Perturbation contrasts, ortholog enrichment and discovery gene sets |
| [scripts/02](scripts/02_scrna_umaps_spatial_and_cna_R10.R) | Single-cell annotation, progression analyses and spatial comparisons |
| [scripts/03](scripts/03_ccrt_longitudinal_remodeling_R10.R) | Paired treatment changes, composition and synthetic bulk decomposition |
| [scripts/04](scripts/04_clinical_endpoints_and_myeloid_benchmarks_R10.R) | Clinical models, missingness analyses and matched myeloid controls |
| [scripts/05](scripts/05_draw_publication_figures_R10.py) | Figures, graphical checks and panel provenance |
| [scripts/06](scripts/06_build_human_genomics_submission_R10.R) | Supplementary tables and source archive |
| [scripts/07](scripts/07_export_native_ooxml_docx_R10.py) | Optional Word export |
| [independent_validation](independent_validation/) | Parallel calculations and sensitivity checks |
| [checks](checks/) | Additional checks for statistical outputs and figure integrity |

## Reference environment

The study used R 4.4.1 on macOS with data.table 1.18.2.1, Matrix 1.7.5, survival 3.8.6, pROC 1.18.5, timeROC 0.4 and Rcpp 1.1.1. Independent checks used matrixStats 1.5.0. Figure reproduction was tested with Python 3.13, NumPy 2.5.4, Matplotlib 3.11.2 and Pillow 13.0.0. Rendering can vary across platforms.

## Version and interpretation

This source release follows the R10 study definitions. It keeps the original analysis filenames for traceability. The replication seed 480127 is labeled `ReferenceSeed480127` in the independent matching check. Supplementary archives rebuilt from this checkout include the current source text and therefore have a different archive checksum from the submitted source package.

The scores describe transcriptional patterns. They do not directly measure kinase activity, macrophage polarization or clinical treatment benefit.

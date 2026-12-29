# Reproducing the compartment score analyses

Run the commands below from a fresh working directory. The input directory must already contain the prepared matrices, annotations, mapping tables and clinical files used by the study. See DATA.md in the source repository for the input layout. Keep external data outside the checkout.

## Software

Use Bash, R 4.4 or later and Python 3.9 or later. The R scripts require data.table, Matrix, survival, pROC, timeROC and Rcpp. Install a C++ compiler compatible with R for the compiled routines. The additional validation scripts also use matrixStats. The figure code requires NumPy, Matplotlib and Pillow. The Word exporter uses the Python standard library.

For the reference environment, use Python 3.13 and install the packages in requirements.txt. The versions recorded for the analysis are listed in the repository README.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
Rscript -e 'install.packages(c("data.table", "Matrix", "survival", "pROC", "timeROC", "Rcpp", "matrixStats"), repos="https://cloud.r-project.org")'
~~~

The R command installs the versions offered by the configured repository. An exact version match can require archived R packages. The standalone supplementary ZIP omits requirements.txt. Its Python dependencies are NumPy 2.5.4, Matplotlib 3.11.2 and Pillow 13.0.0 in the reference environment.

## Complete production run

The two files in ref_data/frozen_p2_assets are required for figure assembly. In the supplementary archive they are already present. In a source checkout lacking those assets, use the import command in the repository README first.

~~~bash
python3 verify_package_integrity_R10.py --mode code-archive --root .
bash run_all_R10.sh "/path/to/prepared_inputs"
python3 verify_package_integrity_R10.py --mode post-production --root .
~~~

The first four stages generate study tables. Stage 5 renders seven figures, checks the effect of reordering input rows, copies the two reference graphics, and records figure provenance. Stage 6 exports supplementary tables and archives the production source. Stage 7 runs only for available manuscript sources. A code-only run skips all three Word documents.

Inspect the log files under logs/ if a stage fails. The post-production check compares figure bytes against the study versions. Differences in graphics libraries, system fonts or compression can change those bytes. Use the reference software versions in the repository to investigate any discrepancies.

The production archive regenerated from this repository records the current source files, including edited documentation and diagnostics. Its checksum therefore differs from the original supplementary archive. The statistical outputs and figure checks use the study definitions.

Manuscript checks and the full negative-control suite require separate editorial materials. They do not run in the code-only workflow.

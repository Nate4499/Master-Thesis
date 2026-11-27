# Tandem duplication in the oat pangenome

This thesis project investigates tandem gene duplication across oat lines. It compares synteny-based and hierarchical orthogroup (HOG) frameworks and uses tissue-level RNA-seq expression to study dosage constraint and functional divergence. A downstream case study maps DroughtDB genes to syntenic oat genes.

## Repository layout

| Directory | Purpose |
|---|---|
| [`master_thesis/code/frameworks/`](master_thesis/code/frameworks/) | Prepare MCScanX inputs, run duplication and collinearity tools, aggregate kallisto expression estimates, and build the synteny and HOG frameworks. |
| [`master_thesis/code/analysis/`](master_thesis/code/analysis/) | Analyze tandem-cluster expression, assemble the final cluster-level table, and run the DroughtDB case study. |
| [`master_thesis/code/functional_enrichment/`](master_thesis/code/functional_enrichment/) | Join Mercator annotations, prepare enrichment tables, and run enrichment in R with clusterProfiler. |
| [`master_thesis/code/method_comparison/`](master_thesis/code/method_comparison/) | Compare expression-divergence metrics and retain the exploratory comparison notebook. |
| [`master_thesis/code/visualization/`](master_thesis/code/visualization/) | Generate figures from framework, analysis, and enrichment outputs. Earlier experiments are under `archive/`. |

The directories follow the stages at which files are created or used. For example, the framework notebooks build reusable gene- and cluster-level tables, while the analysis notebooks derive expression labels from those tables. The visualization notebooks consume those outputs.

## Setup and run order

Open each notebook with **its own directory as the kernel working directory**. Active notebooks resolve project inputs and outputs under `../../input/`, `../../intermediate/`, and `../../output/` from that directory. Create the required output subdirectories before running a notebook. This archive contains source code. A full rerun needs the original datasets and intermediate files where indicated by the notebook cells.

The notebooks use Python and R. Key dependencies include pandas, a Parquet backend, NumPy, SciPy, statsmodels, rpy2, DESeq2, clusterProfiler, Matplotlib, seaborn, and Plotly. The MCScanX notebook expects executables under `~/MCScanX-master/`. To build the tandem-cluster helper, run `c++ -O2 detect_tandem_clusters.cc -o detect_tandem_clusters` from `master_thesis/code/frameworks/`. The optional OrthoFinder archive extraction cell expects `ORTHOFINDER_ARCHIVE_DIR` when enabled. Place kallisto abundance files under `input/kallisto_native/`.

1. Run [MCScanX preprocessing](master_thesis/code/frameworks/run_mcscanx_tools.ipynb) and [expression preprocessing](master_thesis/code/frameworks/preprocess_expression_data.ipynb). Check the handoff between the MCScanX working directories and the tandem-cluster inputs expected by the framework notebooks.
2. Build the [synteny framework](master_thesis/code/frameworks/build_synteny_framework.ipynb) and [HOG framework](master_thesis/code/frameworks/build_hog_framework.ipynb). The HOG notebook also refers to a precomputed Super-HOG table.
3. Run the [tandem-cluster analysis](master_thesis/code/analysis/analyse_tandem_clusters.ipynb). Then [prepare functional annotations and enrichment inputs](master_thesis/code/functional_enrichment/prepare_functional_enrichment.ipynb) and [run enrichment](master_thesis/code/functional_enrichment/functional_enrichment.ipynb). The enrichment preparation uses duplication classes joined to the framework and dosage and divergence results from the cluster analysis.
4. [Merge the analyses](master_thesis/code/analysis/summarize_results.ipynb) into the final cluster-level Parquet table, including dosage constraint, expression patterns, divergence, and Mercator annotations.
5. Use the resulting tables for [method comparison](master_thesis/code/method_comparison/compare_functional_divergence.ipynb), the [DroughtDB case study](master_thesis/code/analysis/analyse_drought_db.ipynb), and [figures](master_thesis/code/visualization/). The method-comparison notebook includes exploratory cells. The notebooks named `test*.ipynb` are historical explorations with their original data paths.

## Main outputs

| Output | Contents |
|---|---|
| `synteny_framework_clusterwise_all_analysis_summarized.parquet` | Cluster-level summary with expression patterns, dosage constraint, divergence labels, and functional annotations. |
| `allgenes_functional_enrichments_by_duplication_types.csv` | Enrichment across duplication classes. |
| `dosage_constraint_functional_enrichments_by_constraint_and_tissue.csv` | Enrichment by dosage-constraint category and tissue. |
| `functional_divergence_functional_enrichments_by_divergence_and_tissue.csv` | Enrichment by divergence category and tissue. |
| DroughtDB mapping and count tables | Syntenic gene matches across oat lines, a GS7 subset, and inputs for the heatmap and per-line count table. Some notebook-generated filenames retain the original `drouth_db` spelling. |

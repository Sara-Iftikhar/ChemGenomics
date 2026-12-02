# Chemical Genomics Analysis

This repository contains code and tools for high-throughput chemical genomics screening of *Klebsiella pneumoniae* clinical isolates across 214 growth conditions, including corrected IRIS colony assay files, figure-generation scripts, and an NGBoost-based command-line predictor that estimates strain fitness from genome assemblies.

---

## Contents

| Component | Description |
|---|---|
| `iris_processed_file/` | Manually corrected IRIS colony assay files (`*_modified.iris`) |
| `OriginalAnalysis/Figures_FitnessValue.R` | R script to generate all fitness, GWAS, AMR, pan-genome, and ML figures |
| `fitness-predictor/` | CLI tool to predict bacterial fitness from genome FASTA (conda / Docker) |
| Revision analyses | Scripts and data for the manuscript revision, available on Zenodo (see [Revision Analyses](#revision-analyses)) |

---

## IRIS Processed Files

The `iris_processed_file/` directory contains corrected IRIS colony assay files (`*_modified.iris`). Raw IRIS measurements record zero-size colonies that may represent poor growth, normal growth, or overgrowth rather than true absences. Each zero-size colony was manually reviewed and reclassified before being written back into the corrected `_modified.iris` files used for downstream fitness analysis.

---

## Original Analysis

### Data availability

Input data are not stored in this repository due to file size. Download from Zenodo:

**Data DOI:** https://doi.org/10.5281/zenodo.24627675

`Figures_FitnessValue.R` reads its input from the absolute path `/OriginalData/`, so place the downloaded files there (or mount the folder at `/OriginalData`, e.g. `docker run -v "$PWD/OriginalData:/OriginalData" ...`):

```text
/OriginalData/
├── *.csv, *.tsv, *.Rtab, *.fa    # tables listed below
├── conditions/plate_layout_1-4.tsv   # move the four plate_layout_*.tsv files here
└── *.zip                         # unzip before running
```

```bash
cd /OriginalData && mkdir -p conditions && mv plate_layout_*.tsv conditions/
for z in *.zip; do unzip -q "$z"; done
Rscript /path/to/repo/OriginalAnalysis/Figures_FitnessValue.R
```

### Data files

| Path | Description |
|---|---|
| `fitness_matrix.csv` | Main absolute-fitness matrix for ML and condition-level analyses |
| `AMR_stress_virulence_genes.csv` | AMR gene matrix used for resistance feature analysis and plotting |
| `AMRFinder_results.tsv` | AMRFinder output with detected AMR, virulence, and related gene annotations |
| `condition_metadata.csv` | Metadata linking conditions to categories, chemicals, and chemical classes |
| `gene_locus_tags.csv` | Isolate/gene annotation table for pan-genome and prediction analyses |
| `gene_presence_absence.Rtab` | Roary-style gene presence/absence matrix |
| `gene_group_presence_absence.tsv` | Group-level gene presence/absence table |
| `SNP_pangenome_GWAS_results.csv` | Combined SNP and pan-genome GWAS hit table |
| `isolate_clusters.csv` | ML cluster assignments for cluster-level analysis |
| `pangenome_pleiotropy.csv` | Genes associated with multiple conditions or traits |
| `pan_genome_reference.fa` | Pan-genome FASTA reference |
| `predictive_total_importance.csv` | Aggregated feature-importance table |
| `SHAP_top_features.csv` | SHAP-based feature importance from ML models |
| `SNP_GWAS_annotated.csv` | Annotation table for SNP GWAS hits |
| `plasmid_replicons.tsv` | ARG/plasmid annotation summary |
| `isolate_distance_matrix.csv` | Pairwise distance matrix for clustering and visualization |
| `kleborate_results.tsv` | Combined results table for downstream analysis |
| `plate_layout_1.tsv` … `plate_layout_4.tsv` | Layouts of the four plates: isolate at each colony position (row, column); move to `conditions/` before running |
| `IRIS_colony_measurements.zip` | Raw IRIS colony assay result files |
| `prediction_results.zip` | ML prediction result files |
| `pangenome_GWAS.zip` | Pan-genome GWAS result files |
| `SNP_GWAS.zip` | SNP GWAS result files |

---

## Fitness Predictor

Predict the absolute fitness of a bacterial strain under different growth conditions from a genome FASTA file using NGBoost probabilistic regression.

### File structure

```
fitness-predictor/
├── predict.py                  # Main prediction script
├── environment.yml             # Conda environment definition
├── requirements.txt            # Pip dependencies
├── pan_genome_reference.fa     # BLAST reference (pan-genome genes)
├── gene_annotations.csv        # Gene annotations (used by --explain)
└── models.tar.gz               # Archive of 160 trained NGBoost models (extracts to models/*.joblib)
```

### Installation

**Option 1 — Conda**

```bash
conda install -c gzhoubioinf -c bioconda -c conda-forge fitness-predictor
```

Then download models and reference data (one time):

```bash
fitness-predict --download-data ~/fitness_data
cd ~/fitness_data
```

Run predictions from `~/fitness_data`:

```bash
# List all available conditions (160 total)
fitness-predict --list

# Predict fitness for a strain
fitness-predict -c <condition> -p /path/to/genome.fasta

# Predict with gzipped FASTA
fitness-predict -c <condition> -p /path/to/genome.fasta.gz

# Custom BLAST thresholds (default: identity=95, coverage=80)
fitness-predict -c <condition> -p /path/to/genome.fasta --identity 80 --coverage 60

# Explain prediction with SHAP gene contributions
fitness-predict -c <condition> -p /path/to/genome.fasta --explain

# Show top 30 genes instead of the default 20
fitness-predict -c <condition> -p /path/to/genome.fasta --explain --top-n 30
```

**Option 2 — Docker**

```bash
docker pull gzhoubioinf09/fitness-predictor:v0.2.0

# List available conditions
docker run --rm gzhoubioinf09/fitness-predictor:v0.2.0 --list

# Predict fitness (e.g. condition=Doripenem0125ugml, FASTA in current directory)
docker run --rm -v "$(pwd):/data" gzhoubioinf09/fitness-predictor:v0.2.0 -c <condition> -p /data/genome.fasta

# Custom BLAST thresholds
docker run --rm -v "$(pwd):/data" gzhoubioinf09/fitness-predictor:v0.2.0 -c <condition> -p /data/genome.fasta --identity 80 --coverage 60

# SHAP explanation
docker run --rm -v "$(pwd):/data" gzhoubioinf09/fitness-predictor:v0.2.0 -c <condition> -p /data/genome.fasta --explain

# SHAP explanation with top 30 genes
docker run --rm -v "$(pwd):/data" gzhoubioinf09/fitness-predictor:v0.2.0 -c <condition> -p /data/genome.fasta --explain --top-n 30
```

### Output

```
Condition      : Doripenem0125ugml
FASTA          : genome.fasta
Genes detected : 412 / 4751
Fitness (mean) : 1.0842
95% CI         : [0.8901, 1.2783]

Result saved   : genome_Doripenem0125ugml_prediction.csv
```

- **Fitness > 1** — strain grows better than the median strain on the plate
- **Fitness ≈ 1** — strain grows at the median rate
- **Fitness < 1** — strain grows worse than the median strain on the plate

Up to two CSV files are saved alongside the input FASTA:

| File | Contents |
|---|---|
| `genome_<condition>_prediction.csv` | One-row summary: condition, fasta, genes_hit, total_genes, fitness_mean, ci95_lower, ci95_upper |
| `genome_<condition>_shap.csv` | Top `--top-n` present genes (default 20): gene, shap, effect, annotation *(only with `--explain`)* |

With `--explain`, SHAP gene contributions are also printed:

```
SHAP (baseline fitness with no genes: 0.7485)
  Gene                           SHAP      Effect      Annotation
  ---------------------------- ----------  ----------  ----------
  blaCTXM~~~blaCTXM15          +0.14676  promotes    CTX-M family extended-spectrum class A beta-lactamase
  group_5082                   -0.08161  reduces     Transposase
  group_8522                   +0.07659  promotes    ...
```

- **Baseline** — predicted fitness of a hypothetical strain with no pan-genome genes
- **SHAP value** — additive contribution of each present gene; values across all present genes sum to `fitness − baseline` (the printed table and CSV show the top `--top-n`)
- **promotes / reduces** — whether carrying that gene raises or lowers fitness in this condition

### How it works

1. The input genome is BLASTed against a pan-genome reference (`pan_genome_reference.fa`)
2. Gene presence/absence is determined from BLAST hits (identity ≥ 95%, coverage ≥ 80% by default)
3. A pre-trained NGBoost model predicts fitness and a 95% confidence interval from the gene vector

Models were trained on 160 conditions using GWAS-significant genes (Benjamini-Hochberg p < 0.05) as features and Spearman rho as the validation metric (80/20 train/test split).

### Accepted input formats

| Extension | Supported |
|---|---|
| `.fasta`, `.fa`, `.fna` | Yes |
| `.fasta.gz`, `.fa.gz`, `.fna.gz` | Yes (decompressed automatically) |
| `.fasta.bz2`, `.fasta.zst` | No |

---

## Revision Analyses

Analyses added during manuscript revision. Their scripts and data are in the Zenodo release ([10.5281/zenodo.24627675](https://doi.org/10.5281/zenodo.24627675); `Revision_*.zip`, `OriginalData.zip`), in which isolates are identified by **BioSample accession** and only the **1,462 study isolates** and **214 conditions** are kept.

### Setup

Place the revised dataset in `OriginalData/` and extract all `Revision_*.zip` files in the project root:

```text
.
├── OriginalData/
└── Revision/
    ├── Clonality_analysis/
    ├── EdgeEffect_analysis/
    ├── GWAS_concordance/
    ├── ML_analysis/
    ├── Opacity_analysis/
    ├── Overfitting_analysis/
    ├── Pangenome_plasmid_mapping/
    ├── Phylogenetic_tree/
    ├── Plasmid_analysis/
    └── Supplementary_tables/
```

Each analysis folder (except `Pangenome_plasmid_mapping`, which provides output only, and `Supplementary_tables`) has one script named after the folder, an `output/` folder and, where needed, an `input/` folder. Run from the project root:

```bash
Rscript Revision/Plasmid_analysis/Plasmid_analysis.R
```

Required R packages: `tidyverse`, `patchwork`, `scales`, `ragg`, `broom`, `fixest`, `progressr`, `ape`, `phangorn`, `ggtree`, `ggtreeExtra` (Bioconductor).

### Analyses

| Folder | Analysis | Main outputs |
|---|---|---|
| `Phylogenetic_tree` | Phylogeny annotated with ST, resistance and virulence | `FigureS3A_*` panels (Figure S3A), rooted trees (`.nwk`) |
| `Clonality_analysis` | Genomic vs phenotypic similarity, including by SNP-distance interval (Figure S3B); GWAS robustness to clone pruning | `phenotypic_similarity/` (incl. `FigureS3B_*`), `clone_pruning_comparison_0.001/` and `_010/` |
| `EdgeEffect_analysis` | Plate edge-effect correction and its effect on GWAS | corrected fitness, `spatial_sensitivity.csv`, `GWAS_spatial_concordance`<br><br>`additional/` (code not included): `pangenome_GWAS_spatially_corrected.tsv` (pan-genome GWAS on spatially corrected fitness, all results in one table); `SNP_GWAS_significant_spatially_corrected.csv` (significant SNP GWAS hits, FDR < 0.05) |
| `GWAS_concordance` | Pan-genome and AMR/stress/virulence gene associations supported by both Scoary and pyseer, with their chromosomal or plasmid context (Figure S7) | `Figure_S7/Figure_S7` (Figure S7), `FINAL_Pangenome_*.tsv`, `FINAL_ARG_*.tsv`, summary tables<br><br>Provided (code not included): `SNP_GWAS_concordant_hits.tsv` (SNPs), `AMR_stress_virulence_GWAS.xlsx` (with column definitions) |
| `Pangenome_plasmid_mapping` | Genomic context of pan-genome genes: chromosomal or plasmid location of each gene, inferred from long-read assemblies of 175 isolates | `Pangenome_plasmid_mapping.tsv`<br>All BLAST hits of pan-genome genes against the chromosomal and plasmid contigs of the 175 isolates, with location (chromosome or plasmid), plasmid replicon and contig length per hit<br><br>`Gene_presence_absence_best_plasmid_mapping.tsv`<br>Best hit per gene (13,750 genes) with its location and replicon, the BLAST–Panaroo agreement for the gene and the gene's presence/absence in the 1,462 isolates |
| `ML_analysis` | Performance of the fitness-prediction models across models, feature sets and condition categories | `Figure5B_*`, `Figure5C_*`, `FigureS9_*`, `Manuscript_*.csv` summary tables |
| `Opacity_analysis` | (A) ST and capsule effects on colony area vs opacity; (B) size–opacity concordance and ST23 deviation | `TableS3_*` (Table S3), `FigureS4_*` (Figure S4), ST/capsule results, concordance tables |
| `Overfitting_analysis` | Train–test gaps and feature counts of the fitness models | `FigureS10A_*` (Figure S10A) |
| `Plasmid_analysis` | Replicon vs cargo fitness effects (LMMs, matching, ONT linkage, copy number) | `FigureS6_*` (Figure S6), `TableS4_*` (Table S4), supporting `Figure_*` and `Table_*` files |
| `Supplementary_tables` | Supplementary tables of the manuscript (no script) | `SupplementalTableS1.xlsx` (conditions), `SupplementalTableS2.xlsx` (Kleborate genotypes of the 1,462 isolates), `SupplementalTableS5.xlsx` (condition index per figure) |

### Input files

Files in each analysis's own `input/` folder (the bold rows list other analysis outputs and `OriginalData/` files it also reads):

| File | Description |
|---|---|
| **`Phylogenetic_tree`** | *also reads `kleborate_results.tsv` from `OriginalData/`* |
| `core_SNP_tree.nwk` | FastTree phylogeny of the 1,462 isolates from the core-SNP alignment |
| **`Clonality_analysis`** | *also reads `fitness_matrix.csv` from `OriginalData/`* |
| `pairwise_SNP_distances.tsv` | Pairwise SNP distances between all isolates |
| `pangenome_GWAS_all_isolates.csv` | Pan-genome GWAS (Scoary) results per condition, all isolates |
| `pangenome_GWAS_pruned_0.001.csv` | The same GWAS after clone pruning at threshold 0.001 (10 replicates) |
| `pangenome_GWAS_pruned_0.1.csv` | The same GWAS after clone pruning at threshold 0.10 (10 replicates) |
| **`EdgeEffect_analysis`** | *also reads `IRIS_colony_measurements.zip` and `plate_layout_1-4.tsv` from `OriginalData/`* |
| `pyseer/original/`, `pyseer/spatial/` | pyseer GWAS per condition on original and spatially corrected fitness |
| **`GWAS_concordance`** | *also reads `pyseer/original/` from `EdgeEffect_analysis`, `Pangenome_plasmid_mapping.tsv` from `Pangenome_plasmid_mapping`, and `condition_metadata.csv` from `OriginalData/`* |
| `pangenome_GWAS_Scoary.csv` | Pan-genome GWAS (Scoary) results per condition |
| `BLAST_Panaroo_gene_agreement.tsv` | Per-gene agreement (Pearson r) between BLAST-detected and Panaroo gene presence |
| `panaroo_gene_presence_absence.csv` | Pan-genome gene presence/absence with gene annotations (Panaroo) |
| `roary_gene_presence_absence.csv` | The same in Roary format |
| `AMR_stress_virulence_GWAS_all.tsv` | Scoary and pyseer results for AMR, stress and virulence genes (AMRFinder) |
| `AMRFinder_long_read_hits.tsv` | AMRFinder hits on long-read chromosomes and plasmids |
| **`ML_analysis`** | *also reads `fitness_matrix.csv` and `condition_metadata.csv` from `OriginalData/`* |
| `ML_results_all_runs.csv` | Per-run ML results (five runs) for every condition, model, feature set and split; Part 1 averages these into `all_models_mean_sd_five_runs.csv` in `output/` (model performance, mean ± SD over five runs, per condition), which Part 2 and the Opacity and Overfitting analyses use |
| **`Opacity_analysis`** | *also reads `all_models_mean_sd_five_runs.csv` from `ML_analysis`, and `fitness_matrix.csv`, `kleborate_results.tsv`, `condition_metadata.csv` from `OriginalData/`* |
| `isolate_genotypes_TableS2.csv` | Supplementary Table S2: Kleborate genotypes per isolate (ST, K/O locus, virulence and resistance scores) |
| `opacity_matrix.csv` | Colony opacity per isolate and condition |
| **`Overfitting_analysis`** | *also reads `all_models_mean_sd_five_runs.csv` from `ML_analysis`, and `condition_metadata.csv` from `OriginalData/`* |
| `ML_feature_counts.csv` | Number of pan-genome, SNP and unitig features selected per condition (mean ± SD over five runs) |
| **`Plasmid_analysis`** | *reads only its own inputs* |
| `replicon_LMM_results.csv` | LMM estimates per condition × replicon under each model |
| `replicon_VIF.csv` | Collinearity (VIF) between each replicon and the cargo genes |
| `replicon_cargo_cooccurrence.csv` | How often each replicon and cargo gene occur in the same isolate |
| `long_read_replicon_contigs.csv` | Long-read contigs carrying a plasmid replicon, with replicon hit and Kleborate cargo calls; the `Type` column marks plasmids (509) and chromosomes (2) |
| `plasmid_copy_number.csv` | Plasmid copy number per isolate and replicon (in `copy_number/`) |
| `copy_number_fitness_associations.csv` | Correlation between copy number and fitness per condition (in `copy_number/`) |
| `within_ST_matching/` | Within-ST propensity-score matching: matched fitness differences, diagnostics, covariate balance |

Run `ML_analysis` before `Opacity_analysis` and `Overfitting_analysis`, which use its output `all_models_mean_sd_five_runs.csv`.

---

## Contact

For questions, issues, or collaboration, please contact:

| Name | Role | Email |
|---|---|---|
| Ge Zhou | PhD Student, KAUST | ge.zhou@kaust.edu.sa |
| Sara Iftikhar | Research Assistant, KAUST | sara.iftikhar@kaust.edu.sa |

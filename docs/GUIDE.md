# CATFISH user guide

This guide walks through a CATFISH analysis one step at a time. For the one-call version see the [README](../README.md), and for every function and parameter see the [tutorial](../tutorial/CATFISH_tutorial.md).

## Contents

1. [The workflow](#1-the-workflow)
2. [Why five tests](#2-why-five-tests)
3. [Running MAGMA from R](#3-running-magma-from-r)
4. [Gene–gene correlations](#4-genegene-correlations)
5. [Pathways](#5-pathways)
6. [The five tests one at a time](#6-the-five-tests-one-at-a-time)
7. [Combining them with Westfall–Young](#7-combining-them-with-westfallyoung)
8. [Candidate genes](#8-candidate-genes)
9. [Optional packages](#9-optional-packages)
10. [Practical notes](#10-practical-notes)

## 1. The workflow

The GWAS itself is run outside CATFISH (GEMMA, GAPIT, PLINK and so on). CATFISH starts from its SNP-level summary statistics, or from MAGMA gene results if you already have them.

| Step | What it does | Function |
|---|---|---|
| 1 | Gene locations for your genome | `gff3_to_geneloc()`, or a built-in file |
| 2 | Assign SNPs to genes | `magma_annotate()` |
| 3 | Gene-level association, one chromosome at a time | `magma_gene()` |
| 4 | Read all chromosomes back | `magma_read_genes()` |
| 5 | Gene–gene correlations from MAGMA | `magma_genesraw_to_cor_pairs_banded()` |
| 6 | Load pathways | `catfish_load_pathways()`, `catfish_load_gmt()`, `catfish_load_biocyc()` |
| 7 | Pathway test with family-wise error control | `catfish_wy_pathways()` |
| 8 | Rank candidate genes | `gene_prioritize()` |

`catfish_run()` runs all of these in one call.

## 2. Why five tests

The association signal of a pathway can take different shapes, and each test is best at one of them. The shape of a real pathway's signal is not known in advance, so CATFISH runs all five and combines them into one omnibus test with the Cauchy combination (ACAT).

| Signal type | What it looks like | Best tests |
|---|---|---|
| Strong sparse signal | A few genes with very small p-values, the rest near null | ACAT, minP |
| Moderate dense signal | Many genes with modest, consistent signal | Fisher, Stouffer, soft TFisher |
| Weak diffuse enrichment | A small shift across nearly all genes, none significant alone | Stouffer, Fisher |
| Mixed signal | One or a few strong genes plus broader moderate support | soft TFisher, Fisher, ACAT |
| Single-gene proxy | One dominant gene, the rest near null | minP, ACAT (interpret with care) |

![Ranked gene-level association profiles for the five signal types](../man/figures/archetypes.png)

## 3. Running MAGMA from R

Download [MAGMA](https://ctg.cncr.nl/software/magma) and tell CATFISH where it is.

```r
library(CATFISH)
options(magma.path = "/path/to/magma")
magma_path()     # checks that the binary is found
```

### 3.1 Gene locations

```r
gff3_to_geneloc(gff = "reference.gff3", out = "results/species.genes.loc")
```

Gene location files are built in for maize, sorghum, Arabidopsis and fruit fly (`species = "maize"` and so on).

### 3.2 Assign SNPs to genes

```r
ann <- magma_annotate(
  stats_file     = "my_gwas.assoc.txt",
  rename_columns = c(CHR = "chr", SNP = "rs", POS = "ps", PVALUE = "p_wald"),
  gene_loc       = "results/species.genes.loc",
  out_prefix     = "trait",
  out_dir        = "results/annot",
  window         = c(25, 25),          # kb upstream and downstream of each gene
  nonhuman       = TRUE
)
```

`rename_columns` maps CATFISH's column names to the ones in your file. `CHR`, `SNP`, `POS` and `PVALUE` are required.

### 3.3 Gene analysis, one chromosome at a time

```r
magma_gene(
  bfile          = "my_genotypes",     # PLINK files used as the LD reference
  gene_annot     = ann$gene_annot,
  stats_file     = "my_gwas.assoc.txt",
  rename_columns = c(CHR = "chr", SNP = "rs", PVALUE = "p_wald", NMISS = "n_miss"),
  n_total        = 500,
  out_prefix     = "trait",
  out_dir        = "results/magma",
  gene_model     = "snp-wise=mean",
  chroms         = 1:10,
  n_threads      = 4
)
```

The sample size comes either from a per-SNP column (`N`, `NOBS`, or `NMISS` together with `n_total`) or from `n_total` alone. On a cluster, run one chromosome per job with `chroms = <that chromosome>`.

The LD reference should contain the same individuals as the GWAS. A reference built from a different or larger set of individuals gives MAGMA the wrong SNP correlations, and the gene p-values are then miscalibrated.

**Gene model.** The SNP-wise mean model gives well-calibrated gene p-values when the GWAS itself is well calibrated. The SNP-wise top model, and `multi=snp-wise` which includes it, can be inflated in panels with long-range LD.

### 3.4 Read all chromosomes back

```r
genes <- magma_read_genes(dir = "results/magma", pattern = "^trait_chr.*\\.genes\\.out$")
```

This combines the chromosomes and prints the median of every gene p-value column. About 0.5 is expected. A clearly different median means the gene p-values are inflated or deflated.

## 4. Gene–gene correlations

Nearby genes share SNPs in LD, so their association statistics are correlated. CATFISH reads these correlations from MAGMA's `.genes.raw` files and uses them to build its null distribution.

```r
raw <- list.files("results/magma", "^trait_chr.*\\.genes\\.raw$", full.names = TRUE)
magma_genesraw_to_cor_pairs_banded(raw, "results/magma/trait_gene_cor_pairs.txt",
                                   gene_regex = "^SORBI")   # pattern of your gene IDs
```

MAGMA computes correlations only within a chromosome, so pass the files of all chromosomes. They are written to one file with three columns, `gene1`, `gene2` and `r`. Without correlations every gene is treated as independent, and CATFISH warns, because the null is then no longer LD-aware.

## 5. Pathways

### 5.1 Built-in pathways

```r
pw <- catfish_load_pathways(species = "sorghum")
```

| `species` | Organism | Source |
|---|---|---|
| `"human_reactome"` | Human | Reactome |
| `"human"` | Human | HumanCyc |
| `"fly"` | Fruit fly | FlyCyc |
| `"maize"` | Maize | CornCyc |
| `"sorghum"` | Sorghum | SorghumBicolorCyc |
| `"sorghum_reactome"` | Sorghum | Plant Reactome |
| `"arabidopsis"` | Arabidopsis | AraCyc |
| `"plant"` | Plants in general | PlantCyc |

### 5.2 Your own pathways

Any organism works, as long as its pathway file uses the same gene IDs as the gene results.

```r
pw <- catfish_load_pathways(file = "my_species_pathways.tsv")   # Plant Metabolic Network format
pw <- catfish_load_gmt("my_sets.gmt")                            # GMT, as from MSigDB
pw <- catfish_load_biocyc("biocyc_export.csv", gene_col = "NCBI Gene ID")
```

You can also pass a data frame with the columns `pathway_id` and `gene_id` (and optionally `pathway_name`), or a named list of gene vectors.

```r
pw <- list(
  my_pathway_1 = c("GENE1", "GENE2", "GENE3"),
  my_pathway_2 = c("GENE4", "GENE5", "GENE6")
)
```

Gene IDs are matched without regard to case. `catfish_write_set_annot()` writes a pathway set as a MAGMA `--set-annot` file if you also want to run MAGMA's own gene-set analysis.

## 6. The five tests one at a time

Each function takes the gene results and the pathways and returns one row per pathway. These p-values are analytic and assume independent genes, so with correlated genes they are too small. Use them to see which kind of signal drives a pathway, and use the Westfall–Young test in section 7 for inference.

| Test | Function | Sensitive to |
|---|---|---|
| ACAT | `catfish_acat_pathways()` | a few very strong genes |
| Fisher | `catfish_fisher_pathways()` | many moderate genes |
| Soft TFisher | `catfish_soft_tfisher_adaptive_pathways()` | strong genes plus moderate support |
| minP | `catfish_minp_pathways()` | one dominant gene |
| Stouffer | `catfish_stoufferZ_pathways()` | a weak shift across the whole pathway |

```r
acat  <- catfish_acat_pathways(genes, pathways = pw, gene_col = "GENE", p_col = "P")
fish  <- catfish_fisher_pathways(genes, pathways = pw, p_col = "P")
tfish <- catfish_soft_tfisher_adaptive_pathways(genes, pathways = pw, p_col = "P",
                                                tau_grid = c(0.01, 0.05, 0.5))
minp  <- catfish_minp_pathways(genes, pathways = pw, p_col = "P")
stou  <- catfish_stoufferZ_pathways(genes, pathways = pw, z_col = "ZSTAT")
```

`catfish_omni2_pathways()` returns all five, their analytic omnibus and multiple-testing adjustments in one table. With `perm_mode = "wy"` it also adds the Westfall–Young calibration of section 7.

## 7. Combining them with Westfall–Young

This is the main test. It combines the five tests into one omnibus for each pathway and calibrates it against simulated null data that keep the correlation between genes. Every pathway is scored on the same simulated draws, so the overlap between pathways is built into the null as well. Each pathway gets a calibrated p-value and a family-wise p-value that is corrected for testing all pathways at once.

```r
res <- catfish_wy_pathways(
  gene_results = genes,
  pathways     = pw,
  gene_col     = "GENE", p_col = "P", chr_col = "CHR",
  cor_file     = "results/magma/trait_gene_cor_pairs.txt",
  B            = 10000,                # null draws
  min_genes    = 5, max_genes = 200,
  seed         = 20260706
)
```

| Parameter | Meaning | Typical value |
|---|---|---|
| `B` | Number of null draws | 10,000 |
| `cor_file` or `cor_pairs` | Gene–gene correlations from section 4 | |
| `tau_grid` | Soft TFisher thresholds, fixed in advance | `c(0.01, 0.05, 0.5)` |
| `min_genes`, `max_genes` | Pathway size limits | 5 to 10, and 200 |
| `gc` | Gene-level genomic control | `TRUE` |
| `competitive` | Also run the competitive test | `FALSE` |

**Self-contained and competitive.** By default CATFISH asks whether a pathway's genes are associated with the trait at all (self-contained). With `competitive = TRUE` it also asks whether they are more associated than other genes in the same GWAS, by shifting gene scores along the genome so that neighbouring genes stay together. In large, highly polygenic GWAS almost every pathway passes the self-contained test, and the competitive test separates them.

**Genomic control.** By default the gene z-scores are centred at their median before testing. This removes a genome-wide shift that some GWAS carry, which a self-contained test would otherwise read as signal everywhere. Pass the whole genome's gene results, because the median is taken over the genes supplied. Use `gc = FALSE` for the strict self-contained test.

**Output.** One row per pathway, strongest first.

| Column | Meaning |
|---|---|
| `pathway_id`, `pathway_name` | The pathway |
| `n_genes` | Genes of the pathway present in the gene results |
| `z_std` | Omnibus statistic standardised against the pathway's own null (more negative is stronger) |
| `p_calibrated` | Per-pathway p-value from the null draws |
| `p_fwer_std` | Family-wise p-value, the main result |
| `p_omnibus` | Analytic omnibus p-value, assuming independent genes |
| `p_bonferroni` | Bonferroni on the analytic omnibus, for comparison |
| `gc_shift` | Median gene z-score removed by genomic control |

## 8. Candidate genes

`gene_prioritize()` ranks every gene by three layers of evidence. These are its strongest SNP in the GWAS, its MAGMA gene p-value, and the strongest tested pathway that contains it.

```r
cand <- gene_prioritize(
  magma           = genes, magma_p_col = "P",
  pathway_results = res,
  pathways        = pw,
  gwas            = "my_gwas.assoc.txt",          # optional SNP layer
  gwas_snp_col    = "rs", gwas_p_col = "p_wald",
  gene_annot      = ann$gene_annot,               # SNP-to-gene map from section 3.2
  targets         = c("GENE_A", "GENE_B")         # optional known genes to track
)
attr(cand, "targets")     # where the known genes rank
```

Each layer is turned into a rank score, minus log10 of the gene's rank divided by the number of genes, and the three scores are added with equal weight.

```
score = S_gwas + S_magma + S_pathway
```

The score needs no training data, so it works the same way in any species. Each gene's rank on every layer is reported too, so you can see where its support comes from. If your GWAS p-values are floored (for example at 1e-300), give them as minus log10 p with `gwas_neglog10p_col`, because a floor ties the strongest genes.

## 9. Optional packages

CATFISH runs without these, but some functions use them when they are installed.

| Package | Source | Used for |
|---|---|---|
| metap | CRAN | minP in `catfish_minp_pathways()` |
| evir | CRAN | tail extrapolation in `catfish_omni2_pathways()` |
| qvalue, IHW | Bioconductor | q-values and IHW in `catfish_omni2_pathways()` |
| rtracklayer, GenomicRanges, S4Vectors | Bioconductor | GFF3 import in `get_gene_lengths()` |

```r
install.packages(c("metap", "evir", "BiocManager"))
BiocManager::install(c("qvalue", "IHW", "rtracklayer", "GenomicRanges", "S4Vectors"))
```

## 10. Practical notes

- Pathway, gene and correlation files must use the same gene IDs. The built-in sorghum pathways use `SORBI_` IDs, the same as the built-in sorghum gene locations.
- Gene p-values far below 1e-300 keep their order, because CATFISH works on the log scale throughout.
- Gene-length adjustment (`catfish_adjust_gene_p()`) is not needed for MAGMA gene p-values, because MAGMA already accounts for gene size and SNP density.
- Before relying on family-wise p-values in a new, small or structured panel, permuting the phenotype a few dozen times through the whole pipeline is a direct check of calibration.

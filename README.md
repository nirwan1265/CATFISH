# CATFISH

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Language: R](https://img.shields.io/badge/language-R-276DC3.svg)

**CATFISH** (Combining **C**auchy combination test (ACAT), **A**daptive **T**Fisher, **F**isher's method, m**I**n-P and **S**touffer's method for **H**olistic pathway analysis) is an R package for pathway analysis of genome-wide association studies (GWAS). It finds the biological pathways behind a trait and ranks the genes most likely to drive the association.

Genes rarely act alone, so the signal of a complex trait is often spread across many genes of the same pathway. CATFISH tests every pathway with five complementary statistics, so it picks up both a few strong genes and many weak ones. A simulation-based correction accounts for the correlation between nearby genes and the overlap between pathways, so false positives stay under control across thousands of pathways.

**Highlights**

- In cholesterol GWAS from five human ancestry groups, CATFISH ranked lipoprotein metabolism as the top pathway in every analysis.
- Across nine human diseases and traits, its gene ranking recovered more known disease genes than an established machine-learning method, with no training.
- In sorghum, it pointed to two enzyme genes at a new locus that controls stem sugar and fibre.
- In simulations, it kept false positives at the expected rate when genes were strongly correlated, and found sparse signals that standard tools missed.

**Works for any organism.** CATFISH needs only gene-level association results and a file that says which genes belong to which pathway. Pathways for human, fruit fly, maize, sorghum, Arabidopsis and other plants are built in. CATFISH also includes an R wrapper for [MAGMA](https://ctg.cncr.nl/software/magma), so the whole workflow, from GWAS summary statistics to pathways and candidate genes, runs from R.

## Installation

```r
install.packages("remotes")
remotes::install_github("nirwan1265/CATFISH")
```

The required packages (data.table, TFisher, and ACAT from GitHub) install automatically. They are listed in the [`DESCRIPTION`](DESCRIPTION) file, R's version of a `requirements.txt`.

To keep CATFISH in its own conda environment instead:

```bash
conda create -n catfish -c conda-forge r-base r-remotes r-data.table
conda activate catfish
Rscript -e 'remotes::install_github("nirwan1265/CATFISH")'
```

[MAGMA](https://ctg.cncr.nl/software/magma) is only needed when you start from SNP-level GWAS results. Download it and tell CATFISH where it is:

```r
options(magma.path = "/path/to/magma")
```

## Quick start

This example runs in a few seconds and needs no MAGMA. It simulates 300 correlated genes and hides six associated genes in one of 20 pathways.

```r
library(CATFISH)
set.seed(1)
genes <- data.frame(GENE = paste0("g", 1:300), CHR = rep(1:3, each = 100))
R <- diag(100)
R[cbind(1:99, 2:100)] <- R[cbind(2:100, 1:99)] <- 0.3
z <- as.vector(replicate(3, t(chol(R)) %*% rnorm(100)))
z[1:6] <- z[1:6] + 4
genes$ZSTAT <- z
genes$P     <- pnorm(z, lower.tail = FALSE)
cor_pairs <- do.call(rbind, lapply(split(genes$GENE, genes$CHR), function(g)
  data.frame(gene1 = head(g, -1), gene2 = tail(g, -1), r = 0.3)))
pathways <- c(list(PWY_signal = paste0("g", 1:15)),
              setNames(lapply(1:19, function(i) sample(genes$GENE[-(1:15)], 15)),
                       paste0("PWY_", 1:19)))

res  <- catfish_wy_pathways(genes, pathways = pathways, cor_pairs = cor_pairs,
                            B = 1000, min_genes = 10, seed = 1)
cand <- gene_prioritize(magma = genes, pathway_results = res, pathways = pathways)
```

CATFISH finds the pathway with the signal, and ranks its six associated genes first:

```
 pathway_id n_genes   z_std p_calibrated p_fwer_std
 PWY_signal      15 -25.333     0.000999   0.000999
      PWY_4      15  -0.616     0.208791   0.958042
      PWY_7      15  -0.478     0.228771   0.979021

 rank gene score magma_rank pathway_rank best_pathway
    1   g4  3.85          1            8   PWY_signal
    2   g5  3.55          2            8   PWY_signal
    3   g2  3.37          3            8   PWY_signal
```

`p_fwer_std` is the family-wise p-value, corrected for testing all pathways at once. `score` combines the gene's GWAS, MAGMA and pathway evidence.

### On your own GWAS

One function goes from GWAS summary statistics to pathways and candidate genes:

```r
res <- catfish_run(
  gwas_file      = "my_gwas.assoc.txt",
  rename_columns = c(CHR = "chr", SNP = "rs", POS = "ps", PVALUE = "p_wald"),
  n_total        = 500,                 # sample size of the GWAS
  bfile          = "my_genotypes",      # PLINK files used as the LD reference
  species        = "sorghum",           # or your own pathway and gene-location files
  out_dir        = "results"
)

head(res$pathways)     # one row per pathway, with family-wise p-values
head(res$candidates)   # genes ranked by GWAS, MAGMA and pathway evidence
```

If you have already run MAGMA, give its output folder instead with `magma_dir = "magma_output"`.

**More detail.** The [user guide](docs/GUIDE.md) shows each step on its own. It covers running MAGMA from R, building the gene correlations, using the built-in organisms or your own pathway files, running the five tests one by one, and ranking candidate genes. Every function and parameter is documented in the [tutorial](tutorial/CATFISH_tutorial.md).

## How gene prioritization works

A GWAS points to regions of the genome, but a region often holds several genes that share the same signal, so the strongest SNP alone cannot say which gene matters. CATFISH ranks every gene by three kinds of evidence and adds them with equal weight.

| Evidence | Question it answers |
|---|---|
| GWAS | Does the gene carry a strongly associated SNP? |
| MAGMA | Is the gene as a whole associated with the trait? |
| Pathway | Is the gene in a pathway whose other genes are also associated? |

The pathway layer is what separates genes within the same region. Two neighbouring genes can have the same GWAS and MAGMA evidence, but only one of them may belong to a pathway that is associated with the trait. The score needs no training data, so it works the same way in any species.

```r
cand <- gene_prioritize(magma = genes, pathway_results = res, pathways = pw)
```

Each gene gets an overall rank and its rank on every layer, so you can see where its support comes from.

## Results

### Human cholesterol and disease traits

We applied CATFISH to LDL and HDL cholesterol GWAS of up to 1.3 million people from five ancestry groups. In the largest studies almost every pathway looks associated, yet CATFISH ranked lipoprotein assembly, remodeling and clearance first for both traits in all five groups. Across nine human diseases and traits, adding pathway evidence to the gene ranking placed more known disease genes near the top of the list than GWAS or gene-level tests alone, and more than PoPS, a widely used machine-learning method, without any training data.

![Lipid pathways in five ancestry groups](man/figures/readme_lipids.png)

**Figure 1. Lipid pathways.** (a, b) Gene-level association across the genome for LDL and HDL cholesterol. (c, d) Rank of the leading pathways in each ancestry group, with lipoprotein metabolism first in all of them. (e, f) Pathway strength against pathway size. The lipoprotein pathway (circled) stands out from pathways of every size. (g) Pathway ranks agree between the two traits.

### Sorghum

We also ran CATFISH on the sorghum Bioenergy Association Panel, a small and genetically structured crop panel of 327 lines, and checked its calibration on the real genotypes with phenotype permutations. A new locus on chromosome 4 raises stem sugar and lowers fibre, and its GWAS signal spans about 20 genes that the association alone cannot tell apart. Gene prioritization used the pathway information to single out two enzyme genes, an aldehyde dehydrogenase (*SbALDH3E1*) and a thioredoxin reductase, as the best candidates in the region, while the other genes, several of them with no known function, ranked much lower. These two genes are now candidates for follow-up experiments.

![A sorghum locus shared by stem sugar and fibre](man/figures/readme_sorghum.png)

**Figure 2. A sorghum locus shared by stem sugar and fibre.** (a, b) Lines carrying the sugar-raising allele have more sugar and less fibre. (c) The same variants affect both traits. (d) Gene ranks across the locus, where the two enzymes rank highest. (e) Gene ranks without pathway evidence, with it, and with each gene left out of its own pathways. *SbALDH3E1* keeps its high rank for sugar and the thioredoxin reductase for fibre, so that support comes from other genes in their pathways.

A manuscript describing CATFISH is in preparation for submission.

## License

MIT. See [LICENSE](LICENSE).

# Purpose

To efficiently execute [Coloc](https://github.com/chr1swallace/coloc) on a GWAS and (GTEX-like) eQTL.

# Prerequisites

We assume the code in this repository to be downloaded somewhere, and a working python 3.5 installation with many dependencies (numpy, pandas, pyarrow, rpy2 etc - see specific WIKI entry), and R 3.4.1 installation with coloc library. We assume a UNIX+Bash environment with the following environment variables:

```
REPO=/path/to/your/repo
DATA=/path/to/your/data
```

In the following, feel free to replace `$REPO` and `$DATA` with the actual paths in your system.
The application behind the following uses GTEx data as genotype reference panel.

The script assumes a GWAS summary statistics results file in the format of the [Harmonization tools](https://github.com/hakyimlab/summary-gwas-imputation/wiki/GWAS-Harmonization-And-Imputation). This can either be a plainly formatted GWAS, or an imputed GWAS file.

If you want to avoid the hassle of going through the harmonization step, you can build your own GWAS summary stats info. It must be a tab-separated text file with at least 4 columns:

- `panel_variant_id` matching entries' variant ids from the eQTL. 
- `effect_size`: gwas effect size
- `standard_error`: standard error of the effect size
- `frequency`: frequency of each variant.

Optionally, a data set can contain a column `sample_size` (number of individuals in the GWAS) per variant, in case a meta-analysis with different variant availability was used. Here follows an example:

```
#sample GWAS file

panel_variant_id	effect_size	standard_error	frequency	sample_size
chr1_731718_T_C_b38	0.039186	0.033355	0.1336	42921
chr1_734349_T_C_b38	0.041351	0.034082	0.128868	42921
chr1_752566_G_A_b38	-0.018285	0.021551	0.845492	149758
...
```

The supported eQTL file format is the one from the "allpairs" GTEX eQTL summary stats, that look like this:

```
#sample eQTL file

gene_id    variant_id    tss_distance    ma_samples    ma_count    maf    pval_nominal    slope    slope_se
ENSG00000227232.5    chr1_13550_G_A_b38    -16003    19    19    0.0141791    0.84    0.15    0.07
ENSG00000227232.5    chr1_14671_G_C_b38    -14882    17    17    0.0126866    0.17    -0.028   0.58
ENSG00000227232.5    chr1_14677_G_A_b38    -14876    69    69    0.0514925    0.99    -0.99    0.0.99
. . .
```
These eQTL file contain, for every gene of interest, all variants tested for association with its expression values. Only `gene_id`, `maf`, `slope` and `slope_se` are necessary. All entries for a given gene must be contiguous.


# Running coloc

Coloc supports multiple argument combinations and our scripts allows for some of them.
Each of the GWAS or eQTL data sets can be ingested in two ways: using `pvalue, frequency, sample size` from the study, or `effect size, standard error, frequency, sample size`. You can also specify prior probabilities for a variant being significant in th GWAS, the eQTL, or both (`p1`, `p2`, `p12`)

```bash
python3 $REPO/run_coloc.py \
-gwas_mode pvalue \
-gwas $DATA/imputed_gwas/imputed_GLGC_Mc_LDL.txt.gz \
-eqtl_mode bse \
-eqtl $DATA/GTEx/V8/GTEx_Analysis_v8_eQTL_all_associations/Whole_Blood.allpairs.txt.gz \
-gwas_sample_size 188578 \
-eqtl_sample_size 670 \
-p1 2.4769e-05 \
-p2 0.00288782 \
-p12 1.264e-06 \
-parsimony 8 \
-output results/GLGC_Mc_LDL__PM__Whole_Blood.txt.gz  > /dev/null
```

Please bear in mind that coloc is very sensitive to the choice of priors. The example priors were obtained from an enrichment analysis for that particular tissue-trait combination using ENLOC.

The `gwas_mode` and `eqtl_mode` specify wich fields to use from the gwas. You can specify `pvalue` for the combination `pvalue, frequency, standard error` or `bse``for the `effect size, standard error, frequency, sample size`.

The GWAS sample size can be input as a command line parameter, in which case it will be a same number from all variants. Alternative, if you have a sample size per variant (as is typical in metaa-analysis) you can speicfy `FROM_GWAS` to use it.

The example redirects standard output to the void ` > /dev/null ` because coloc is very verborragic.

That is, you can run like in the following example (usage of `bse`):
```bash
python3 /gpfs/data/im-lab/nas40t2/abarbeira/software/genomic_tools/src/genomic_tools/run_coloc.py \
-gwas_mode bse \
-gwas /gpfs/data/im-lab/nas40t2/Data/SummaryResults/formatted_gwas_hg38_1.2/GLGC_Mc_LDL.txt.gz \
-eqtl_mode bse \
-eqtl /gpfs/data/im-lab/nas40t2/Data/GTEx/V8/GTEx_Analysis_v8_eQTL_all_associations/Whole_Blood.allpairs.txt.gz \
-gwas_sample_size FROM_GWAS \
-eqtl_sample_size 670 \
-p1 2.4769e-05 \
-p2 0.00288782 \
-p12 1.264e-06 \
-parsimony 8 \
-output results_enloc_priors_bse/GLGC_Mc_LDL__PM__Whole_Blood.txt.gz  > /dev/null
```
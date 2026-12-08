[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21983535.svg)](https://doi.org/10.5281/zenodo.21983535)

# EAGLES
Evaluating Aggregated Gene Level eQTL Scores

EAGLES provides pipelines to facilitate eQTL-based model training as well as scoring from pre-trained models. More detailed documentation may be found <here>. Pre-trained models are available through [zenodo](https://doi.org/10.5281/zenodo.21477399).

## Installation
```bash
git clone https://github.com/cartercompbio/EAGLES.git
```

## Set up conda environment
Install from repository yml file (replace "eagles" with desired name)
```bash
conda env create -f EAGLES/EAGLES.yml -n eagles
```

## Add EAGLES process labels to nextflow config file
see https://docs.seqera.io/nextflow/config and https://nf-co.re/docs/running/configuration/configuration-options for more details.

A. include the following in your .nextflow/config file:
```bash
includeConfig 'EAGLES/conf/EAGLES.config'
```
B. include for EAGLES-specific pipeline runs (note EAGLES will not work without process labels)
```bash
nextflow ... -c EAGLES/conf/EAGLES.config
```

## Use EAGLES to train models
```bash
conda run -n eagles nextflow EAGLES/workflows/single_gene_scores[_train_only].nf \
    --geneInfo "$geneInfo" \
    --qtltable "$qtltable" \
    --pfile "$pfile" \
    --expr "$expr" \
    --train "$train" \
    --mode "$mode" \
    --outdir "$outdir"
```
+ geneInfo: gene information file (see EAGLES/data/gtex_egene_gene_info.tsv for formatting)
+ qtltable: eQTL summary statistics table (see EAGLES/data/test/gtexQTLfolder for formatting)
+ pfile: plink2 prefix, will be used for model training
+ expr: gene expression table
    + note: gene identifiers must match those used in input qtltable
+ train: txt file, defines the subset of samples in pfile to be used for training
+ mode: which EAGLES mode (model type and LD strictness to apply); currently supports:
    + elasticnet
    + elasticnetLDLax
    + elasticnetLDMed
    + elasticnetLDStrict
    + flipAllele
    + flipAlleleLDLax
    + flipAlleleLDMed
    + flipAlleleLDStrict
    + pcregression
    + pcregressionLDLax
    + pcregressionLDMed
    + pcregressionLDStrict
    + xgb
    + xgbLDLax
    + xgbLDMed
    + xgbLDStrict
+ outdir: directory for pipeline outputs
    1. parameters.json: records parameters for this pipeline run
    2. vars: plink2 files sliced from input pfile used as inputs to train a model
    3. models: pkl files containing trained models
    4. covtable: files from regressing out covariates including coefficients for each covariate and computed genomic/transcriptomic PC values
        + regress_out_covariates.pkl should be loaded with joblib, not pickle library  

## Use EAGLES to score a new cohort with previously trained models
```bash
conda run -n eagles nextflow EAGLES/workflows/score_new_cohort.nf \
    --pfile $pfile \
    --modelfolder $model_folder \
    --outdir $score_outdir \
    [ --expr $expr_table ]

```
Required
+ pfile: plink2 prefix for genotypes to be scored
    + for best results, this should contain individuals from a single local ancestry label (e.g. [GRAFpop](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/GrafPop_README.html) )
+ model_folder: path to directory with trained EAGLES models
    + [28 sets of pre-trained models](https://doi.org/10.5281/zenodo.21477398)
+ score_outdir: directory where outputs will be written
    1. feature_summary.tsv: shap values representing feature importances in the scored models
    2. missing_counts.tsv: summary of model feature snps missing from input pfile
    3. model_performance.tsv: summary of model performance in input cohort
    4. scores.tsv: prediction values from each model for each sample in cohort
Optional

+ expr_table: tables with expression data used to evaluate model prediction accuracy
    + if not provided, model_performance.tsv will not be generated 

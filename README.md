# Manuscript Title: [A Cross-Cohort Transcriptomic Framework for Robust Subtype Classification and Survival Stratification in Glioblastoma](TBD)
## Abstract
Glioblastoma (GBM) exhibits extensive inter- and intra-tumoral heterogeneity, complicating consistent molecular classification across cohorts. Current subtype systems are often incomplete or discordant, limiting reproducibility and prognostic utility. We integrated bulk RNA-seq data from TCGA, CGGA, and GLASS datasets to derive unified GBM subtype annotations using GSVA-based enrichment. Cross-cohort differential expression, pathway analysis, and cell-state programs demonstrated strong biological consistency. Linear machine learning models achieved high accuracy in predicting classical, mesenchymal, and proneural subtypes. A four-gene survival signature stratified patients into high- and low-risk groups, with high-risk tumors associated with mesenchymal-like transcriptional features, linking subtype biology to poor outcomes. This harmonized transcriptomic framework resolves GBM subtype inconsistencies across major datasets and provides interpretable, cross-cohort validated tools for both subtype classification and survival risk prediction, supporting potential translational applications in precision oncology. 
## Contents
### Code for generating data & associated figures (GBM_CMP_Classify_code.R; R script)
- Loading libraries
- Preparing covariate data
- Preparing gene counts
- Machine learning classifier training and validation for GBM subtype prediction
- Survival prediction meta-analysis
- Generating UMAPs
- Differential expression of genes (DEG) analysis
- Pathway enrichment analysis
- Figure generation
### Trained models for GBM subtype prediction (RDS file format)
- Elastic net penalty GLM (GBM_GLM_ElasticNet_Classifier.rds)
- Ridge penalty GLM (GBM_GLM_Ridge_Classifier.rds)
- Lasso penalty GLM (GBM_GLM_Lasso_Classifier.rds)
- Random forest (GBM_RandomForest_Classifier.rds)
- XGBoost (GBM_XGBoost_Classifier.rds)

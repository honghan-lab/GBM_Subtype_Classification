# Manuscript Title: [An Interpretable Transcriptomic Framework for Cross-Cohort Glioblastoma Subtyping and Multiscale Prognostic Stratification](TBD)
## Abstract
Glioblastoma (GBM) exhibits profound inter- and intra-tumoral heterogeneity, complicating consistent molecular classification across cohorts. Current subtype systems are often incomplete or discordant, limiting reproducibility, biological interpretation, and prognostic utility. By integrating transcriptomic and clinical data across TCGA, CGGA, and GLASS, we generated harmonized consensus annotations of GBM molecular subtypes, providing a unified framework and resource for systematic biological discovery and translational investigation. Cross-cohort characterization, including differential expression, pathway enrichment, cell-state and microenvironmental program, and transcriptomic entropy analyses, demonstrated that our annotation labels captured conserved, biologically interpretable GBM subtypes. Benchmarking analyses identified linear machine learning models that accurately classified classical, mesenchymal, and proneural subtypes, and exhibited strong reproducibility and transferability across independent IDH-wildtype adult GBM cohorts. Notably, we derived both pan-GBM and subtype-specific five-gene survival signatures that robustly stratified patients into high- and low-risk groups, advancing multiscale prognostic prediction across heterogeneous GBM. Integrating harmonized cross-cohort subtype annotations with survival modeling further uncovered subtype-specific prognostic programs, which were masked by pan-GBM analyses alone. Collectively, our harmonized transcriptomic framework resolves GBM subtype discrepancies across major datasets and delivers interpretable, cross-cohort validated tools for subtype classification and survival risk prediction, supporting future biomarker development and precision oncology applications.  
## Contents
### Code for generating data & associated figures (GBM_CMP_Classify_code.R; R script)
- Loading libraries
- Preparing covariate data
- Preparing gene counts
- Machine learning classifier training and validation for GBM subtype prediction
- Machine learning classifier training and validation for GBM survival prediction
- Differential expression of genes (DEG) analysis
- Pathway enrichment and network analysis
- Deconvolution and entropy analysis
- Figure generation
### Trained models for GBM subtype prediction (RDS file format)
- Elastic net penalty GLM (GBM_Subtype_GLM_ElasticNet_Classifier.rds)
- Ridge penalty GLM (GBM_Subtype_GLM_Ridge_Classifier.rds)
- Lasso penalty GLM (GBM_Subtype_GLM_Lasso_Classifier.rds)
- Random forest (GBM_Subtype_RandomForest_Classifier.rds)
- XGBoost (GBM_Subtype_XGBoost_Classifier.rds)
### Trained models for GBM survival prediction (RDS file format)
- Lasso Cox GLM models for pan-GBM, CLS, MES, and PN survival (GBM_Subtype_Survival_Models.rds)

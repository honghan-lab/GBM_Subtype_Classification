#####Load libraries#####
options(future.globals.maxSize=6000*1024^2)
library(BiocParallel)
library(caret)
library(car)
library(clusterProfiler)
library(ComplexHeatmap)
library(cowplot)
library(dplyr)
library(edgeR)
library(enrichR)
library(fastDummies)
library(forcats)
library(ggforce)
library(ggplot2)
library(ggraph)
library(ggrepel)
library(ggsankey)
library(ggmosaic)
library(ggnewscale)
library(ggupset)
library(gplots)
library(GSVA)
library(igraph)
library(immunedeconv)
library(irr)
library(limma)
library(magick)
library(matrixStats)
library(metafor)
library(nestedcv)
library(openxlsx)
library(org.Hs.eg.db)
library(parallel)
library(pROC)
library(PRROC)
library(pheatmap)
library(reshape2)
library(scales)
library(stringr)
library(STRINGdb)
library(survival)
library(survminer)
library(tidyr)
library(tidygraph)
library(timeROC)
library(tximport)
library(umap)
library(variancePartition)
setwd("C:/Users/HanLab_1/Documents/Mike_Work/GBM_projects/")

############################################################
#####Prepare covariate data (Bulk GBM)#####
############################################################
pred_gbmlgg=read.csv("Pub_Classify (Publication)/Predicted_Glioma_Types.csv")

labels_gbmlgg_zakharova=read.csv("GBMLGG-Subtype-Zakharova_IJMS_2022.csv")
labels_gbmlgg_song=read.csv("GBMLGG-Subtype-Song_JCI_2024.csv")
labels_gbmlgg_Wang=read.csv("GBMLGG-Subtype-Wang_CC_2017.csv")

factors_gbmlgg_tcga=read.csv("TCGA_GBMLGG-Clinical-Zakharova_IJMS_2022.csv")
factors_gbmlgg_tcga=merge(x=factors_gbmlgg_tcga, y=pred_gbmlgg, by.x="TCGA_ID", by.y="Sample_ID",all.x=T)
factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$TCGA_Diagnosis!="Normal"&factors_gbmlgg_tcga$Predicted_GLM_ElasticNet_WHO_CNS5_2021_Diagnosis=="Glioblastoma_G4"&factors_gbmlgg_tcga$Dropped_Sample==FALSE,]
rownames(factors_gbmlgg_tcga)=factors_gbmlgg_tcga[,1]
factors_gbmlgg_tcga=merge(factors_gbmlgg_tcga,labels_gbmlgg_zakharova,all.x=T,by="Case_ID")
factors_gbmlgg_tcga=merge(factors_gbmlgg_tcga,labels_gbmlgg_song,all.x=T,by.x="TCGA_ID",by.y="Sample_ID")
factors_gbmlgg_tcga=merge(factors_gbmlgg_tcga,labels_gbmlgg_Wang,all.x=T,by.x="TCGA_ID",by.y="Sample_ID")
factors_gbmlgg_tcga=factors_gbmlgg_tcga[!duplicated(factors_gbmlgg_tcga$TCGA_ID),]
rownames(factors_gbmlgg_tcga)=factors_gbmlgg_tcga$TCGA_ID
factors_gbmlgg_tcga[is.na(factors_gbmlgg_tcga)]="N/A"
write.csv(factors_gbmlgg_tcga[c(1,3:4,33,11:12,23:24,15:16,34:37)],"Pub_CMP/TCGA_Glioblastoma_Clinical_Info.csv",row.names = F)
factors_gbmlgg_tcga[,c(11,15:22)]=sapply(factors_gbmlgg_tcga[,c(11,15:22)],as.numeric)

factors_gbmlgg_cgga=read.csv("CGGA_GBMLGG-Clinical.csv")
factors_gbmlgg_cgga=merge(x=factors_gbmlgg_cgga, y=pred_gbmlgg, by.x="CGGA_ID", by.y="Sample_ID",all.x=T)
factors_gbmlgg_cgga=factors_gbmlgg_cgga[factors_gbmlgg_cgga$Predicted_GLM_ElasticNet_WHO_CNS5_2021_Diagnosis=="Glioblastoma_G4"&factors_gbmlgg_cgga$Dropped_Sample==FALSE,]
rownames(factors_gbmlgg_cgga)=factors_gbmlgg_cgga[,1]
write.csv(factors_gbmlgg_cgga[c(1:2,4,21,8:9,12:13,10:11)],"Pub_CMP/CGGA_Glioblastoma_Clinical_Info.csv",row.names = F)
factors_gbmlgg_cgga[,c(8,10:11)]=sapply(factors_gbmlgg_cgga[,c(8,10:11)],as.numeric)

factors_gbmlgg_glass=read.csv("GLASS_GBMLGG-Clinical-cBioPortal.csv")
factors_gbmlgg_glass=merge(x=factors_gbmlgg_glass, y=pred_gbmlgg, by.x="GLASS_ID", by.y="Sample_ID",all.x=T)
factors_gbmlgg_glass=factors_gbmlgg_glass[factors_gbmlgg_glass$Predicted_GLM_ElasticNet_WHO_CNS5_2021_Diagnosis=="Glioblastoma_G4"&factors_gbmlgg_glass$Dropped_Sample==FALSE,]
rownames(factors_gbmlgg_glass)=factors_gbmlgg_glass[,1]
write.csv(factors_gbmlgg_glass[c(1,3,5,22,9:10,13:14,11:12)],"Pub_CMP/GLASS_Glioblastoma_Clinical_Info.csv",row.names = F)
factors_gbmlgg_glass[,c(9,11:12)]=sapply(factors_gbmlgg_glass[,c(9,11:12)],as.numeric)

gene_labels=read.csv("GENCODEv47_Ensemblv113-Gene_Annotations.csv")
tx2gene=readRDS("tx2gene.rds")
tx2gene$GENEID=gsub("\\..*","",tx2gene$GENEID)
tx2gene$TXNAME=gsub("\\..*","",tx2gene$TXNAME)

estimate_deconv=read.csv("Pub_Classify (Publication)/TCGA_Glioma_ESTIMATE_Deconvolution.csv")
estimate_deconv[,c(2:4)]=sapply(estimate_deconv[,c(2:4)],as.numeric)

############################################################
#####Prepare gene count data (Bulk GBM)#####
############################################################
data_transcript_gbmlgg_tcga=readRDS("TCGA_GBMLGG-Transcript-Counts-Salmon-Gencode_GRCh38_v47.rds")
rownames(data_transcript_gbmlgg_tcga$abundance)=gsub("\\..*","",rownames(data_transcript_gbmlgg_tcga$abundance))
rownames(data_transcript_gbmlgg_tcga$counts)=gsub("\\..*","",rownames(data_transcript_gbmlgg_tcga$counts))
rownames(data_transcript_gbmlgg_tcga$length)=gsub("\\..*","",rownames(data_transcript_gbmlgg_tcga$length))
data_transcript_gbmlgg_tcga$abundance=data_transcript_gbmlgg_tcga$abundance[,colnames(data_transcript_gbmlgg_tcga$abundance)%in%rownames(factors_gbmlgg_tcga)]
data_transcript_gbmlgg_tcga$counts=data_transcript_gbmlgg_tcga$counts[,colnames(data_transcript_gbmlgg_tcga$counts)%in%rownames(factors_gbmlgg_tcga)]
data_transcript_gbmlgg_tcga$length=data_transcript_gbmlgg_tcga$length[,colnames(data_transcript_gbmlgg_tcga$length)%in%rownames(factors_gbmlgg_tcga)]

data_gene_gbmlgg_tcga=summarizeToGene(data_transcript_gbmlgg_tcga,tx2gene)
cts_gene_gbmlgg_tcga=makeCountsFromAbundance(data_gene_gbmlgg_tcga$counts,data_gene_gbmlgg_tcga$abundance,data_gene_gbmlgg_tcga$length,"scaledTPM")
cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[rownames(cts_gene_gbmlgg_tcga) %in% gene_labels[!grepl("^RPL|^RPS|^MRPL|^MRPS|N/A",gene_labels$HGNC_Symbol) & grepl("protein|^IG_",gene_labels$Gene_Biotype) & !grepl("pseudo|RNA|vault|artifact",gene_labels$Gene_Biotype) & !grepl("MT",gene_labels$Chromosome),]$Ensembl_Gene_ID,colnames(cts_gene_gbmlgg_tcga) %in% rownames(factors_gbmlgg_tcga)]
keep = filterByExpr(cts_gene_gbmlgg_tcga,min.prop=0.1,min.count=15)
cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[keep,]

cts_gene_gbmlgg_cgga=readRDS("CGGA-STAR-Counts-Gencode_GRCh38_v47.rds")
cts_gene_gbmlgg_cgga=cts_gene_gbmlgg_cgga[rownames(cts_gene_gbmlgg_cgga) %in% gene_labels[!grepl("^RPL|^RPS|^MRPL|^MRPS|N/A",gene_labels$HGNC_Symbol) & grepl("protein|^IG_",gene_labels$Gene_Biotype) & !grepl("pseudo|RNA|vault|artifact",gene_labels$Gene_Biotype) & !grepl("MT",gene_labels$Chromosome),]$Ensembl_Gene_ID,colnames(cts_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)]
keep = filterByExpr(cts_gene_gbmlgg_cgga,min.prop=0.1,min.count=15)
cts_gene_gbmlgg_cgga=cts_gene_gbmlgg_cgga[keep,]

data_transcript_gbmlgg_glass=readRDS("GLASS_GBMLGG-Transcript-Counts-Salmon.rds")
colnames(data_transcript_gbmlgg_glass$abundance)=gsub("\\.","-",colnames(data_transcript_gbmlgg_glass$abundance))
colnames(data_transcript_gbmlgg_glass$counts)=gsub("\\.","-",colnames(data_transcript_gbmlgg_glass$counts))
colnames(data_transcript_gbmlgg_glass$length)=gsub("\\.","-",colnames(data_transcript_gbmlgg_glass$length))
data_transcript_gbmlgg_glass$abundance=data_transcript_gbmlgg_glass$abundance[,colnames(data_transcript_gbmlgg_glass$abundance)%in%rownames(factors_gbmlgg_glass)]
data_transcript_gbmlgg_glass$counts=data_transcript_gbmlgg_glass$counts[,colnames(data_transcript_gbmlgg_glass$counts)%in%rownames(factors_gbmlgg_glass)]
data_transcript_gbmlgg_glass$length=data_transcript_gbmlgg_glass$length[,colnames(data_transcript_gbmlgg_glass$length)%in%rownames(factors_gbmlgg_glass)]

data_gene_gbmlgg_glass=summarizeToGene(data_transcript_gbmlgg_glass,tx2gene)
cts_gene_gbmlgg_glass=makeCountsFromAbundance(data_gene_gbmlgg_glass$counts,data_gene_gbmlgg_glass$abundance,data_gene_gbmlgg_glass$length,"scaledTPM")
cts_gene_gbmlgg_glass=cts_gene_gbmlgg_glass[,!duplicated(colnames(cts_gene_gbmlgg_glass))]
cts_gene_gbmlgg_glass=cts_gene_gbmlgg_glass[rownames(cts_gene_gbmlgg_glass) %in% gene_labels[!grepl("^RPL|^RPS|^MRPL|^MRPS|N/A",gene_labels$HGNC_Symbol) & grepl("protein|^IG_",gene_labels$Gene_Biotype) & !grepl("pseudo|RNA|vault|artifact",gene_labels$Gene_Biotype) & !grepl("MT",gene_labels$Chromosome),]$Ensembl_Gene_ID,colnames(cts_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)]
keep = filterByExpr(cts_gene_gbmlgg_glass,min.prop=0.1,min.count=15)
cts_gene_gbmlgg_glass=cts_gene_gbmlgg_glass[keep,]

intersecting_genes_gbmlgg=intersect(rownames(cts_gene_gbmlgg_tcga),intersect(rownames(cts_gene_gbmlgg_cgga),rownames(cts_gene_gbmlgg_glass)))

cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[rownames(cts_gene_gbmlgg_tcga) %in% intersecting_genes_gbmlgg,]
cts_gene_gbmlgg_cgga=cts_gene_gbmlgg_cgga[rownames(cts_gene_gbmlgg_cgga) %in% intersecting_genes_gbmlgg,]
cts_gene_gbmlgg_glass=cts_gene_gbmlgg_glass[rownames(cts_gene_gbmlgg_glass) %in% intersecting_genes_gbmlgg,]

dge_gene_gbmlgg_tcga = DGEList(cts_gene_gbmlgg_tcga)
dge_gene_gbmlgg_tcga = calcNormFactors(dge_gene_gbmlgg_tcga)
design = ~0+Read_Length
v_gene_gbmlgg_tcga = voomWithDreamWeights(dge_gene_gbmlgg_tcga, design, factors_gbmlgg_tcga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
cve_gene_gbmlgg_tcga = removeBatchEffect(v_gene_gbmlgg_tcga$E,batch=factors_gbmlgg_tcga$Read_Length)

dge_gene_gbmlgg_cgga = DGEList(cts_gene_gbmlgg_cgga)
dge_gene_gbmlgg_cgga = calcNormFactors(dge_gene_gbmlgg_cgga)
design = ~0+CGGA_Dataset_Detailed
v_gene_gbmlgg_cgga = voomWithDreamWeights(dge_gene_gbmlgg_cgga, design, factors_gbmlgg_cgga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
cve_gene_gbmlgg_cgga = removeBatchEffect(v_gene_gbmlgg_cgga$E,batch=factors_gbmlgg_cgga$CGGA_Dataset_Detailed)

dge_gene_gbmlgg_glass = DGEList(cts_gene_gbmlgg_glass)
dge_gene_gbmlgg_glass = calcNormFactors(dge_gene_gbmlgg_glass)
design = ~0+Tissue_Source_Site_Detailed
v_gene_gbmlgg_glass = voomWithDreamWeights(dge_gene_gbmlgg_glass, design, factors_gbmlgg_glass, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
cve_gene_gbmlgg_glass = removeBatchEffect(v_gene_gbmlgg_glass$E,batch=factors_gbmlgg_glass$Tissue_Source_Site_Detailed)

###############################################################################
##### Labelling Subtypes (Bulk GBM)#####
###############################################################################
molecular_signature=readRDS("Molecular_Signatures-Wang_CancerCell_2017.rds")

gbmPar_tcga = gsvaParam(cve_gene_gbmlgg_tcga, c(molecular_signature),maxDiff = T)
gbm_es_tcga = gsva(gbmPar_tcga)
gsva_scores_tcga=data.frame(t(gbm_es_tcga))

gbmPar_cgga = gsvaParam(cve_gene_gbmlgg_cgga, c(molecular_signature),maxDiff = T)
gbm_es_cgga = gsva(gbmPar_cgga)
gsva_scores_cgga=data.frame(t(gbm_es_cgga))

gbmPar_glass = gsvaParam(cve_gene_gbmlgg_glass, c(molecular_signature),maxDiff = T)
gbm_es_glass = gsva(gbmPar_glass)
gsva_scores_glass=data.frame(t(gbm_es_glass))

gbmPar_tcga = ssgseaParam(t(scale(t(cve_gene_gbmlgg_tcga))), c(molecular_signature))
gbm_es_tcga = gsva(gbmPar_tcga)
gsea_scores_tcga=data.frame(t(gbm_es_tcga))

gbmPar_cgga = ssgseaParam(t(scale(t(cve_gene_gbmlgg_cgga))), c(molecular_signature))
gbm_es_cgga = gsva(gbmPar_cgga)
gsea_scores_cgga=data.frame(t(gbm_es_cgga))

gbmPar_glass = ssgseaParam(t(scale(t(cve_gene_gbmlgg_glass))), c(molecular_signature))
gbm_es_glass = gsva(gbmPar_glass)
gsea_scores_glass=data.frame(t(gbm_es_glass))

get_pooled_quantile = function(data, probs = 0.10) {
  pairs = combn(ncol(data), 2)
  all_diffs = unlist(apply(pairs, 2, function(p) {
    abs(data[, p[1]] - data[, p[2]])
  }))
  quantile(all_diffs, probs = probs, na.rm = TRUE)
}

subtypes = c("CLS", "MES", "PN")
assign_multilabel = function(scores, cutoff_val) {
  max_score = max(scores, na.rm = TRUE)
  close_indices = which((max_score - scores) <= cutoff_val)
  paste(sort(subtypes[close_indices]), collapse = "/")
}

gsva_scores = rbind(gsva_scores_tcga, gsva_scores_cgga, gsva_scores_glass)
colnames(gsva_scores) = paste0("GSVA_", colnames(gsva_scores))
labels_gsva = c(apply(t(gsva_scores_tcga), MARGIN = 2, assign_multilabel, cutoff_val = get_pooled_quantile(gsva_scores_tcga, probs = 0.10)),apply(t(gsva_scores_cgga), MARGIN = 2, assign_multilabel, cutoff_val = get_pooled_quantile(gsva_scores_cgga, probs = 0.10)),apply(t(gsva_scores_glass), MARGIN = 2, assign_multilabel, cutoff_val = get_pooled_quantile(gsva_scores_glass, probs = 0.10)))

gsea_scores = rbind(gsea_scores_tcga, gsea_scores_cgga, gsea_scores_glass)
colnames(gsea_scores) = paste0("ssGSEA_", colnames(gsea_scores))
labels_gsea = c(apply(t(gsea_scores_tcga), MARGIN = 2, assign_multilabel, cutoff_val = get_pooled_quantile(gsea_scores_tcga, probs = 0.10)),apply(t(gsea_scores_cgga), MARGIN = 2, assign_multilabel, cutoff_val = get_pooled_quantile(gsea_scores_cgga, probs = 0.10)),apply(t(gsea_scores_glass), MARGIN = 2, assign_multilabel, cutoff_val = get_pooled_quantile(gsea_scores_glass, probs = 0.10)))

write.csv(data.frame(Sample_ID=rownames(gsva_scores),gsva_scores,gsea_scores,Consensus_GBM_Subtypee=labels_gsva,ssGSEA_GBM_Subtype=labels_gsea),"Pub_CMP/Glioblastoma_Subtype_Info.csv",row.names = F)

factors_gbmlgg_tcga=cbind(factors_gbmlgg_tcga,data.frame(gsva_scores,gsea_scores,Consensus_GBM_Subtypee=labels_gsva,ssGSEA_GBM_Subtype=labels_gsea)[rownames(gsva_scores) %in% rownames(factors_gbmlgg_tcga),])
factors_gbmlgg_cgga=cbind(factors_gbmlgg_cgga,data.frame(gsva_scores,gsea_scores,Consensus_GBM_Subtypee=labels_gsva,ssGSEA_GBM_Subtype=labels_gsea)[rownames(gsva_scores) %in% rownames(factors_gbmlgg_cgga),])
factors_gbmlgg_glass=cbind(factors_gbmlgg_glass,data.frame(gsva_scores,gsea_scores,Consensus_GBM_Subtypee=labels_gsva,ssGSEA_GBM_Subtype=labels_gsea)[rownames(gsva_scores) %in% rownames(factors_gbmlgg_glass),])
for (nm in c("factors_gbmlgg_tcga", "factors_gbmlgg_cgga", "factors_gbmlgg_glass")) { df = get(nm); g = as.character(df$Consensus_GBM_Subtypee); s = as.character(df$ssGSEA_GBM_Subtype); df$Consensus_GBM_Subtype = ifelse(g != s, "Discordant", ifelse(grepl("/", g, fixed = TRUE) | grepl("/", s, fixed = TRUE), "Mixed", g)); assign(nm, df) }

collapse_multi = function(v) { v = as.character(v); v[grepl("/", v, fixed = TRUE) & v != "N/A"] = "Mixed"; v }
subtype_colors = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3", "NEU" = "goldenrod2", "Mixed" = "grey80", "Discordant" = "grey50", "N/A" = "white")
legend_gp = list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 5))
anno_cols = c(GSVA = "GSVA_GBM_Subtype", ssGSEA = "ssGSEA_GBM_Subtype", `Zakharova et al.` = "Zakharova_2022_GBM_Subtype", `Song et al.` = "Song_2024_GBM_Subtype", `Wang et al.` = "Wang_2017_GBM_Subtype")
subtype_mat = sapply(factors_gbmlgg_tcga[anno_cols], collapse_multi); colnames(subtype_mat) = names(anno_cols)
column_ha = HeatmapAnnotation(`GBM Subtype` = subtype_mat, col = list(`GBM Subtype` = subtype_colors), annotation_legend_param = list(`GBM Subtype` = c(legend_gp, list(nrow = 2, by_row = TRUE))), annotation_name_gp = gpar(fontsize = 6))
temp_gsva = gsva_scores[rownames(gsva_scores) %in% rownames(factors_gbmlgg_tcga), 1:3, drop = FALSE]; colnames(temp_gsva) = paste0(c("CLS", "MES", "PN"), " (GSVA)")
temp_gsea = gsea_scores[rownames(gsea_scores) %in% rownames(factors_gbmlgg_tcga), 1:3, drop = FALSE]; colnames(temp_gsea) = paste0(c("CLS", "MES", "PN"), " (ssGSEA)")
ht_list = Heatmap(t(temp_gsva), name = "GSVA Enrichment Score", top_annotation = column_ha, show_column_names = FALSE, heatmap_legend_param = c(legend_gp, list(direction = "horizontal")), row_names_gp = gpar(fontsize = 6)) %v% Heatmap(t(temp_gsea), name = "ssGSEA Enrichment Score", show_column_names = FALSE, heatmap_legend_param = c(legend_gp, list(direction = "horizontal")), row_names_gp = gpar(fontsize = 6))
fig1a = grid::grid.grabExpr(ComplexHeatmap::draw(ht_list, heatmap_legend_side = "top", annotation_legend_side = "top", merge_legend = FALSE))

figs1a = ggplot(melt(round(cor(cbind(gsva_scores, gsea_scores)[, order(c(seq_along(gsva_scores), seq_along(gsea_scores)))], method = "spearman"), 2)), aes(Var2, Var1, fill = value)) + geom_tile(color = "white") + labs(x = "Enrichment Score", y = "Enrichment Score") + scale_fill_gradient2(low = "cadetblue2", high = "orangered2", mid = "white", midpoint = 0, limit = c(-1, 1), space = "Lab", name = "Spearman\nCorrelation") + scale_y_discrete(labels = c("CLS (GSVA)", "CLS (ssGSEA)", "MES (GSVA)", "MES (ssGSEA)", "PN (GSVA)", "PN (ssGSEA)")) + scale_x_discrete(labels = c("CLS (GSVA)", "CLS (ssGSEA)", "MES (GSVA)", "MES (ssGSEA)", "PN (GSVA)", "PN (ssGSEA)")) + theme_minimal() + coord_fixed() + geom_text(aes(Var2, Var1, label = value), color = "black", size = 2) + theme(panel.grid.major = element_blank(), panel.border = element_blank(), panel.background = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), legend.position = "right", legend.justification = "left", legend.key.width = unit(0.75, "lines"), legend.key.height = unit(0.75, "lines"), text = element_text(size = 6), legend.margin = margin(c(0, 0, 0, 0)))
figs1b = local({ subtype_levels = c("CLS", "MES", "PN", "Mixed"); gsea_m = collapse_multi(labels_gsea); gsva_m = collapse_multi(labels_gsva); count_df = as.data.frame(table(labels_gsea = factor(gsea_m, levels = subtype_levels), labels_gsva = factor(gsva_m, levels = subtype_levels)), stringsAsFactors = FALSE); ggplot(count_df, aes(x = labels_gsva, y = labels_gsea, fill = Freq)) + geom_tile(color = "white") + geom_text(aes(label = Freq), color = "black", size = 2) + scale_x_discrete(limits = subtype_levels, drop = FALSE) + scale_y_discrete(limits = subtype_levels, drop = FALSE) + scale_fill_gradient2(low = "cadetblue2", mid = "white", high = "orangered2", midpoint = median(count_df$Freq), space = "Lab", name = "Sample\nCount") + coord_fixed() + labs(x = "GSVA Subtype", y = "ssGSEA Subtype") + theme_minimal(base_size = 6) + theme(panel.grid = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), legend.position = "right", legend.justification = "left", legend.key.size = unit(0.75, "lines"), legend.margin = margin()) })
figs1c=rbind(factors_gbmlgg_tcga[,c("GSVA_CLS","GSVA_MES","GSVA_PN")], factors_gbmlgg_cgga[,c("GSVA_CLS","GSVA_MES","GSVA_PN")], factors_gbmlgg_glass[,c("GSVA_CLS","GSVA_MES","GSVA_PN")]) %>% tidyr::pivot_longer(cols = everything(), names_to = "Subtype", values_to = "Score") %>% dplyr::mutate(Subtype = gsub("^GSVA_", "", Subtype)) %>% ggplot(aes(x = Score, fill = Subtype, color = Subtype)) + geom_density(alpha = 0.4) + scale_fill_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + scale_color_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + theme_classic() + theme(text = element_text(size = 6)) + labs(x = "GSVA Score", y = "Density")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))
figs1d=rbind(factors_gbmlgg_tcga[,c("ssGSEA_CLS","ssGSEA_MES","ssGSEA_PN")], factors_gbmlgg_cgga[,c("ssGSEA_CLS","ssGSEA_MES","ssGSEA_PN")], factors_gbmlgg_glass[,c("ssGSEA_CLS","ssGSEA_MES","ssGSEA_PN")]) %>% tidyr::pivot_longer(cols = everything(), names_to = "Subtype", values_to = "Score") %>% dplyr::mutate(Subtype = gsub("^ssGSEA_", "", Subtype)) %>% ggplot(aes(x = Score, fill = Subtype, color = Subtype)) + geom_density(alpha = 0.4) + scale_fill_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + scale_color_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + theme_classic() + theme(text = element_text(size = 6)) + labs(x = "ssGSEA Score", y = "Density")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))

df_concordance = factors_gbmlgg_tcga[, c("Consensus_GBM_Subtypee", "ssGSEA_GBM_Subtype", "Zakharova_2022_GBM_Subtype", "Song_2024_GBM_Subtype", "Wang_2017_GBM_Subtype")]
colnames(df_concordance) = c("GSVA", "ssGSEA", "Zakharova et al.", "Song et al.", "Wang et al.")
methods = colnames(df_concordance)
kappa_matrix = matrix(NA, nrow = length(methods), ncol = length(methods), dimnames = list(methods, methods))
for(i in 1:length(methods)) { for(j in 1:length(methods)) { if(i == j) { kappa_matrix[i, j] = 1.00 } else if(i < j) { valid = df_concordance[, i] != "N/A" & df_concordance[, j] != "N/A" & !grepl("/", df_concordance[, i]) & !grepl("/", df_concordance[, j]); k_val = irr::kappa2(df_concordance[valid, c(i, j)])$value; kappa_matrix[i, j] = round(k_val, 2); kappa_matrix[j, i] = kappa_matrix[i, j] } } }
fig1e = ggplot(reshape2::melt(kappa_matrix), aes(x = Var1, y = Var2, fill = value)) + geom_tile(color = "white") + geom_text(aes(label = sprintf("%.2f", value)), color = "black", size = 2) + scale_fill_gradient(low = "white", high = "red", limits = c(0, 1), name = "Cohen's Kappa\nAgreement") + theme_classic() + coord_fixed() + labs(x = NULL, y = NULL) + theme(text = element_text(size = 6), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), legend.key.width = unit(0.75, "lines"), legend.key.height = unit(0.75, "lines"))

#################################################
#####Deconvolution/Entropy (Bulk GBM)#######
#################################################
compute_cve_entropy = function(cve_matrix, gene_list) {
  cve_matrix=cve_matrix[rownames(cve_matrix)%in%sort(unique(gene_list)),]
  linear_matrix = 2^(cve_matrix)
  sample_sums = colSums(linear_matrix)
  p_matrix = sweep(linear_matrix, 2, sample_sums, FUN = "/")
  entropy_vector = -colSums(p_matrix * log2(p_matrix))
  return(entropy_vector)
}
entropy_tcga = compute_cve_entropy(cve_gene_gbmlgg_tcga, unlist(molecular_signature))
entropy_cgga = compute_cve_entropy(cve_gene_gbmlgg_cgga, unlist(molecular_signature))
entropy_glass = compute_cve_entropy(cve_gene_gbmlgg_glass, unlist(molecular_signature))
entropy_all_tcga = compute_cve_entropy(cve_gene_gbmlgg_tcga, rownames(cve_gene_gbmlgg_tcga))
entropy_all_cgga = compute_cve_entropy(cve_gene_gbmlgg_cgga, rownames(cve_gene_gbmlgg_tcga))
entropy_all_glass = compute_cve_entropy(cve_gene_gbmlgg_glass, rownames(cve_gene_gbmlgg_tcga))

get_median_class = function(x) {
  med = median(x, na.rm = TRUE)
  ifelse(x >= med, "High", "Low")
}
entropy_class_tcga = get_median_class(entropy_tcga)
entropy_class_cgga = get_median_class(entropy_cgga)
entropy_class_glass = get_median_class(entropy_glass)

entropy_scores=data.frame(GBM_Subtype_Shannon_Entropy=c(entropy_tcga,entropy_cgga,entropy_glass),GBM_Subtype_Shannon_Entropy_Level=c(entropy_class_tcga,entropy_class_cgga,entropy_class_glass))
rownames(entropy_scores)=names(c(entropy_tcga,entropy_cgga,entropy_glass))
write.csv(data.frame(Sample_ID=rownames(entropy_scores),entropy_scores),"Pub_CMP/Glioblastoma_Entropy_Scores.csv",row.names = F)

factors_gbmlgg_tcga=cbind(factors_gbmlgg_tcga,data.frame(GBM_Subtype_Shannon_Entropy=entropy_tcga,GBM_Subtype_Shannon_Entropy_All=entropy_all_tcga,GBM_Subtype_Shannon_Entropy_Level=entropy_class_tcga))
factors_gbmlgg_cgga=cbind(factors_gbmlgg_cgga,data.frame(GBM_Subtype_Shannon_Entropy=entropy_cgga,GBM_Subtype_Shannon_Entropy_All=entropy_all_cgga,GBM_Subtype_Shannon_Entropy_Level=entropy_class_cgga))
factors_gbmlgg_glass=cbind(factors_gbmlgg_glass,data.frame(GBM_Subtype_Shannon_Entropy=entropy_glass,GBM_Subtype_Shannon_Entropy_All=entropy_all_glass,GBM_Subtype_Shannon_Entropy_Level=entropy_class_glass))

temp=merge(factors_gbmlgg_tcga,estimate_deconv,by="TCGA_ID")
temp=temp[temp$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
fig2a=ggplot(temp, aes(x=Consensus_GBM_Subtype, y=ESTIMATE_Tumor_Purity, fill=Consensus_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=1)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Tumor Purity")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(0.6,1.1)
fig2b=ggplot(temp, aes(x=Consensus_GBM_Subtype, y=ESTIMATE_Immune_Score, fill=Consensus_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=1700)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Immune Score")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(-1500,2500)
figs2a=ggplot(temp, aes(x=Consensus_GBM_Subtype, y=ESTIMATE_Stromal_Score, fill=Consensus_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=1100)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Stromal Score")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(-1500,1750)

temp=rbind(data.frame(Dataset="TCGA",factors_gbmlgg_tcga[,c("GSVA_CLS","GSVA_MES","GSVA_PN","Consensus_GBM_Subtype","GBM_Subtype_Shannon_Entropy","GBM_Subtype_Shannon_Entropy_All","GBM_Subtype_Shannon_Entropy_Level")]),data.frame(Dataset="CGGA",factors_gbmlgg_cgga[,c("GSVA_CLS","GSVA_MES","GSVA_PN","Consensus_GBM_Subtype","GBM_Subtype_Shannon_Entropy","GBM_Subtype_Shannon_Entropy_All","GBM_Subtype_Shannon_Entropy_Level")]),data.frame(Dataset="GLASS",factors_gbmlgg_glass[,c("GSVA_CLS","GSVA_MES","GSVA_PN","Consensus_GBM_Subtype","GBM_Subtype_Shannon_Entropy","GBM_Subtype_Shannon_Entropy_All","GBM_Subtype_Shannon_Entropy_Level")]))
temp=temp[temp$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
fig2c=ggplot(temp, aes(x=Consensus_GBM_Subtype, y=GBM_Subtype_Shannon_Entropy, fill=Consensus_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=6.25)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Shannon Entropy (GBM Subtype)")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(2,7.5)
figs2c=ggplot(temp, aes(x=Consensus_GBM_Subtype, y=GBM_Subtype_Shannon_Entropy_All, fill=Consensus_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=12.75)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Shannon Entropy (Transcriptome-wide)")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(9.5,14)

temp=data.frame(rbind(data.frame(GBM_Subtype=table(temp[temp$GBM_Subtype_Shannon_Entropy_Level=="High","Consensus_GBM_Subtype"]),Shannon_Entropy_Level="High Entropy"),data.frame(GBM_Subtype=table(temp[temp$GBM_Subtype_Shannon_Entropy_Level=="Low","Consensus_GBM_Subtype"]),Shannon_Entropy_Level="Low Entropy")))
colnames(temp)=c("GBM_Subtype","value","Shannon_Entropy_Level")
temp$value=as.numeric(temp$value)
fig2d=ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Shannon_Entropy_Level, fill = GBM_Subtype))+scale_fill_manual(values=c(CLS="indianred3",MES="seagreen3",PN="dodgerblue3"))+ylab("Fraction of Samples")+labs(fill = "GBM\nSubtype")+xlab("Risk Group")+scale_y_continuous(breaks = scales::pretty_breaks(n = 10))+theme_classic()+ theme(text = element_text(size = 6),legend.position = "top",legend.justification = "left")+scale_x_productlist(name = "Shannon Entropy Group")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))

temp = merge(factors_gbmlgg_tcga, estimate_deconv, by = "TCGA_ID")
temp = temp[temp$Consensus_GBM_Subtype %in% c("CLS", "MES", "PN"), ]
figs2b = ggplot(temp, aes(x = ESTIMATE_Tumor_Purity, y = GBM_Subtype_Shannon_Entropy, color = Consensus_GBM_Subtype)) + geom_point(size = 0.8, alpha = 0.7) + geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) + ggpubr::stat_cor(aes(color = Consensus_GBM_Subtype), method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 1.8, show.legend = FALSE) + theme_classic() + scale_color_manual(values = c(CLS = "indianred3", MES = "seagreen3", PN = "dodgerblue3")) + guides(color = guide_legend(title = "GBM\nSubtype", nrow = 1, byrow = TRUE)) + xlab("Tumor Purity") + ylab("Shannon Entropy (GBM Subtype)") + theme(text = element_text(size = 6), legend.key.width = unit(0.75, "lines"), legend.key.height = unit(0.75, "lines"), legend.position = "top", legend.justification = "left")

#################################################
#####limma DEGs (Bulk GBM)#######
#################################################
sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[!is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex) & factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_tcga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_tcga$Diagnosis_Age)
sub_cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[,colnames(cts_gene_gbmlgg_tcga) %in% rownames(sub_factors_gbmlgg_tcga)]
sub_dge_gene_gbmlgg_tcga = DGEList(sub_cts_gene_gbmlgg_tcga)
sub_dge_gene_gbmlgg_tcga = calcNormFactors(sub_dge_gene_gbmlgg_tcga)

design = ~0+Consensus_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+Read_Length
L = makeContrastsDream(design, sub_factors_gbmlgg_tcga, contrasts = c(CLS = "Consensus_GBM_SubtypeCLS - (Consensus_GBM_SubtypeMES+Consensus_GBM_SubtypePN)/2",
                                                                       MES = "Consensus_GBM_SubtypeMES - (Consensus_GBM_SubtypeCLS+Consensus_GBM_SubtypePN)/2",
                                                                       PN = "Consensus_GBM_SubtypePN - (Consensus_GBM_SubtypeMES+Consensus_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_tcga, design, sub_factors_gbmlgg_tcga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_tcga, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_tcga_gbm_enrich_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_enrich_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_enrich_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_tcga_gbm_enrich_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_enrich_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_enrich_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype %in% c("CLS","MES","PN") & !is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex),]
sub_factors_gbmlgg_tcga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_tcga$Diagnosis_Age)
sub_cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[,colnames(cts_gene_gbmlgg_tcga) %in% rownames(sub_factors_gbmlgg_tcga)]
sub_dge_gene_gbmlgg_tcga = DGEList(sub_cts_gene_gbmlgg_tcga)
sub_dge_gene_gbmlgg_tcga = calcNormFactors(sub_dge_gene_gbmlgg_tcga)

design = ~0+Zakharova_2022_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+Read_Length
L = makeContrastsDream(design, sub_factors_gbmlgg_tcga, contrasts = c(CLS = "Zakharova_2022_GBM_SubtypeCLS - (Zakharova_2022_GBM_SubtypeMES+Zakharova_2022_GBM_SubtypePN)/2", 
                                                                       MES = "Zakharova_2022_GBM_SubtypeMES - (Zakharova_2022_GBM_SubtypeCLS+Zakharova_2022_GBM_SubtypePN)/2", 
                                                                       PN = "Zakharova_2022_GBM_SubtypePN - (Zakharova_2022_GBM_SubtypeMES+Zakharova_2022_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_tcga, design, sub_factors_gbmlgg_tcga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_tcga, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_tcga_gbm_Zakharova_2022_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_Zakharova_2022_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_Zakharova_2022_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_tcga_gbm_Zakharova_2022_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_Zakharova_2022_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_Zakharova_2022_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Song_2024_GBM_Subtype %in% c("CLS","MES","PN") & !is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex),]
sub_factors_gbmlgg_tcga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_tcga$Diagnosis_Age)
sub_cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[,colnames(cts_gene_gbmlgg_tcga) %in% rownames(sub_factors_gbmlgg_tcga)]
sub_dge_gene_gbmlgg_tcga = DGEList(sub_cts_gene_gbmlgg_tcga)
sub_dge_gene_gbmlgg_tcga = calcNormFactors(sub_dge_gene_gbmlgg_tcga)

design = ~0+Song_2024_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+Read_Length
L = makeContrastsDream(design, sub_factors_gbmlgg_tcga, contrasts = c(CLS = "Song_2024_GBM_SubtypeCLS - (Song_2024_GBM_SubtypeMES+Song_2024_GBM_SubtypePN)/2", 
                                                                       MES = "Song_2024_GBM_SubtypeMES - (Song_2024_GBM_SubtypeCLS+Song_2024_GBM_SubtypePN)/2", 
                                                                       PN = "Song_2024_GBM_SubtypePN - (Song_2024_GBM_SubtypeMES+Song_2024_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_tcga, design, sub_factors_gbmlgg_tcga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_tcga, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_tcga_gbm_Song_2024_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_Song_2024_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_Song_2024_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_tcga_gbm_Song_2024_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_Song_2024_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_Song_2024_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Wang_2017_GBM_Subtype %in% c("CLS","MES","PN") & !is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex),]
sub_factors_gbmlgg_tcga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_tcga$Diagnosis_Age)
sub_cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[,colnames(cts_gene_gbmlgg_tcga) %in% rownames(sub_factors_gbmlgg_tcga)]
sub_dge_gene_gbmlgg_tcga = DGEList(sub_cts_gene_gbmlgg_tcga)
sub_dge_gene_gbmlgg_tcga = calcNormFactors(sub_dge_gene_gbmlgg_tcga)

design = ~0+Wang_2017_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+Read_Length
L = makeContrastsDream(design, sub_factors_gbmlgg_tcga, contrasts = c(CLS = "Wang_2017_GBM_SubtypeCLS - (Wang_2017_GBM_SubtypeMES+Wang_2017_GBM_SubtypePN)/2", 
                                                                       MES = "Wang_2017_GBM_SubtypeMES - (Wang_2017_GBM_SubtypeCLS+Wang_2017_GBM_SubtypePN)/2", 
                                                                       PN = "Wang_2017_GBM_SubtypePN - (Wang_2017_GBM_SubtypeMES+Wang_2017_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_tcga, design, sub_factors_gbmlgg_tcga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_tcga, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_tcga_gbm_Wang_2017_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_Wang_2017_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_Wang_2017_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_tcga_gbm_Wang_2017_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_Wang_2017_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_Wang_2017_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")

x_cls=data.frame(t(data.frame(res_gene_tcga_gbm_enrich_cls$padj<0.05,res_gene_tcga_gbm_Zakharova_2022_cls$padj<0.05,res_gene_tcga_gbm_Song_2024_cls$padj<0.05,res_gene_tcga_gbm_Wang_2017_cls$padj<0.05)))
colnames(x_cls)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_cls)=c(paste0("Consensus: ",paste0(table(res_gene_tcga_gbm_enrich_cls$padj<0.05)[2]), " DEGs"), paste0("Zakharova et al.: ",paste0(table(res_gene_tcga_gbm_Zakharova_2022_cls$padj<0.05)[2]), " DEGs"), paste0("Song et al.: ",paste0(table(res_gene_tcga_gbm_Song_2024_cls$padj<0.05)[2]), " DEGs"), paste0("Wang et al.: ",paste0(table(res_gene_tcga_gbm_Wang_2017_cls$padj<0.05)[2]), " DEGs"))
grp_cls=x_cls %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig1b=grp_cls %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="indianred3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "indianred3",combmatrix.panel.line.color = "indianred3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_mes=data.frame(t(data.frame(res_gene_tcga_gbm_enrich_mes$padj<0.05,res_gene_tcga_gbm_Zakharova_2022_mes$padj<0.05,res_gene_tcga_gbm_Song_2024_mes$padj<0.05,res_gene_tcga_gbm_Wang_2017_mes$padj<0.05)))
colnames(x_mes)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_mes)=c(paste0("Consensus: ",paste0(table(res_gene_tcga_gbm_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("Zakharova et al.: ",paste0(table(res_gene_tcga_gbm_Zakharova_2022_mes$padj<0.05)[2]), " DEGs"), paste0("Song et al.: ",paste0(table(res_gene_tcga_gbm_Song_2024_mes$padj<0.05)[2]), " DEGs"), paste0("Wang et al.: ",paste0(table(res_gene_tcga_gbm_Wang_2017_mes$padj<0.05)[2]), " DEGs"))
grp_mes=x_mes %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig1c=grp_mes %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="seagreen3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "seagreen3",combmatrix.panel.line.color = "seagreen3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_pn=data.frame(t(data.frame(res_gene_tcga_gbm_enrich_pn$padj<0.05,res_gene_tcga_gbm_Zakharova_2022_pn$padj<0.05,res_gene_tcga_gbm_Song_2024_pn$padj<0.05,res_gene_tcga_gbm_Wang_2017_pn$padj<0.05)))
colnames(x_pn)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_pn)=c(paste0("Consensus: ",paste0(table(res_gene_tcga_gbm_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("Zakharova et al.: ",paste0(table(res_gene_tcga_gbm_Zakharova_2022_pn$padj<0.05)[2]), " DEGs"), paste0("Song et al.: ",paste0(table(res_gene_tcga_gbm_Song_2024_pn$padj<0.05)[2]), " DEGs"), paste0("Wang et al.: ",paste0(table(res_gene_tcga_gbm_Wang_2017_pn$padj<0.05)[2]), " DEGs"))
grp_pn=x_pn %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig1d=grp_pn %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="dodgerblue3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "dodgerblue3",combmatrix.panel.line.color = "dodgerblue3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

sub_factors_gbmlgg_cgga=factors_gbmlgg_cgga[!is.na(factors_gbmlgg_cgga$Diagnosis_Age) & !is.na(factors_gbmlgg_cgga$Sex) & factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_cgga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_cgga$Diagnosis_Age)
sub_cts_gene_gbmlgg_cgga=cts_gene_gbmlgg_cgga[,colnames(cts_gene_gbmlgg_cgga) %in% rownames(sub_factors_gbmlgg_cgga)]
sub_dge_gene_gbmlgg_cgga = DGEList(sub_cts_gene_gbmlgg_cgga)
sub_dge_gene_gbmlgg_cgga = calcNormFactors(sub_dge_gene_gbmlgg_cgga)

design = ~0+Consensus_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+CGGA_Dataset_Detailed
L = makeContrastsDream(design, sub_factors_gbmlgg_cgga, contrasts = c(CLS = "Consensus_GBM_SubtypeCLS - (Consensus_GBM_SubtypeMES+Consensus_GBM_SubtypePN)/2",
                                                                       MES = "Consensus_GBM_SubtypeMES - (Consensus_GBM_SubtypeCLS+Consensus_GBM_SubtypePN)/2",
                                                                       PN = "Consensus_GBM_SubtypePN - (Consensus_GBM_SubtypeMES+Consensus_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_cgga, design, sub_factors_gbmlgg_cgga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_cgga, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_cgga_gbm_enrich_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_cgga_gbm_enrich_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_cgga_gbm_enrich_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_cgga_gbm_enrich_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_cgga_gbm_enrich_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_cgga_gbm_enrich_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")


sub_factors_gbmlgg_glass=factors_gbmlgg_glass[!is.na(factors_gbmlgg_glass$Diagnosis_Age) & !is.na(factors_gbmlgg_glass$Sex) & factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_glass$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_glass$Diagnosis_Age)
sub_cts_gene_gbmlgg_glass=cts_gene_gbmlgg_glass[,colnames(cts_gene_gbmlgg_glass) %in% rownames(sub_factors_gbmlgg_glass)]
sub_dge_gene_gbmlgg_glass = DGEList(sub_cts_gene_gbmlgg_glass)
sub_dge_gene_gbmlgg_glass = calcNormFactors(sub_dge_gene_gbmlgg_glass)

design = ~0+Consensus_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+Tissue_Source_Site_Detailed
L = makeContrastsDream(design, sub_factors_gbmlgg_glass, contrasts = c(CLS = "Consensus_GBM_SubtypeCLS - (Consensus_GBM_SubtypeMES+Consensus_GBM_SubtypePN)/2",
                                                                        MES = "Consensus_GBM_SubtypeMES - (Consensus_GBM_SubtypeCLS+Consensus_GBM_SubtypePN)/2",
                                                                        PN = "Consensus_GBM_SubtypePN - (Consensus_GBM_SubtypeMES+Consensus_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_glass, design, sub_factors_gbmlgg_glass, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_glass, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_glass_gbm_enrich_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_glass_gbm_enrich_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_glass_gbm_enrich_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_glass_gbm_enrich_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_glass_gbm_enrich_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_glass_gbm_enrich_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")

x_meta_cls=data.frame(t(data.frame(res_gene_tcga_gbm_enrich_cls$padj<0.05,res_gene_cgga_gbm_enrich_cls$padj<0.05,res_gene_glass_gbm_enrich_cls$padj<0.05)))
colnames(x_meta_cls)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_cls)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_enrich_cls$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_enrich_cls$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_enrich_cls$padj<0.05)[2]), " DEGs"))
grp_meta_cls=x_meta_cls %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
figs3a=grp_meta_cls %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="indianred3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "indianred3",combmatrix.panel.line.color = "indianred3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_meta_mes=data.frame(t(data.frame(res_gene_tcga_gbm_enrich_mes$padj<0.05,res_gene_cgga_gbm_enrich_mes$padj<0.05,res_gene_glass_gbm_enrich_mes$padj<0.05)))
colnames(x_meta_mes)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_mes)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_enrich_mes$padj<0.05)[2]), " DEGs"))
grp_meta_mes=x_meta_mes %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
figs3b=grp_meta_mes %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="seagreen3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "seagreen3",combmatrix.panel.line.color = "seagreen3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_meta_pn=data.frame(t(data.frame(res_gene_tcga_gbm_enrich_pn$padj<0.05,res_gene_cgga_gbm_enrich_pn$padj<0.05,res_gene_glass_gbm_enrich_pn$padj<0.05)))
colnames(x_meta_pn)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_pn)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_enrich_pn$padj<0.05)[2]), " DEGs"))
grp_meta_pn=x_meta_pn %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
figs3c=grp_meta_pn %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="dodgerblue3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "dodgerblue3",combmatrix.panel.line.color = "dodgerblue3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

##################################################
#####Pathway Enrichment (Bulk GBM)#####
##################################################
dbs = c("GO_Biological_Process_2025","CellMarker_2024")
enrich_gbmlgg_CLS_up = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_cls[, colSums(x_meta_cls) == 3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_enrich_cls[res_gene_tcga_gbm_enrich_cls$log2FC > 0, ]), ]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_CLS_down = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_cls[, colSums(x_meta_cls) == 3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_enrich_cls[res_gene_tcga_gbm_enrich_cls$log2FC < 0, ]), ]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_MES_up = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_mes[, colSums(x_meta_mes) == 3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_enrich_mes[res_gene_tcga_gbm_enrich_mes$log2FC > 0, ]), ]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_MES_down = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_mes[, colSums(x_meta_mes) == 3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_enrich_mes[res_gene_tcga_gbm_enrich_mes$log2FC < 0, ]), ]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_PN_up = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_pn[, colSums(x_meta_pn) == 3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_enrich_pn[res_gene_tcga_gbm_enrich_pn$log2FC > 0, ]), ]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_PN_down = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_pn[, colSums(x_meta_pn) == 3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_enrich_pn[res_gene_tcga_gbm_enrich_pn$log2FC < 0, ]), ]$HGNC_Symbol, dbs)
gc()

parse_enrichr_genes = function(gene_col) {
  strsplit(as.character(gene_col), "\\s*[;,]\\s*")
}

build_overlap_edges = function(df, min_overlap = 0.15) {
  gene_lists = parse_enrichr_genes(df$Genes)
  n = nrow(df)
  if (n < 2) return(data.frame(from = integer(), to = integer(), overlap = numeric()))
  edges = list()
  idx = 1L
  for (i in seq_len(n - 1L)) {
    gi = unique(gene_lists[[i]])
    gi = gi[nzchar(gi)]
    if (length(gi) == 0) next
    for (j in (i + 1L):n) {
      gj = unique(gene_lists[[j]])
      gj = gj[nzchar(gj)]
      if (length(gj) == 0) next
      inter_len = length(intersect(gi, gj))
      union_len = length(union(gi, gj))
      jaccard = if (union_len > 0) inter_len / union_len else 0
      if (jaccard >= min_overlap) {
        edges[[idx]] = data.frame(from = i, to = j, overlap = jaccard)
        idx = idx + 1L
      }
    }
  }
  if (length(edges) == 0) return(data.frame(from = integer(), to = integer(), overlap = numeric()))
  bind_rows(edges)
}

extract_bottom_legend = function(p) {
  comps = cowplot::get_plot_component(p, "guide-box", return_all = TRUE)
  if (!is.list(comps)) comps = list(comps)
  valid = Filter(function(x) !is.null(x) && !inherits(x, "zeroGrob"), comps)
  if (length(valid) == 0) return(grid::nullGrob())
  valid[[length(valid)]]
}

make_enrichment_network = function(enrich_obj, direction = c("up", "down"), db_index, top_n, min_overlap, up_high, down_low, v_stretch, h_compress, seed) {
  set.seed(seed)
  direction = match.arg(direction)
  sign_label = if (direction == "up") "Upregulated" else "Downregulated"
  df_sub = enrich_obj[[db_index]] %>% arrange(P.value) %>% slice_head(n = top_n) %>% mutate(Sign = sign_label)
  nodes = df_sub %>% mutate(Clean_Term = str_trim(sub("\\s*\\([^\\)]*\\)\\s*$", "", Term)), Wrapped_Term = str_wrap(Clean_Term, width = 20), Gene_Count = as.integer(sub("^.*/", "", Overlap)), Adj_P = pmax(as.numeric(Adjusted.P.value), .Machine$double.xmin), Score = log10(Adj_P), node_id = row_number())
  edges = build_overlap_edges(nodes, min_overlap = min_overlap)
  g_tbl = tbl_graph(nodes = nodes, edges = edges, directed = FALSE) %>% mutate(cluster = factor(group_louvain(weights = overlap)), deg = centrality_degree(weights = overlap)) %>% group_by(cluster) %>% mutate(cluster_n = n()) %>% ungroup() %>% filter(cluster_n >= 2L)
  top_ids = as_tibble(g_tbl) %>% group_by(cluster) %>% mutate(rank_key = scales::rescale(-Score, to = c(0, 1)) + scales::rescale(Gene_Count, to = c(0, 1))) %>% arrange(desc(rank_key), desc(deg)) %>% slice_head(n = 1L) %>% pull(node_id)
  g_tbl = g_tbl %>% mutate(cluster_label = ifelse(node_id %in% top_ids, str_wrap(Clean_Term, width = 14), NA_character_))
  lay = create_layout(g_tbl, layout = "fr", weights = overlap)
  lay$x = (lay$x - mean(lay$x, na.rm = TRUE)) * h_compress
  lay$y = (lay$y - mean(lay$y, na.rm = TRUE)) * v_stretch
  x_pad = max(diff(range(lay$x, na.rm = TRUE)) * 0.22, 0.55)
  y_pad = max(diff(range(lay$y, na.rm = TRUE)) * 0.24, 0.65)
  max_abs_score = max(abs(lay$Score), na.rm = TRUE)
  if (!is.finite(max_abs_score) || max_abs_score <= 0) max_abs_score = 1
  fill_high = if (direction == "up") up_high else down_low
  fill_title = paste0("Log10 Adjusted\np\u2212value (", sign_label, ")")
  base_theme = theme_void(base_size = 6) + theme(legend.position = "bottom", legend.title = element_text(size = 6, face = "bold", lineheight = 0.95), legend.text = element_text(size = 6), legend.key.size = unit(0.24, "lines"), legend.key.width = unit(0.32, "lines"), legend.key.height = unit(0.24, "lines"), plot.margin = margin(3, 4, 2, 4))
  p_net = ggraph(lay) + geom_mark_hull(aes(x = x, y = y, group = cluster), fill = "grey88", color = NA, alpha = 0.55, expand = unit(3, "mm"), concavity = 2) + geom_edge_link(aes(width = overlap), color = "grey45", alpha = 0.75, lineend = "round") + geom_node_point(aes(size = Gene_Count, fill = Score), shape = 21, color = "grey15", stroke = 0.45) + geom_label_repel(data = lay[!is.na(lay$cluster_label), ], aes(x = x, y = y, label = cluster_label), fontface = "bold", size = 4.4 / .pt, color = "grey10", fill = alpha("white", 0.75), label.size = NA, label.r = unit(0.8, "pt"), label.padding = unit(0.55, "pt"), force = 12.0, force_pull = 0.1, nudge_x = 0.15, nudge_y = 0.35, max.overlaps = Inf, max.iter = 20000, max.time = 5, box.padding = 0.8, point.padding = 0.8, min.segment.length = 0, segment.color = "red", segment.size = 0.35, seed = seed, na.rm = TRUE) + coord_cartesian(xlim = range(lay$x, na.rm = TRUE) + c(-x_pad, x_pad), ylim = range(lay$y, na.rm = TRUE) + c(-y_pad, y_pad), clip = "on") + scale_fill_gradient(low = fill_high, high = "grey92", limits = c(-max_abs_score, 0), labels = label_number(accuracy = 1), name = fill_title) + scale_edge_width(range = c(0.2, 1.3), name = "Gene\noverlap") + scale_size_continuous(range = c(1.2, 3.6), name = "Gene set\nsize") + base_theme + theme(legend.position = "none")
  p_fill_leg = p_net + base_theme + theme(legend.direction = "horizontal") + guides(fill = guide_colorbar(barwidth = unit(5.8, "lines"), barheight = unit(0.28, "lines"), title.position = "left", title.vjust = 0.5), edge_width = "none", size = "none")
  p_pair_leg = p_net + base_theme + theme(legend.box = "horizontal", legend.spacing.x = unit(3, "pt")) + guides(fill = "none", edge_width = guide_legend(nrow = 2, byrow = TRUE, keywidth = unit(0.45, "lines"), keyheight = unit(0.22, "lines"), order = 1), size = guide_legend(nrow = 2, byrow = TRUE, keywidth = unit(0.35, "lines"), keyheight = unit(0.22, "lines"), order = 2, override.aes = list(fill = "grey75", size = 1.8)))
  leg_top = suppressWarnings(extract_bottom_legend(p_fill_leg))
  leg_bot = suppressWarnings(extract_bottom_legend(p_pair_leg))
  plot_grid(p_net, leg_top, leg_bot, ncol = 1, rel_heights = c(1, 0.10, 0.16))
}

fig3a = make_enrichment_network(enrich_gbmlgg_CLS_up, direction = "up", db_index = 1L, top_n = 50L, min_overlap = 0.2, up_high = "indianred4", down_low = "indianred1", v_stretch = 1.75, h_compress = 0.65, seed = 101L)
fig3b = make_enrichment_network(enrich_gbmlgg_CLS_down, direction = "down", db_index = 1L, top_n = 50L, min_overlap = 0.2, up_high = "indianred4", down_low = "indianred1", v_stretch = 1.75, h_compress = 0.65, seed = 102L)
fig3c = make_enrichment_network(enrich_gbmlgg_MES_up, direction = "up", db_index = 1L, top_n = 50L, min_overlap = 0.2, up_high = "seagreen4", down_low = "seagreen1", v_stretch = 1.75, h_compress = 0.65, seed = 103L)
fig3d = make_enrichment_network(enrich_gbmlgg_MES_down, direction = "down", db_index = 1L, top_n = 50L, min_overlap = 0.2, up_high = "seagreen4", down_low = "seagreen1", v_stretch = 1.75, h_compress = 0.65, seed = 104L)
fig3e = make_enrichment_network(enrich_gbmlgg_PN_up, direction = "up", db_index = 1L, top_n = 50L, min_overlap = 0.2, up_high = "dodgerblue4", down_low = "dodgerblue1", v_stretch = 1.75, h_compress = 0.65, seed = 105L)
fig3f = make_enrichment_network(enrich_gbmlgg_PN_down, direction = "down", db_index = 1L, top_n = 50L, min_overlap = 0.2, up_high = "dodgerblue4", down_low = "dodgerblue1", v_stretch = 1.75, h_compress = 0.65, seed = 106L)

enrich_gbmlgg_CLS=data.frame(head(enrich_gbmlgg_CLS_up[[2]][order(enrich_gbmlgg_CLS_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],10),Sign="Upregulated")
enrich_gbmlgg_CLS$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_CLS$Term)
enrich_gbmlgg_CLS$Adjusted.P.value=signif(enrich_gbmlgg_CLS$Adjusted.P.value,2)
enrich_gbmlgg_CLS$P.value=round(log10(enrich_gbmlgg_CLS$Adjusted.P.value),1)
enrich_gbmlgg_CLS$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_CLS$Term), width = 30)
figs3d=plotEnrich(enrich_gbmlgg_CLS, showTerms = 10, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="indianred4",low="indianred1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

enrich_gbmlgg_MES=data.frame(head(enrich_gbmlgg_MES_up[[2]][order(enrich_gbmlgg_MES_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],10),Sign="Upregulated")
enrich_gbmlgg_MES$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_MES$Term)
enrich_gbmlgg_MES$Adjusted.P.value=signif(enrich_gbmlgg_MES$Adjusted.P.value,2)
enrich_gbmlgg_MES$P.value=round(log10(enrich_gbmlgg_MES$Adjusted.P.value),1)
enrich_gbmlgg_MES$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_MES$Term), width = 30)
figs3e=plotEnrich(enrich_gbmlgg_MES, showTerms = 10, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="seagreen4",low="seagreen1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

enrich_gbmlgg_PN=data.frame(head(enrich_gbmlgg_PN_up[[2]][order(enrich_gbmlgg_PN_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],10),Sign="Upregulated")
enrich_gbmlgg_PN$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_PN$Term)
enrich_gbmlgg_PN$Adjusted.P.value=signif(enrich_gbmlgg_PN$Adjusted.P.value,2)
enrich_gbmlgg_PN$P.value=round(log10(enrich_gbmlgg_PN$Adjusted.P.value),1)
enrich_gbmlgg_PN$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_PN$Term), width = 30)
figs3f=plotEnrich(enrich_gbmlgg_PN, showTerms = 10, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="dodgerblue4",low="dodgerblue1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

##################################################################
#####Molecular Signature Classification (Bulk GBM)#####
##################################################################
sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_cgga=factors_gbmlgg_cgga[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_glass=factors_gbmlgg_glass[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]

limma_filter = function(x, y, nfilter) {
  library(limma)
  library(dplyr)
  y = as.factor(y)
  design = model.matrix(~ 0 + y)
  fit = limma::lmFit(t(x), design)
  contrasts=as.vector(sapply(levels(y), function(cls) { paste0("y",cls, " - (", paste0("y",setdiff(levels(y), cls), collapse = " + "), ")/", length(setdiff(levels(y), cls))) }))
  contrast_matrix =limma::makeContrasts(contrasts=contrasts,levels=design)
  fit2 = limma::contrasts.fit(fit, contrast_matrix)
  fit2 = limma::eBayes(fit2)
  all_top_genes = unique(unlist(lapply(1:ncol(contrast_matrix), function(i){top = head(limma::topTable(fit2, coef = i, number = ncol(x), sort.by = "p", adjust.method="BH")  %>% .[order(.$adj.P.Val),],nfilter);rownames(top)})))
  matched_idx = sort(match(all_top_genes, colnames(x)))
  matched_idx
}

x=as.matrix(t(cve_gene_gbmlgg_tcga[,colnames(cve_gene_gbmlgg_tcga)%in%rownames(sub_factors_gbmlgg_tcga)]))
y=factor(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype)

cvfit_glm_lasso=nestcv.glmnet(y = y, x = x, family = "multinomial", cv.cores = 10, alphaSet = 1, n_outer_folds = 5, n_inner_folds = 5, finalCV = T, filterFUN = limma_filter, filter_options = list(nfilter=75), verbose = T)
cvfit_glm_ridge=nestcv.glmnet(y = y, x = x, family = "multinomial", cv.cores = 10, alphaSet = 0, n_outer_folds = 5, n_inner_folds = 5, finalCV = T, filterFUN = limma_filter, filter_options = list(nfilter=75), verbose = T)
cvfit_glm_elasticnet=nestcv.glmnet(y = y, x = x, family = "multinomial", cv.cores = 10, alphaSet = 0.5, n_outer_folds = 5, n_inner_folds = 5, finalCV = T, filterFUN = limma_filter, filter_options = list(nfilter=75), verbose = T)
cvfit_rf=nestcv.train(y = y, x = x, method = "rf",n_outer_folds = 5,n_inner_folds = 5, filterFUN = limma_filter, filter_options = list(nfilter=75),finalCV = T,tuneGrid=expand.grid(mtry=sqrt(ncol(x))),cv.cores = 10,savePredictions = "final")
cvfit_xgb=nestcv.train(y = y, x = x, method = "xgbDART",n_outer_folds = 5,n_inner_folds = 5, filterFUN = limma_filter, filter_options = list(nfilter=75),finalCV = T,tuneGrid=expand.grid(nrounds = 10, max_depth = 2, eta = 0.30, rate_drop = 0.10, skip_drop = 0.10, colsample_bytree = 0.90, min_child_weight = 2, subsample = 0.75, gamma = 0.10),cv.cores = 10,savePredictions = "final")

saveRDS(cvfit_glm_lasso,"Pub_CMP/GBM_Subtype_GLM_Lasso_Classifier.rds")
saveRDS(cvfit_glm_ridge,"Pub_CMP/GBM_Subtype_GLM_Ridge_Classifier.rds")
saveRDS(cvfit_glm_elasticnet,"Pub_CMP/GBM_Subtype_GLM_ElasticNet_Classifier.rds")
saveRDS(cvfit_rf,"Pub_CMP/GBM_Subtype_RandomForest_Model.rds")
saveRDS(cvfit_xgb,"Pub_CMP/GBM_Subtype_XGBoost_Model.rds")

tcga_glm_lasso=data.frame(predict(cvfit_glm_lasso,newdata = as.matrix(t(cve_gene_gbmlgg_tcga[,colnames(cve_gene_gbmlgg_tcga) %in% rownames(factors_gbmlgg_tcga)])),type="response"))
colnames(tcga_glm_lasso)=gsub("\\..*", "", colnames(tcga_glm_lasso))
tcga_glm_ridge=data.frame(predict(cvfit_glm_ridge,newdata = as.matrix(t(cve_gene_gbmlgg_tcga[,colnames(cve_gene_gbmlgg_tcga) %in% rownames(factors_gbmlgg_tcga)])),type="response"))
colnames(tcga_glm_ridge)=gsub("\\..*", "", colnames(tcga_glm_ridge))
tcga_glm_elasticnet=data.frame(predict(cvfit_glm_elasticnet,newdata = as.matrix(t(cve_gene_gbmlgg_tcga[,colnames(cve_gene_gbmlgg_tcga) %in% rownames(factors_gbmlgg_tcga)])),type="response"))
colnames(tcga_glm_elasticnet)=gsub("\\..*", "", colnames(tcga_glm_elasticnet))
tcga_rf=data.frame(predict(cvfit_rf,newdata = as.matrix(t(cve_gene_gbmlgg_tcga[,colnames(cve_gene_gbmlgg_tcga) %in% rownames(factors_gbmlgg_tcga)])),type="prob"))
tcga_xgb=data.frame(predict(cvfit_xgb,newdata = as.matrix(t(cve_gene_gbmlgg_tcga[,colnames(cve_gene_gbmlgg_tcga) %in% rownames(factors_gbmlgg_tcga)])),type="prob"))
rownames(tcga_xgb)=rownames(tcga_rf)

cgga_glm_lasso=data.frame(predict(cvfit_glm_lasso,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="response"))
colnames(cgga_glm_lasso)=gsub("\\..*", "", colnames(cgga_glm_lasso))
cgga_glm_ridge=data.frame(predict(cvfit_glm_ridge,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="response"))
colnames(cgga_glm_ridge)=gsub("\\..*", "", colnames(cgga_glm_ridge))
cgga_glm_elasticnet=data.frame(predict(cvfit_glm_elasticnet,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="response"))
colnames(cgga_glm_elasticnet)=gsub("\\..*", "", colnames(cgga_glm_elasticnet))
cgga_rf=data.frame(predict(cvfit_rf,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="prob"))
cgga_xgb=data.frame(predict(cvfit_xgb,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="prob"))
rownames(cgga_xgb)=rownames(cgga_rf)

glass_glm_lasso=data.frame(predict(cvfit_glm_lasso,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="response"))
colnames(glass_glm_lasso)=gsub("\\..*", "", colnames(glass_glm_lasso))
glass_glm_ridge=data.frame(predict(cvfit_glm_ridge,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="response"))
colnames(glass_glm_ridge)=gsub("\\..*", "", colnames(glass_glm_ridge))
glass_glm_elasticnet=data.frame(predict(cvfit_glm_elasticnet,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="response"))
colnames(glass_glm_elasticnet)=gsub("\\..*", "", colnames(glass_glm_elasticnet))
glass_rf=data.frame(predict(cvfit_rf,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="prob"))
glass_xgb=data.frame(predict(cvfit_xgb,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="prob"))
rownames(glass_xgb)=rownames(glass_rf)

get_pr_ci = function(class0, class1, n_boot = 1e3) {
  class0 = na.omit(class0)
  class1 = na.omit(class1)
  if(length(class0) == 0 || length(class1) == 0) return(c(0, 0))
  boot_aucs = replicate(n_boot, {
    b0 = sample(class0, replace = TRUE)
    b1 = sample(class1, replace = TRUE)
    PRROC::pr.curve(scores.class0 = b0, scores.class1 = b1)$auc.davis.goadrich
  })
  quantiles = quantile(boot_aucs, probs = c(0.025, 0.975), na.rm = TRUE)
  return(as.numeric(quantiles))
}

temp_pr_cls_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE))
ci_pr_cls_glm_lasso=list(get_pr_ci(tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1]))
plot_pr_cls_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE))
ci_pr_cls_glm_ridge=list(get_pr_ci(tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1]))
plot_pr_cls_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE))
ci_pr_cls_glm_elasticnet=list(get_pr_ci(tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1]))
plot_pr_cls_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], scores.class1 = glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE))
ci_pr_cls_rf=list(get_pr_ci(tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1]))
plot_pr_cls_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], scores.class1 = cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], scores.class1 = glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1], curve = TRUE))
ci_pr_cls_xgb=list(get_pr_ci(tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",1], tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="CLS",1], cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("MES","PN"),1]), get_pr_ci(glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype=="CLS",1], glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("MES","PN"),1]))
plot_pr_cls_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4a_1=ggplot(plot_pr_cls_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_lasso[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_lasso[[1]][1],2),"-",signif(ci_pr_cls_glm_lasso[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_lasso[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_lasso[[2]][1],2),"-",signif(ci_pr_cls_glm_lasso[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_lasso[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_lasso[[3]][1],2),"-",signif(ci_pr_cls_glm_lasso[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_2=ggplot(plot_pr_cls_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_ridge[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_ridge[[1]][1],2),"-",signif(ci_pr_cls_glm_ridge[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_ridge[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_ridge[[2]][1],2),"-",signif(ci_pr_cls_glm_ridge[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_ridge[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_ridge[[3]][1],2),"-",signif(ci_pr_cls_glm_ridge[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_3=ggplot(plot_pr_cls_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_elasticnet[[1]][1],2),"-",signif(ci_pr_cls_glm_elasticnet[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_elasticnet[[2]][1],2),"-",signif(ci_pr_cls_glm_elasticnet[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_glm_elasticnet[[3]][1],2),"-",signif(ci_pr_cls_glm_elasticnet[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_4=ggplot(plot_pr_cls_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_rf[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_rf[[1]][1],2),"-",signif(ci_pr_cls_rf[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_rf[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_rf[[2]][1],2),"-",signif(ci_pr_cls_rf[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_rf[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_rf[[3]][1],2),"-",signif(ci_pr_cls_rf[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_5=ggplot(plot_pr_cls_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_xgb[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_xgb[[1]][1],2),"-",signif(ci_pr_cls_xgb[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_xgb[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_xgb[[2]][1],2),"-",signif(ci_pr_cls_xgb[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_xgb[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_cls_xgb[[3]][1],2),"-",signif(ci_pr_cls_xgb[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))

temp_roc_cls_glm_lasso=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_lasso[rownames(tcga_glm_lasso)%in%rownames(sub_factors_gbmlgg_tcga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_lasso[rownames(cgga_glm_lasso)%in%rownames(sub_factors_gbmlgg_cgga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_lasso[rownames(glass_glm_lasso)%in%rownames(sub_factors_gbmlgg_glass),-1]),levels = c(1,0)))
temp_roc_cls_glm_ridge=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_ridge[rownames(tcga_glm_ridge)%in%rownames(sub_factors_gbmlgg_tcga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_ridge[rownames(cgga_glm_ridge)%in%rownames(sub_factors_gbmlgg_cgga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_ridge[rownames(glass_glm_ridge)%in%rownames(sub_factors_gbmlgg_glass),-1]),levels = c(1,0)))
temp_roc_cls_glm_elasticnet=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_elasticnet[rownames(tcga_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_tcga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_elasticnet[rownames(cgga_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_cgga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_elasticnet[rownames(glass_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_glass),-1]),levels = c(1,0)))
temp_roc_cls_rf=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_rf[rownames(tcga_rf)%in%rownames(sub_factors_gbmlgg_tcga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_rf[rownames(cgga_rf)%in%rownames(sub_factors_gbmlgg_cgga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_rf[rownames(glass_rf)%in%rownames(sub_factors_gbmlgg_glass),-1]),levels = c(1,0)))
temp_roc_cls_xgb=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_xgb[rownames(tcga_xgb)%in%rownames(sub_factors_gbmlgg_tcga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_xgb[rownames(cgga_xgb)%in%rownames(sub_factors_gbmlgg_cgga),-1]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_xgb[rownames(glass_xgb)%in%rownames(sub_factors_gbmlgg_glass),-1]),levels = c(1,0)))

figs4a_1=ggroc(temp_roc_cls_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_lasso[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_lasso[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_lasso[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_lasso[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_lasso[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_lasso[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_lasso[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_lasso[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_lasso[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_2=ggroc(temp_roc_cls_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_ridge[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_ridge[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_ridge[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_ridge[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_ridge[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_ridge[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_ridge[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_ridge[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_ridge[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_3=ggroc(temp_roc_cls_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_elasticnet[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_elasticnet[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_elasticnet[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_elasticnet[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_elasticnet[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_elasticnet[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_elasticnet[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_glm_elasticnet[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_glm_elasticnet[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_4=ggroc(temp_roc_cls_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_rf[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_rf[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_rf[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_cls_rf[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_rf[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_rf[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_cls_rf[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_rf[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_rf[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_5=ggroc(temp_roc_cls_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_xgb[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_xgb[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_xgb[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_cls_xgb[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_xgb[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_xgb[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_cls_xgb[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_cls_xgb[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_cls_xgb[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))

temp_pr_mes_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE))
ci_pr_mes_glm_lasso=list(get_pr_ci(tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2]))
plot_pr_mes_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE))
ci_pr_mes_glm_ridge=list(get_pr_ci(tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2]))
plot_pr_mes_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE))
ci_pr_mes_glm_elasticnet=list(get_pr_ci(tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2]))
plot_pr_mes_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], scores.class1 = tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], scores.class1 = cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], scores.class1 = glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE))
ci_pr_mes_rf=list(get_pr_ci(tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2]))
plot_pr_mes_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], scores.class1 = tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], scores.class1 = cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], scores.class1 = glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2], curve = TRUE))
ci_pr_mes_xgb=list(get_pr_ci(tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",2], tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="MES",2], cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","PN"),2]), get_pr_ci(glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype=="MES",2], glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","PN"),2]))
plot_pr_mes_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4b_1=ggplot(plot_pr_mes_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_lasso[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_lasso[[1]][1],2),"-",signif(ci_pr_mes_glm_lasso[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_lasso[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_lasso[[2]][1],2),"-",signif(ci_pr_mes_glm_lasso[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_lasso[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_lasso[[3]][1],2),"-",signif(ci_pr_mes_glm_lasso[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_2=ggplot(plot_pr_mes_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_ridge[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_ridge[[1]][1],2),"-",signif(ci_pr_mes_glm_ridge[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_ridge[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_ridge[[2]][1],2),"-",signif(ci_pr_mes_glm_ridge[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_ridge[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_ridge[[3]][1],2),"-",signif(ci_pr_mes_glm_ridge[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_3=ggplot(plot_pr_mes_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_elasticnet[[1]][1],2),"-",signif(ci_pr_mes_glm_elasticnet[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_elasticnet[[2]][1],2),"-",signif(ci_pr_mes_glm_elasticnet[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_glm_elasticnet[[3]][1],2),"-",signif(ci_pr_mes_glm_elasticnet[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_4=ggplot(plot_pr_mes_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_rf[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_rf[[1]][1],2),"-",signif(ci_pr_mes_rf[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_rf[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_rf[[2]][1],2),"-",signif(ci_pr_mes_rf[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_rf[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_rf[[3]][1],2),"-",signif(ci_pr_mes_rf[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_5=ggplot(plot_pr_mes_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_xgb[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_xgb[[1]][1],2),"-",signif(ci_pr_mes_xgb[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_xgb[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_xgb[[2]][1],2),"-",signif(ci_pr_mes_xgb[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_xgb[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_mes_xgb[[3]][1],2),"-",signif(ci_pr_mes_xgb[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))

temp_roc_mes_glm_lasso=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_lasso[rownames(tcga_glm_lasso)%in%rownames(sub_factors_gbmlgg_tcga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_lasso[rownames(cgga_glm_lasso)%in%rownames(sub_factors_gbmlgg_cgga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_lasso[rownames(glass_glm_lasso)%in%rownames(sub_factors_gbmlgg_glass),-2]),levels = c(1,0)))
temp_roc_mes_glm_ridge=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_ridge[rownames(tcga_glm_ridge)%in%rownames(sub_factors_gbmlgg_tcga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_ridge[rownames(cgga_glm_ridge)%in%rownames(sub_factors_gbmlgg_cgga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_ridge[rownames(glass_glm_ridge)%in%rownames(sub_factors_gbmlgg_glass),-2]),levels = c(1,0)))
temp_roc_mes_glm_elasticnet=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_elasticnet[rownames(tcga_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_tcga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_elasticnet[rownames(cgga_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_cgga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_elasticnet[rownames(glass_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_glass),-2]),levels = c(1,0)))
temp_roc_mes_rf=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_rf[rownames(tcga_rf)%in%rownames(sub_factors_gbmlgg_tcga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_rf[rownames(cgga_rf)%in%rownames(sub_factors_gbmlgg_cgga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_rf[rownames(glass_rf)%in%rownames(sub_factors_gbmlgg_glass),-2]),levels = c(1,0)))
temp_roc_mes_xgb=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_xgb[rownames(tcga_xgb)%in%rownames(sub_factors_gbmlgg_tcga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_xgb[rownames(cgga_xgb)%in%rownames(sub_factors_gbmlgg_cgga),-2]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_xgb[rownames(glass_xgb)%in%rownames(sub_factors_gbmlgg_glass),-2]),levels = c(1,0)))

figs4b_1=ggroc(temp_roc_mes_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_lasso[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_lasso[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_lasso[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_lasso[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_lasso[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_lasso[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_lasso[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_lasso[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_lasso[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_2=ggroc(temp_roc_mes_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_ridge[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_ridge[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_ridge[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_ridge[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_ridge[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_ridge[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_ridge[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_ridge[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_ridge[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_3=ggroc(temp_roc_mes_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_elasticnet[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_elasticnet[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_elasticnet[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_elasticnet[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_elasticnet[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_elasticnet[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_elasticnet[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_glm_elasticnet[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_glm_elasticnet[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_4=ggroc(temp_roc_mes_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_rf[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_rf[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_rf[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_mes_rf[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_rf[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_rf[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_mes_rf[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_rf[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_rf[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_5=ggroc(temp_roc_mes_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_xgb[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_xgb[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_xgb[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_mes_xgb[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_xgb[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_xgb[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_mes_xgb[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_mes_xgb[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_mes_xgb[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))

temp_pr_pn_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE))
ci_pr_pn_glm_lasso=list(get_pr_ci(tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], tcga_glm_lasso[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], cgga_glm_lasso[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], glass_glm_lasso[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3]))
plot_pr_pn_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE))
ci_pr_pn_glm_ridge=list(get_pr_ci(tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], tcga_glm_ridge[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], cgga_glm_ridge[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], glass_glm_ridge[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3]))
plot_pr_pn_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE))
ci_pr_pn_glm_elasticnet=list(get_pr_ci(tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], tcga_glm_elasticnet[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], cgga_glm_elasticnet[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], glass_glm_elasticnet[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3]))
plot_pr_pn_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], scores.class1 = tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], scores.class1 = cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], scores.class1 = glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE))
ci_pr_pn_rf=list(get_pr_ci(tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], tcga_rf[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], cgga_rf[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], glass_rf[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3]))
plot_pr_pn_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], scores.class1 = tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], scores.class1 = cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], scores.class1 = glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3], curve = TRUE))
ci_pr_pn_xgb=list(get_pr_ci(tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",3], tcga_xgb[factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype=="PN",3], cgga_xgb[factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES"),3]), get_pr_ci(glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype=="PN",3], glass_xgb[factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES"),3]))
plot_pr_pn_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4c_1=ggplot(plot_pr_pn_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_lasso[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_lasso[[1]][1],2),"-",signif(ci_pr_pn_glm_lasso[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_lasso[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_lasso[[2]][1],2),"-",signif(ci_pr_pn_glm_lasso[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_lasso[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_lasso[[3]][1],2),"-",signif(ci_pr_pn_glm_lasso[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_2=ggplot(plot_pr_pn_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_ridge[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_ridge[[1]][1],2),"-",signif(ci_pr_pn_glm_ridge[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_ridge[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_ridge[[2]][1],2),"-",signif(ci_pr_pn_glm_ridge[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_ridge[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_ridge[[3]][1],2),"-",signif(ci_pr_pn_glm_ridge[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_3=ggplot(plot_pr_pn_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_elasticnet[[1]][1],2),"-",signif(ci_pr_pn_glm_elasticnet[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_elasticnet[[2]][1],2),"-",signif(ci_pr_pn_glm_elasticnet[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_glm_elasticnet[[3]][1],2),"-",signif(ci_pr_pn_glm_elasticnet[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_4=ggplot(plot_pr_pn_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_rf[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_rf[[1]][1],2),"-",signif(ci_pr_pn_rf[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_rf[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_rf[[2]][1],2),"-",signif(ci_pr_pn_rf[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_rf[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_rf[[3]][1],2),"-",signif(ci_pr_pn_rf[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_5=ggplot(plot_pr_pn_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_xgb[[1]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_xgb[[1]][1],2),"-",signif(ci_pr_pn_xgb[[1]][2],2),"])"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_xgb[[2]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_xgb[[2]][1],2),"-",signif(ci_pr_pn_xgb[[2]][2],2),"])"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_xgb[[3]]$auc.davis.goadrich,2),", 95% CI [",signif(ci_pr_pn_xgb[[3]][1],2),"-",signif(ci_pr_pn_xgb[[3]][2],2),"])")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.text = element_text(size=3.5), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))

temp_roc_pn_glm_lasso=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_lasso[rownames(tcga_glm_lasso)%in%rownames(sub_factors_gbmlgg_tcga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_lasso[rownames(cgga_glm_lasso)%in%rownames(sub_factors_gbmlgg_cgga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_lasso[rownames(glass_glm_lasso)%in%rownames(sub_factors_gbmlgg_glass),-3]),levels = c(1,0)))
temp_roc_pn_glm_ridge=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_ridge[rownames(tcga_glm_ridge)%in%rownames(sub_factors_gbmlgg_tcga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_ridge[rownames(cgga_glm_ridge)%in%rownames(sub_factors_gbmlgg_cgga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_ridge[rownames(glass_glm_ridge)%in%rownames(sub_factors_gbmlgg_glass),-3]),levels = c(1,0)))
temp_roc_pn_glm_elasticnet=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_elasticnet[rownames(tcga_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_tcga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_elasticnet[rownames(cgga_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_cgga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_elasticnet[rownames(glass_glm_elasticnet)%in%rownames(sub_factors_gbmlgg_glass),-3]),levels = c(1,0)))
temp_roc_pn_rf=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_rf[rownames(tcga_rf)%in%rownames(sub_factors_gbmlgg_tcga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_rf[rownames(cgga_rf)%in%rownames(sub_factors_gbmlgg_cgga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_rf[rownames(glass_rf)%in%rownames(sub_factors_gbmlgg_glass),-3]),levels = c(1,0)))
temp_roc_pn_xgb=list(roc(sapply(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_xgb[rownames(tcga_xgb)%in%rownames(sub_factors_gbmlgg_tcga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_xgb[rownames(cgga_xgb)%in%rownames(sub_factors_gbmlgg_cgga),-3]),levels = c(1,0)),roc(sapply(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_xgb[rownames(glass_xgb)%in%rownames(sub_factors_gbmlgg_glass),-3]),levels = c(1,0)))

figs4c_1=ggroc(temp_roc_pn_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_lasso[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_lasso[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_lasso[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_lasso[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_lasso[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_lasso[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_lasso[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_lasso[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_lasso[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_2=ggroc(temp_roc_pn_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_ridge[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_ridge[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_ridge[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_ridge[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_ridge[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_ridge[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_ridge[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_ridge[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_ridge[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_3=ggroc(temp_roc_pn_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_elasticnet[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_elasticnet[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_elasticnet[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_elasticnet[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_elasticnet[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_elasticnet[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_elasticnet[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_glm_elasticnet[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_glm_elasticnet[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_4=ggroc(temp_roc_pn_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_rf[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_rf[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_rf[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_pn_rf[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_rf[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_rf[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_pn_rf[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_rf[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_rf[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_5=ggroc(temp_roc_pn_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_xgb[[1]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_xgb[[1]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_xgb[[1]])[3],2),"])"),paste0("CGGA (AUROC=",signif(temp_roc_pn_xgb[[2]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_xgb[[2]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_xgb[[2]])[3],2),"])"),paste0("GLASS (AUROC=",signif(temp_roc_pn_xgb[[3]]$auc[1],2),", 95% CI [",signif(pROC::ci.auc(temp_roc_pn_xgb[[3]])[1],2),"-",signif(pROC::ci.auc(temp_roc_pn_xgb[[3]])[3],2),"])")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.text = element_text(size = 3.5),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))

factors_gbmlgg_tcga$Predicted_GLM_ElasticNet_Consensus_GBM_Subtype=apply(tcga_glm_elasticnet, 1, function(x) { colnames(tcga_glm_elasticnet)[which.max(x)] })
factors_gbmlgg_cgga$Predicted_GLM_ElasticNet_Consensus_GBM_Subtype=apply(cgga_glm_elasticnet, 1, function(x) { colnames(cgga_glm_elasticnet)[which.max(x)] })
factors_gbmlgg_glass$Predicted_GLM_ElasticNet_Consensus_GBM_Subtype=apply(glass_glm_elasticnet, 1, function(x) { colnames(glass_glm_elasticnet)[which.max(x)] })

temp_coef=rbind(data.frame(GBM_Subtype="CLS",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$CLS),Estimate=coef(cvfit_glm_elasticnet)$CLS),data.frame(GBM_Subtype="MES",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$MES),Estimate=coef(cvfit_glm_elasticnet)$MES),data.frame(GBM_Subtype="PN",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$PN),Estimate=coef(cvfit_glm_elasticnet)$PN))
temp_coef$id=1:nrow(temp_coef)
temp_coef=(merge(temp_coef,gene_labels,by="Ensembl_Gene_ID",all.x=T) %>% .[order(.$id),])[c(2,1,5,6,3)]
temp_coef[temp_coef$Ensembl_Gene_ID=="(Intercept)",]$HGNC_Symbol="(Intercept)"
temp_coef[temp_coef$Ensembl_Gene_ID=="(Intercept)",]$Entrez_Gene_ID="(Intercept)"
write.csv(temp_coef,"Pub_CMP/GBM_Subtype_Coefficients.csv",row.names = F)

#################################################
#####Survival (Bulk GBM)#######
#################################################
sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Recurrence_Status=="Primary",] %>% drop_na(OS_Time)
sub_factors_gbmlgg_tcga[,c(15,16)]=sapply(sub_factors_gbmlgg_tcga[,c(15,16)],as.numeric)

temp_cls=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype=="CLS",c("OS","OS_Time")]), data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Song_2024_GBM_Subtype=="CLS",c("OS","OS_Time")]), data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Wang_2017_GBM_Subtype=="CLS",c("OS","OS_Time")]), data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype=="CLS",c("OS","OS_Time")]))
temp_mes=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype=="MES",c("OS","OS_Time")]), data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Song_2024_GBM_Subtype=="MES",c("OS","OS_Time")]), data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Wang_2017_GBM_Subtype=="MES",c("OS","OS_Time")]), data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype=="MES",c("OS","OS_Time")]))
temp_pn=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype=="PN",c("OS","OS_Time")]), data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Song_2024_GBM_Subtype=="PN",c("OS","OS_Time")]), data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Wang_2017_GBM_Subtype=="PN",c("OS","OS_Time")]), data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype=="PN",c("OS","OS_Time")]))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_cls)
figs1e=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("Consensus","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_mes)
figs1f=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("Consensus","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_pn)
figs1g=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("Consensus","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Recurrence_Status=="Primary"&factors_gbmlgg_tcga$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_tcga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_tcga$Diagnosis_Age)
sub_factors_gbmlgg_cgga=factors_gbmlgg_cgga[factors_gbmlgg_cgga$Recurrence_Status=="Primary"&factors_gbmlgg_cgga$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_cgga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_cgga$Diagnosis_Age)
sub_factors_gbmlgg_glass=factors_gbmlgg_glass[factors_gbmlgg_glass$Recurrence_Status=="Primary"&factors_gbmlgg_glass$Consensus_GBM_Subtype%in%c("CLS","MES","PN"),]
sub_factors_gbmlgg_glass$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_glass$Diagnosis_Age)

cve_gene_gbmlgg_tcga_subset = cve_gene_gbmlgg_tcga[,colnames(cve_gene_gbmlgg_tcga)%in%rownames(sub_factors_gbmlgg_tcga)]
cve_gene_gbmlgg_cgga_subset = cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga)%in%rownames(sub_factors_gbmlgg_cgga)]
cve_gene_gbmlgg_glass_subset = cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass)%in%rownames(sub_factors_gbmlgg_glass)]

sub_factors_gbmlgg=rbind(data.frame(Dataset="TCGA",sub_factors_gbmlgg_tcga[,c("OS_Time","OS","GSVA_CLS","GSVA_MES","GSVA_PN","Consensus_GBM_Subtype","Diagnosis_Age","Sex")]),data.frame(Dataset="CGGA",sub_factors_gbmlgg_cgga[,c("OS_Time","OS","GSVA_CLS","GSVA_MES","GSVA_PN","Consensus_GBM_Subtype","Diagnosis_Age","Sex")]),data.frame(Dataset="GLASS",OS_Time=30.417*sub_factors_gbmlgg_glass[,c("OS_Time_Months")],sub_factors_gbmlgg_glass[,c("OS","GSVA_CLS","GSVA_MES","GSVA_PN","Consensus_GBM_Subtype","Diagnosis_Age","Sex")]))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Consensus_GBM_Subtype, data = sub_factors_gbmlgg)
fig5a = (ggsurvplot(fit, legend.title = "GBM\nSubtype", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("indianred3", "seagreen3", "dodgerblue3"), legend.labs = paste0(c("CLS", "MES", "PN"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival")

fit=survfit(Surv(OS_Time/30.417, OS) ~ Consensus_GBM_Subtype, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Dataset=="TCGA",])
figs5a = (ggsurvplot(fit, legend.title = "GBM\nSubtype", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("indianred3", "seagreen3", "dodgerblue3"), legend.labs = paste0(c("CLS", "MES", "PN"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) + xlab("Time (Months)") + ylab("Probability of Survival (TCGA)")

fit=survfit(Surv(OS_Time/30.417, OS) ~ Consensus_GBM_Subtype, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Dataset=="CGGA",])
figs5b = (ggsurvplot(fit, legend.title = "GBM\nSubtype", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("indianred3", "seagreen3", "dodgerblue3"), legend.labs = paste0(c("CLS", "MES", "PN"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) + xlab("Time (Months)") + ylab("Probability of Survival (CGGA)")

fit=survfit(Surv(OS_Time/30.417, OS) ~ Consensus_GBM_Subtype, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Dataset=="GLASS",])
figs5c = (ggsurvplot(fit, legend.title = "GBM\nSubtype", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("indianred3", "seagreen3", "dodgerblue3"), legend.labs = paste0(c("CLS", "MES", "PN"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) + xlab("Time (Months)") + ylab("Probability of Survival (GLASS)")

cl = makeCluster(detectCores())
clusterEvalQ(cl, { library("survival"); library("dplyr") })
subtypes = c("All", "CLS", "MES", "PN")
run_parallel_cox = function(expr_mat, fac_df, is_glass = FALSE, cluster = cl) {
  res = parLapply(cluster, 1:nrow(expr_mat), function(x, expr, fac, glass_flag) {
    gene_vals = unlist(expr[x, colnames(expr) %in% rownames(fac)]); fac$Gene = gene_vals
    form = if(glass_flag) { as.formula("Surv(OS_Time_Months * 30.417, OS) ~ Gene + Sex + Scaled_Diagnosis_Age") } else { as.formula("Surv(OS_Time, OS) ~ Gene + Sex + Scaled_Diagnosis_Age") }
    surv = summary(coxph(form, data = fac, robust = TRUE))
    data.frame(Ensembl_Gene_ID = rownames(expr)[x], Coef = surv$coefficients[1, 2], Low95CI = surv$conf.int[1, 3], Up95CI = surv$conf.int[1, 4], pval = surv$coefficients[1, 6])
  }, expr = expr_mat, fac = fac_df, glass_flag = is_glass)
  df = bind_rows(res); rownames(df) = df$Ensembl_Gene_ID; return(df)
}
dataset_results_by_subtype = list()
for (sub in subtypes) {
  if (sub == "All") {
    tcga_fac = sub_factors_gbmlgg_tcga; tcga_expr = cve_gene_gbmlgg_tcga_subset; cgga_fac = sub_factors_gbmlgg_cgga; cgga_expr = cve_gene_gbmlgg_cgga_subset
  } else {
    tcga_idx = which(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype == sub); tcga_fac = sub_factors_gbmlgg_tcga[tcga_idx, ]; tcga_expr = cve_gene_gbmlgg_tcga_subset[, colnames(cve_gene_gbmlgg_tcga_subset) %in% rownames(tcga_fac)]
    cgga_idx = which(sub_factors_gbmlgg_cgga$Consensus_GBM_Subtype == sub); cgga_fac = sub_factors_gbmlgg_cgga[cgga_idx, ]; cgga_expr = cve_gene_gbmlgg_cgga_subset[, colnames(cve_gene_gbmlgg_cgga_subset) %in% rownames(cgga_fac)]
    glass_idx = which(sub_factors_gbmlgg_glass$Consensus_GBM_Subtype == sub); glass_fac = sub_factors_gbmlgg_glass[glass_idx, ]; glass_expr = cve_gene_gbmlgg_glass_subset[, colnames(cve_gene_gbmlgg_glass_subset) %in% rownames(glass_fac)]
  }
  surv_tcga = run_parallel_cox(tcga_expr, tcga_fac, FALSE, cl); surv_cgga = run_parallel_cox(cgga_expr, cgga_fac, FALSE, cl); surv_glass = run_parallel_cox(glass_expr, glass_fac, TRUE, cl)
  dataset_results_by_subtype[[sub]] = list(tcga = surv_tcga, cgga = surv_cgga, glass = surv_glass); gc()
}

meta_results = list()
for (sub in subtypes) {
  surv_tcga = dataset_results_by_subtype[[sub]]$tcga
  surv_cgga = dataset_results_by_subtype[[sub]]$cgga
  surv_glass= dataset_results_by_subtype[[sub]]$glass
  meta_res_df = lapply(surv_tcga$Ensembl_Gene_ID, function(gene) {
    hr = c(surv_tcga[gene, "Coef"], surv_cgga[gene, "Coef"], surv_glass[gene, "Coef"])
    up = c(surv_tcga[gene, "Up95CI"], surv_cgga[gene, "Up95CI"], surv_glass[gene, "Up95CI"])
    lo = c(surv_tcga[gene, "Low95CI"], surv_cgga[gene, "Low95CI"], surv_glass[gene, "Low95CI"])
    if (any(is.na(hr)) || any(hr <= 0)) {
      return(data.frame(Ensembl_Gene_ID = gene, HR = NA, SE = NA, zval = NA, pval = NA, I2 = NA))
    }
    yi = log(hr)
    vi = ((log(up) - log(lo)) / (2 * 1.96))^2
    tryCatch({
      m = rma(yi = yi, vi = vi, method = "REML")
      data.frame(Ensembl_Gene_ID = gene, HR = exp(m$beta[1,1]), SE = m$se, zval = m$zval, pval = m$pval, I2 = m$I2)
    }, error = function(e) {
      return(data.frame(Ensembl_Gene_ID = gene, HR = NA, SE = NA, zval = NA, pval = NA, I2 = NA))
    })
  }) %>% bind_rows()
  meta_results[[sub]] = meta_res_df
}

figs5d=ggplot(melt(round(cor(na.omit(data.frame(meta_results[[1]]$HR, meta_results[[2]]$HR, meta_results[[3]]$HR, meta_results[[4]]$HR)),method = "spearman"), 2)), aes(Var2, Var1, fill = value)) + geom_tile(color = "white") + labs(x = "Hazard Ratio (GBM Subtype)", y = "Hazard Ratio (GBM Subtype)") + scale_fill_gradient2(low = "cadetblue2", high = "orangered2", mid = "white", midpoint = 0, limit = c(-1, 1), space = "Lab", name = "Spearman\nCorrelation") + scale_y_discrete(labels = c("All", "CLS", "MES", "PN")) + scale_x_discrete(labels = c("All", "CLS", "MES", "PN")) + theme_minimal() + coord_fixed() + geom_text(aes(Var2, Var1, label = value), color = "black", size = 2) + theme(panel.grid.major = element_blank(), panel.border = element_blank(), panel.background = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5, lineheight = 1), legend.position = "right", legend.justification = "left", legend.key.width = unit(0.75, "lines"), legend.key.height = unit(0.75, "lines"), text = element_text(size = 6), legend.margin = margin(c(0, 0, 0, 0)))

cox_z_filter = function(y, x, nfilter, cov_df) {
  sample_ids = rownames(x)
  cov_sub = cov_df[sample_ids, , drop = FALSE]
  time_vec = cov_sub$OS_Time
  status_vec = cov_sub$OS
  gene_vars = apply(x, 2, var, na.rm = TRUE)
  keep_cols = which(!is.na(gene_vars) & is.finite(gene_vars) & gene_vars > quantile(gene_vars)[[2]])
  z_scores = rep(0, ncol(x))
  z_scores[keep_cols] = vapply(keep_cols, function(j) {
    dat = data.frame( time = time_vec, status = status_vec, gene = as.numeric(x[, j]), stringsAsFactors = FALSE )
    dat$Sex = cov_sub$Sex
    dat$Scaled_Diagnosis_Age = cov_sub$Scaled_Diagnosis_Age
    form = Surv(time, status) ~ gene + Sex + Scaled_Diagnosis_Age
    fit = tryCatch(coxph(form, data = dat, robust = TRUE), error = function(e) NULL)
    if (is.null(fit)) return(0)
    sm = summary(fit)$coefficients
    z_col = grep("^z", colnames(sm), value = TRUE)[1]
    z_val = sm["gene", z_col]
    if (is.na(z_val) || !is.finite(z_val)) 0 else abs(as.numeric(z_val))
  }, numeric(1))
  top_idx = order(z_scores, decreasing = TRUE)[seq_len(min(nfilter, length(keep_cols)))]
  pos_idx = top_idx[z_scores[top_idx] > 0]
  if (length(pos_idx) >= 2) {
    return(sort(pos_idx))
  }
  fallback_n = min(max(2, nfilter), ncol(x))
  sort(order(gene_vars, decreasing = TRUE)[seq_len(fallback_n)])
}

surv_glmnet_results = list()
subtypes = c("All", "CLS", "MES", "PN")
for (sub in subtypes) {
  if (sub == "All") {
    fac_sub = sub_factors_gbmlgg_tcga
  } else {
    fac_sub = sub_factors_gbmlgg_tcga[which(sub_factors_gbmlgg_tcga$Consensus_GBM_Subtype == sub), , drop = FALSE]
  }
  common_samples = intersect(colnames(cve_gene_gbmlgg_tcga), rownames(fac_sub))
  fac_sub = fac_sub[common_samples, , drop = FALSE]
  x_sub = as.matrix(t(cve_gene_gbmlgg_tcga[, common_samples, drop = FALSE]))
  y_sub = Surv(time = fac_sub$OS_Time, event = fac_sub$OS)
  cvfit_surv_lasso = nestcv.glmnet(y = y_sub, x = x_sub, family = "cox", cv.cores = 10, alphaSet = 1, n_outer_folds = 5, n_inner_folds = 5, finalCV = T, filterFUN = cox_z_filter, filter_options = list(nfilter = 15, cov_df = fac_sub), verbose = T)
  surv_glmnet_results[[sub]] = cvfit_surv_lasso
}

saveRDS(surv_glmnet_results,"Pub_CMP/GBM_Subtype_Survival_Models.rds")


extract_glmnet_cox_sig = function(fit, top_n) {
  cf = tryCatch(coef(fit$final_fit, s = "lambda.min"), error = function(e) NULL)
  beta_mat = as.matrix(cf)
  if (is.null(beta_mat) && !is.null(fit$outer_result)) {
    fold_coefs = lapply(fit$outer_result, function(res) {
      m = res$model
      if (is.null(m)) return(NULL)
      c_vec = tryCatch(as.numeric(coef(m, s = "lambda.min")), error = function(e) NULL)
      if (is.null(c_vec)) return(NULL)
      names(c_vec) = rownames(coef(m, s = "lambda.min"))
      c_vec
    })
    fold_coefs = Filter(Negate(is.null), fold_coefs)
    if (length(fold_coefs) > 0) {
      all_genes = unique(unlist(lapply(fold_coefs, names)))
      mat_f = sapply(fold_coefs, function(v) {
        out = rep(0, length(all_genes))
        names(out) = all_genes
        out[names(v)] = v
        out
      })
      beta_mat = matrix(rowMeans(mat_f, na.rm = TRUE), ncol = 1, dimnames = list(all_genes, "coef"))
    }
  }
  df = data.frame( Ensembl_Gene_ID = rownames(beta_mat), Coefficient = as.numeric(beta_mat[, 1]))
  df = df[df$Coefficient != 0 & !is.na(df$Coefficient), , drop = FALSE]
  df = df[order(-abs(df$Coefficient)), , drop = FALSE]
  head(df, top_n)
}

surv_signature_all = extract_glmnet_cox_sig(surv_glmnet_results[["All"]], top_n = 5)
surv_signature_cls = extract_glmnet_cox_sig(surv_glmnet_results[["CLS"]], top_n = 5)
surv_signature_mes = extract_glmnet_cox_sig(surv_glmnet_results[["MES"]], top_n = 5)
surv_signature_pn  = extract_glmnet_cox_sig(surv_glmnet_results[["PN"]],  top_n = 5)

sig_list_tagged = list( transform(surv_signature_all, Signature = "All"), transform(surv_signature_cls, Signature = "CLS"), transform(surv_signature_mes, Signature = "MES"), transform(surv_signature_pn,  Signature = "PN") )
sig_list_tagged = Filter(function(d) nrow(d) > 0, sig_list_tagged)

if (length(sig_list_tagged) > 0) {
  surv_sig_raw = bind_rows(sig_list_tagged)
  surv_sig = merge(surv_sig_raw, gene_labels, by = "Ensembl_Gene_ID", all.x = TRUE)
  surv_sig = surv_sig[, c("Signature", "Ensembl_Gene_ID", intersect(c("HGNC_Symbol", "HGNC Symbol", "hgnc_symbol"), colnames(surv_sig))[1], intersect(c("Entrez_Gene_ID", "Entrez Gene ID", "entrez_id"), colnames(surv_sig))[1], "Coefficient")]
  colnames(surv_sig) = c("Signature Group", "Ensembl Gene ID", "HGNC Symbol", "Entrez Gene ID", "Coefficient")
  surv_sig$Coefficient = signif(surv_sig$Coefficient, 3)
  dir.create("Pub_CMP", showWarnings = FALSE, recursive = TRUE)
  write.csv(surv_sig[order(surv_sig$`Signature Group`), ], "Pub_CMP/GBM_Survival_Coefficients.csv", row.names = FALSE)
}

compute_risk_score = function(mat, sig_df) {
  common_genes = intersect(sig_df$Ensembl_Gene_ID, rownames(mat))
  coef_df = sig_df[match(common_genes, sig_df$Ensembl_Gene_ID), , drop = FALSE]
  as.vector(colSums(sweep(mat[coef_df$Ensembl_Gene_ID, , drop = FALSE], 1, coef_df$Coefficient, FUN = "*"), na.rm = TRUE))
}

process_cohort_survcut = function(factors_df, expr_mat, sig_name, sig, time_col = "OS", event_col = "OS") {
  get_cut = function(scores, sub_df) {
    d = data.frame(time = sub_df[[time_col]], status = sub_df[[event_col]], rs = scores)
    d = d[complete.cases(d), , drop = FALSE]
    cp = tryCatch(survminer::surv_cutpoint(d, time = "time", event = "status", variables = "rs", minprop = 0.25), error = function(e) NULL)
    ifelse(scores > cp$cutpoint$cutpoint, "High-Risk", "Low-Risk")
  }
  if (sig_name == "All") {
    rs = compute_risk_score(expr_mat, sig)
    return(list(rs = rs, rg = get_cut(rs, factors_df)))
  }
  rs = rep(NA_real_, nrow(factors_df))
  rg = rep(NA_character_, nrow(factors_df))
  idx = which(factors_df$Consensus_GBM_Subtype == sig_name)
  if (length(idx) > 0) {
    sub_rs = compute_risk_score(expr_mat[, idx, drop = FALSE], sig)
    rs[idx] = sub_rs
    rg[idx] = get_cut(sub_rs, factors_df[idx, , drop = FALSE])
  }
  list(rs = rs, rg = rg)
}

signatures = list(All = surv_signature_all, CLS = surv_signature_cls, MES = surv_signature_mes, PN = surv_signature_pn)
for (sig_name in names(signatures)) {
  sig = signatures[[sig_name]]
  rs_col = if (sig_name == "All") "Risk_Score" else paste0("Risk_Score_", sig_name)
  rg_col = if (sig_name == "All") "Risk_Group" else paste0("Risk_Group_", sig_name)
  for (pair in list(
    list("sub_factors_gbmlgg_tcga", "cve_gene_gbmlgg_tcga_subset", "OS_Time", "OS"),
    list("sub_factors_gbmlgg_cgga", "cve_gene_gbmlgg_cgga_subset", "OS_Time", "OS"),
    list("sub_factors_gbmlgg_glass", "cve_gene_gbmlgg_glass_subset", "OS_Time_Months", "OS")
  )) {
    df = get(pair[[1]])
    mat = get(pair[[2]])
    res = process_cohort_survcut(df, mat, sig_name, sig, time_col = pair[[3]], event_col = pair[[4]])
    df[[rs_col]] = res$rs
    df[[rg_col]] = res$rg
    assign(pair[[1]], df)
  }
}

sub_factors_gbmlgg = rbind( data.frame(Dataset = "TCGA", sub_factors_gbmlgg_tcga[, c("OS_Time", "OS", "Risk_Group", "Risk_Score", "Risk_Group_CLS", "Risk_Score_CLS", "Risk_Group_MES", "Risk_Score_MES", "Risk_Group_PN", "Risk_Score_PN", "Consensus_GBM_Subtype", "Diagnosis_Age", "Sex")]), data.frame(Dataset = "CGGA", sub_factors_gbmlgg_cgga[, c("OS_Time", "OS", "Risk_Group", "Risk_Score", "Risk_Group_CLS", "Risk_Score_CLS", "Risk_Group_MES", "Risk_Score_MES", "Risk_Group_PN", "Risk_Score_PN", "Consensus_GBM_Subtype", "Diagnosis_Age", "Sex")]), data.frame(Dataset = "GLASS", OS_Time = 30.417 * sub_factors_gbmlgg_glass[, c("OS_Time_Months")], sub_factors_gbmlgg_glass[, c("OS", "Risk_Group", "Risk_Score", "Risk_Group_CLS", "Risk_Score_CLS", "Risk_Group_MES", "Risk_Score_MES", "Risk_Group_PN", "Risk_Score_PN", "Consensus_GBM_Subtype", "Diagnosis_Age", "Sex")]) )
sub_factors_gbmlgg$Risk_Group = factor(sub_factors_gbmlgg$Risk_Group, levels = c("Low-Risk", "High-Risk"))
sub_factors_gbmlgg$Risk_Group_CLS = factor(sub_factors_gbmlgg$Risk_Group_CLS, levels = c("Low-Risk", "High-Risk"))
sub_factors_gbmlgg$Risk_Group_MES = factor(sub_factors_gbmlgg$Risk_Group_MES, levels = c("Low-Risk", "High-Risk"))
sub_factors_gbmlgg$Risk_Group_PN = factor(sub_factors_gbmlgg$Risk_Group_PN, levels = c("Low-Risk", "High-Risk"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group, data = sub_factors_gbmlgg)
fig5b = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (All)")

df_plot = sub_factors_gbmlgg
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5e=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.8), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(nrow = 3, ncol = 2, byrow = TRUE), linetype = guide_legend(nrow = 3, ncol = 2, byrow = TRUE)) + xlab("Time (Months)") + ylab("Probability of Survival (All)"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group_CLS, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype=="CLS",])
fig5c = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (CLS)")

temp = data.frame(rbind(data.frame(GBM_Subtype = table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group == "High-Risk", "Consensus_GBM_Subtype"]), Risk_Group = "High-Risk"), data.frame(GBM_Subtype = table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group == "Low-Risk", "Consensus_GBM_Subtype"]), Risk_Group = "Low-Risk")))
colnames(temp) = c("GBM_Subtype", "value", "Risk_Group")
temp$value = as.numeric(temp$value)
temp$Risk_Group = factor(temp$Risk_Group, levels = c("Low-Risk", "High-Risk"))
figs5f = ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Risk_Group, fill = GBM_Subtype)) + scale_fill_manual(values = c(CLS = "indianred3", MES = "seagreen3", PN = "dodgerblue3")) + ylab("Fraction of Samples") + labs(fill = "GBM\nSubtype") + xlab("Risk Group") + scale_y_continuous(breaks = scales::pretty_breaks(n = 10)) + theme_classic() + theme(text = element_text(size = 6),legend.position = "right",legend.justification = "left") + scale_x_productlist(name = "Risk Group")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))

df_plot = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype == "CLS", ]
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group_CLS, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5g=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.8), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(nrow = 3, ncol = 2, byrow = TRUE), linetype = guide_legend(nrow = 3, ncol = 2, byrow = TRUE)) + xlab("Time (Months)") + ylab("Probability of Survival (CLS)"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group_MES, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype=="MES",])
fig5d = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (MES)")

df_plot = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype == "MES", ]
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group_MES, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5h=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.8), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(nrow = 3, ncol = 2, byrow = TRUE), linetype = guide_legend(nrow = 3, ncol = 2, byrow = TRUE)) + xlab("Time (Months)") + ylab("Probability of Survival (MES)"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group_PN, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype=="PN",])
fig5e = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (PN)")

df_plot = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype == "PN", ]
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group_PN, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5i=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.8), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(nrow = 3, ncol = 2, byrow = TRUE), linetype = guide_legend(nrow = 3, ncol = 2, byrow = TRUE)) + xlab("Time (Months)") + ylab("Probability of Survival (PN)"))

fit2_all = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg))
fit2_cls = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group_CLS + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype=="CLS",]))
fit2_mes = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group_MES + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype=="MES",]))
fit2_pn = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group_PN + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg[sub_factors_gbmlgg$Consensus_GBM_Subtype=="PN",]))
df = data.frame(Model = c("All", "CLS", "MES", "PN"), Risk_Group = rep("High-Risk", 4), HR = c(fit2_all$coefficients[1, 2], fit2_cls$coefficients[1, 2], fit2_mes$coefficients[1, 2], fit2_pn$coefficients[1, 2]), lower_CI = c(fit2_all$conf.int[1, 3], fit2_cls$conf.int[1, 3], fit2_mes$conf.int[1, 3], fit2_pn$conf.int[1, 3]), upper_CI = c(fit2_all$conf.int[1, 4], fit2_cls$conf.int[1, 4], fit2_mes$conf.int[1, 4], fit2_pn$conf.int[1, 4]), pval = c(fit2_all$coefficients[1, 5], fit2_cls$coefficients[1, 5], fit2_mes$coefficients[1, 5], fit2_pn$coefficients[1, 5]))
ref_row = data.frame(Model = c("All", "CLS", "MES", "PN"), Risk_Group = "Low-Risk", HR = 1, lower_CI = 1, upper_CI = 1, pval = NA)
df_all = rbind(ref_row, df)
df_all$Model = factor(df_all$Model, levels = c("All", "CLS", "MES", "PN"))
df_all$Risk_Group = factor(df_all$Risk_Group, levels = c("Low-Risk", "High-Risk"))
df_all = df_all[order(df_all$Model, df_all$Risk_Group), ]
df_all$Label = ifelse(df_all$Risk_Group == "Low-Risk", paste0(df_all$Model, " - Low-Risk"), paste0(df_all$Model, " - High-Risk\nHR=", round(df_all$HR, 2), " [", round(df_all$lower_CI, 2), "-", round(df_all$upper_CI, 2), "]"))
df_all$Label = factor(df_all$Label, levels = rev(df_all$Label))
fig5f = ggplot(df_all, aes(x = Label, y = HR, ymin = lower_CI, ymax = upper_CI)) + geom_pointrange(size = 0.5) + geom_hline(yintercept = 1, linetype = "dashed", color = "red") + coord_flip() + scale_y_log10(breaks = c(1,1.5,2,2.5,3,3.5,4,4.5,5)) + labs(x = "Comparison Group", y = "Hazard Ratio (95% CI)") + theme_classic() + theme(panel.grid.minor = element_blank(), axis.text.y = element_text(hjust = 1), text = element_text(size = 6))

run_deg_enrich_pipeline = function(cohort_prefix, factors_df, cts_matrix, risk_col, subtype_col = NULL, target_subtype = NULL, batch_var) {
  sub_factors = factors_df[!is.na(factors_df$Diagnosis_Age) & !is.na(factors_df$Sex), ]
  if (!is.null(subtype_col) && !is.null(target_subtype)) { 
    sub_factors = sub_factors[sub_factors[[subtype_col]] == target_subtype, ] 
  }
  sub_factors$Scaled_Diagnosis_Age = scale(sub_factors$Diagnosis_Age)
  sub_cts = cts_matrix[, colnames(cts_matrix) %in% rownames(sub_factors), drop = FALSE]
  sub_factors = sub_factors[rownames(sub_factors) %in% colnames(sub_cts), ]
  risk_vals = sapply(sub_factors[, risk_col], switch, "High-Risk" = "High", "Low-Risk" = "Low")
  if (is.list(risk_vals)) risk_vals = sapply(risk_vals, function(x) if (is.null(x)) NA else x)
  sub_factors[, risk_col] = risk_vals
  sub_factors = sub_factors[!is.na(sub_factors[, risk_col]), ]
  sub_cts = sub_cts[, colnames(sub_cts) %in% rownames(sub_factors), drop = FALSE]
  grp_tab = table(sub_factors[, risk_col])
  if (!all(c("High", "Low") %in% names(grp_tab)) || any(grp_tab < 10)) return(NULL)
  dge = DGEList(sub_cts)
  dge = calcNormFactors(dge)
  design_formula = as.formula(paste0("~0 + ", risk_col, " + ", batch_var, " + Sex + Scaled_Diagnosis_Age"))
  contrast_str = paste0("`", risk_col, "High` - `", risk_col, "Low`")
  L = makeContrastsDream(design_formula, sub_factors, contrasts = c(HvL = contrast_str))
  vDream = voomWithDreamWeights(dge, design_formula, sub_factors, BPPARAM = SnowParam(workers = 10, exportglobals = FALSE), plot = FALSE)
  mmfit = dream(vDream, design_formula, sub_factors, L, BPPARAM = SnowParam(workers = 10, exportglobals = FALSE))
  efit = eBayes(mmfit)
  res = data.frame(topTable(efit, coef = "HvL", sort.by = "none", n = Inf, lfc = 0))
  colnames(res) = c("log2FC", "log2Expression", "t_Statistic", "pval", "padj", "logOdds_B")
  return(res)
}

run_rma_dge = function(gene, dfs) {
  yi = sapply(dfs, function(df) df[gene, "log2FC"])
  se = sapply(dfs, function(df) df[gene, "log2FC"] / df[gene, "t_Statistic"])
  vi = se^2
  valid = !is.na(yi) & !is.na(vi) & vi > 0
  yi = yi[valid]; vi = vi[valid]
  if (length(yi) == 0) return(data.frame(Ensembl_Gene_ID = gene, log2FC = NA, SE = NA, zval = NA, pval = NA, I2 = NA))
  if (length(yi) == 1) {
    zval = yi[1] / sqrt(vi[1])
    return(data.frame(Ensembl_Gene_ID = gene, log2FC = yi[1], SE = sqrt(vi[1]), zval = zval, pval = 2 * pnorm(-abs(zval)), I2 = NA))
  }
  res = tryCatch({
    m = rma(yi = yi, vi = vi, method = "REML")
    data.frame(Ensembl_Gene_ID = gene, log2FC = m$beta[1,1], SE = m$se, zval = m$zval, pval = m$pval, I2 = m$I2)
  }, error = function(e) return(data.frame(Ensembl_Gene_ID = gene, log2FC = NA, SE = NA, zval = NA, pval = NA, I2 = NA)))
  return(res)
}

run_meta_subtype = function(dfs) {
  dfs = Filter(Negate(is.null), dfs)
  genes = rownames(dfs[[1]])
  out = lapply(genes, run_rma_dge, dfs = dfs) %>% bind_rows()
  out$padj = p.adjust(out$pval, method = "BH")
  return(out)
}

signatures = c("All", "CLS", "MES", "PN")
results_list = list()
for (sig in signatures) {
  r_col = if (sig == "All") "Risk_Group" else paste0("Risk_Group_", sig)
  sub_col = if (sig != "All") "Consensus_GBM_Subtype" else NULL
  t_sub = if (sig != "All") sig else NULL
  res_tcga = run_deg_enrich_pipeline("tcga", sub_factors_gbmlgg_tcga, cts_gene_gbmlgg_tcga, risk_col = r_col, subtype_col = sub_col, target_subtype = t_sub, batch_var = "Read_Length")
  res_cgga = run_deg_enrich_pipeline("cgga", sub_factors_gbmlgg_cgga, cts_gene_gbmlgg_cgga, risk_col = r_col, subtype_col = sub_col, target_subtype = t_sub, batch_var = "CGGA_Dataset_Detailed")
  res_glass = run_deg_enrich_pipeline("glass", sub_factors_gbmlgg_glass, cts_gene_gbmlgg_glass, risk_col = r_col, subtype_col = sub_col, target_subtype = t_sub, batch_var = "Tissue_Source_Site_Detailed")
  meta_res = run_meta_subtype(list(res_tcga, res_cgga, res_glass))
  meta_sig_genes = meta_res$Ensembl_Gene_ID[meta_res$padj < 0.05]
  enrich_up = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% meta_sig_genes & gene_labels$Ensembl_Gene_ID %in% meta_res$Ensembl_Gene_ID[meta_res$log2FC > 0], ]$HGNC_Symbol, dbs)
  gc()
  enrich_down = enrichr(gene = gene_labels[gene_labels$Ensembl_Gene_ID %in% meta_sig_genes & gene_labels$Ensembl_Gene_ID %in% meta_res$Ensembl_Gene_ID[meta_res$log2FC < 0], ]$HGNC_Symbol, dbs)
  gc()
  enrich_combined = rbind(data.frame(head(enrich_up[[1]][order(enrich_up[[1]]$P.value), ], 7), Sign = "High-Risk"), data.frame(head(enrich_down[[1]][order(enrich_down[[1]]$P.value), ], 7), Sign = "Low-Risk"))
  enrich_combined$Term = sub('(.*)\\s\\(.*', '\\1', enrich_combined$Term)
  enrich_combined$Adjusted.P.value = signif(enrich_combined$Adjusted.P.value, 2)
  enrich_combined$P.value = signif(log10(enrich_combined$Adjusted.P.value), 2)
  enrich_combined$Term = str_wrap(enrich_combined$Term, width = 40)
  enrich_combined$Sign=factor(enrich_combined$Sign,levels = c("Low-Risk","High-Risk"))
  results_list[[sig]] = enrich_combined
}

fig5g=plotEnrich(results_list[[1]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="darkgrey",low="black",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))
fig5h=plotEnrich(results_list[[2]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="indianred4",low="indianred1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))
fig5i=plotEnrich(results_list[[3]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="seagreen4",low="seagreen1",labels = scales::label_number(accuracy = 0.1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))
fig5j=plotEnrich(results_list[[4]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="dodgerblue4",low="dodgerblue1",labels = scales::label_number(accuracy = 0.1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))

#########################################################################
#####Assemble Plots#####
#########################################################################
plot1_1=plot_grid(fig1a, labels = c('A'), label_size = 10, rel_widths = c(1),ncol = 1)
plot1_2=plot_grid(fig1b, fig1c, labels = c('B', 'C'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot1_3=plot_grid(fig1d, fig1e, labels = c('D', 'E'), label_size = 10, rel_widths = c(1, 1),ncol = 2)

pdf("Pub_CMP/Fig1.pdf",height=8,width=6.5)
plot_grid("",plot1_1,plot1_2,plot1_3, ncol = 1,rel_heights=c(0.1*4/6*7/9,1.5,1,1))
dev.off()

plots1_1=plot_grid(figs1a, figs1b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots1_2=plot_grid(figs1c, figs1d, labels = c('C', 'D'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots1_3=plot_grid(figs1e, figs1f, figs1g, labels = c('E', 'F', 'G'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig1.pdf",height=7,width=6.5)
plot_grid("",plots1_1,plots1_2,plots1_3, ncol = 1,rel_heights=c(0.1,1.25,0.8,1))
dev.off()


plot2_1=plot_grid(fig2a, fig2b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot2_2=plot_grid(fig2c, fig2d, labels = c('C', 'D'), label_size = 10, rel_widths = c(1, 1),ncol = 2)

pdf("Pub_CMP/Fig2.pdf",height=6,width=6.5)
plot_grid("",plot2_1, plot2_2, ncol = 1,rel_heights=c(0.1*4/6,1,1))
dev.off()

plots2_1=plot_grid(figs2a, figs2b, figs2c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig2.pdf",height=3,width=6.5)
plot_grid(1,plots2_1, ncol = 1,rel_heights=c(0.1,1))
dev.off()


plot3_1=plot_grid(fig3a, fig3b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot3_2=plot_grid(fig3c, fig3d, labels = c('C', 'D'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot3_3=plot_grid(fig3e, fig3f, labels = c('E', 'F'), label_size = 10, rel_widths = c(1, 1),ncol = 2)

pdf("Pub_CMP/Fig3.pdf",height=9,width=6.5)
plot_grid("",plot3_1, plot3_2,plot3_3, ncol = 1,rel_heights=c(0.1,1,1,1))
dev.off()

plots3_1=plot_grid(figs3a, figs3b, figs3c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plots3_2=plot_grid(figs3d, figs3e, figs3f, labels = c('D', 'E', 'F'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig3.pdf",height=4.5,width=6.5)
plot_grid("",plots3_1,plots3_2, ncol = 1,rel_heights=c(0.1,1,1))
dev.off()


plot4_1=plot_grid(fig4a_1, fig4b_1, fig4c_1, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plot4_2=plot_grid(fig4a_2, fig4b_2, fig4c_2, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plot4_3=plot_grid(fig4a_3, fig4b_3, fig4c_3, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plot4_4=plot_grid(fig4a_4, fig4b_4, fig4c_4, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plot4_5=plot_grid(fig4a_5, fig4b_5, fig4c_5, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/Fig4.pdf",height=9,width=6.5)
plot_grid("",plot4_1,plot4_2,plot4_3,plot4_4,plot4_5, ncol = 1,rel_heights=c(0.1,1,1,1,1,1))
dev.off()

plots4_1=plot_grid(figs4a_1, figs4b_1, figs4c_1, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plots4_2=plot_grid(figs4a_2, figs4b_2, figs4c_2, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plots4_3=plot_grid(figs4a_3, figs4b_3, figs4c_3, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plots4_4=plot_grid(figs4a_4, figs4b_4, figs4c_4, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plots4_5=plot_grid(figs4a_5, figs4b_5, figs4c_5, labels = c('', '', ''), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig4.pdf",height=9,width=6.5)
plot_grid("",plots4_1,plots4_2,plots4_3,plots4_4,plots4_5, ncol = 1,rel_heights=c(0.1,1,1,1,1,1))
dev.off()


plot5_1=plot_grid(fig5a, fig5b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot5_2=plot_grid(fig5c, fig5d, labels = c('C', 'D'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot5_3=plot_grid(fig5e, fig5f, labels = c('E', 'F'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot5_4=plot_grid(fig5g, fig5h, labels = c('G', 'H'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plot5_5=plot_grid(fig5i, fig5j, labels = c('I', 'J'), label_size = 10, rel_widths = c(1, 1),ncol = 2)

pdf("Pub_CMP/Fig5.pdf",height=13,width=6.5)
plot_grid("",plot5_1,plot5_2,plot5_3,plot5_4,plot5_5, ncol = 1,rel_heights=c(0.1,1,1,1,1.5,1.5))
dev.off()

plots5_1=plot_grid(figs5a, figs5b, figs5c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plots5_2=plot_grid(figs5d, figs5e, labels = c('D', 'E'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots5_3=plot_grid(figs5f, figs5g, labels = c('F', 'G'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots5_4=plot_grid(figs5h, figs5i, labels = c('H', 'I'), label_size = 10, rel_widths = c(1,1),ncol = 2)

pdf("Pub_CMP/SupFig5.pdf",height=10,width=6.5)
plot_grid("",plots5_1,plots5_2,plots5_3,plots5_4, ncol = 1,rel_heights=c(0.1,0.75,1,1,1))
dev.off()


tab_1=read.csv("Pub_CMP/GBM_Survival_Coefficients.csv",check.names=F)

wb = createWorkbook()
addWorksheet(wb, "Table 1")

writeData(wb, "Table 1", tab_1, startRow = 1, startCol = 1)

saveWorkbook(wb, file = "Pub_CMP/Tables.xlsx", overwrite = TRUE)


tabs_1=read.csv("Pub_CMP/TCGA_Glioblastoma_Clinical_Info.csv")
tabs_1[is.na(tabs_1)]="N/A"
tabs_2=read.csv("Pub_CMP/CGGA_Glioblastoma_Clinical_Info.csv")
tabs_2[is.na(tabs_2)]="N/A"
tabs_3=read.csv("Pub_CMP/GLASS_Glioblastoma_Clinical_Info.csv")
tabs_3[is.na(tabs_3)]="N/A"
tabs_4=read.csv("Pub_CMP/Glioblastoma_Subtype_Info.csv")
tabs_5=read.csv("Pub_CMP/Glioblastoma_Entropy_Scores.csv")
tabs_6=read.csv("Pub_CMP/GBM_Subtype_Coefficients.csv")

wb = createWorkbook()
addWorksheet(wb, "Supplemental Table 1")
addWorksheet(wb, "Supplemental Table 2")
addWorksheet(wb, "Supplemental Table 3")
addWorksheet(wb, "Supplemental Table 4")
addWorksheet(wb, "Supplemental Table 5")
addWorksheet(wb, "Supplemental Table 6")

writeData(wb, "Supplemental Table 1", tabs_1, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 2", tabs_2, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 3", tabs_3, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 4", tabs_4, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 5", tabs_5, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 6", tabs_6, startRow = 1, startCol = 1)

saveWorkbook(wb, file = "Pub_CMP/Supplemental_Tables.xlsx", overwrite = TRUE)

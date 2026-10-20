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
library(ggplot2)
library(ggrepel)
library(ggsankey)
library(ggmosaic)
library(ggnewscale)
library(ggupset)
library(gplots)
library(GSVA)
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
library(stringr)
library(STRINGdb)
library(survival)
library(survminer)
library(tidyr)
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

gsva_scores=rbind(gsva_scores_tcga,gsva_scores_cgga,gsva_scores_glass)
colnames(gsva_scores)=paste0("GSVA_",colnames(gsva_scores))
labels_gsva=sapply(apply(t(gsva_scores), MARGIN = 2, which.max), switch, "1" = "CLS", "2" = "MES", "3" = "PN", USE.NAMES = F)

gsea_scores=rbind(gsea_scores_tcga,gsea_scores_cgga,gsea_scores_glass)
colnames(gsea_scores)=paste0("ssGSEA_",colnames(gsea_scores))

write.csv(data.frame(Sample_ID=rownames(gsva_scores),gsva_scores,Top_Enriched_GBM_Subtype=labels_gsva),"Pub_CMP/Glioblastoma_Subtype_Info.csv",row.names = F)

factors_gbmlgg_tcga=cbind(factors_gbmlgg_tcga,data.frame(gsva_scores,gsea_scores,Top_Enriched_GBM_Subtype=labels_gsva)[rownames(gsva_scores) %in% rownames(factors_gbmlgg_tcga),])
factors_gbmlgg_cgga=cbind(factors_gbmlgg_cgga,data.frame(gsva_scores,gsea_scores,Top_Enriched_GBM_Subtype=labels_gsva)[rownames(gsva_scores) %in% rownames(factors_gbmlgg_cgga),])
factors_gbmlgg_glass=cbind(factors_gbmlgg_glass,data.frame(gsva_scores,gsea_scores,Top_Enriched_GBM_Subtype=labels_gsva)[rownames(gsva_scores) %in% rownames(factors_gbmlgg_glass),])

column_ha = HeatmapAnnotation(
  `GBM\nSubtype`=cbind(`GSVA`=as.character(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype),
                           `Zakharova et al.`=as.character(factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype),
                           `Song et al.`=as.character(factors_gbmlgg_tcga$Song_2024_GBM_Subtype),
                           `Wang et al.`=as.character(factors_gbmlgg_tcga$Wang_2017_GBM_Subtype)),
  col = list(`GBM\nSubtype` = c(CLS="indianred3", MES="seagreen3", PN="dodgerblue3", `N/A`="white", NEU="orange")),
  annotation_legend_param = list(`GBM\nSubtype` = list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 5))),
  annotation_name_gp = gpar(fontsize = 6))
temp=gsva_scores[rownames(gsva_scores) %in% rownames(factors_gbmlgg_tcga),c(1:3)]
colnames(temp)=c("CLS","MES","PN")
fig1a=ggplotify::as.grob(Heatmap(t(temp),show_column_names=F,top_annotation=packLegend(column_ha),name="GSVA\nEnrichment\nScore",heatmap_legend_param = list(title_gp = gpar(fontsize = 6),labels_gp = gpar(fontsize = 5)), row_names_gp = gpar(fontsize = 6)))

figs1a=ggplot(melt(round(cor(cbind(gsva_scores, gsea_scores)[, order(c(seq_along(gsva_scores), seq_along(gsea_scores)))],method = "spearman"),2)), aes(Var2, Var1, fill = value))+geom_tile(color = "white")+labs(x ="Enrichment Score", y = "Enrichment Score")+scale_fill_gradient2(low = "cadetblue2", high = "orangered2", mid = "white", midpoint = 0, limit = c(-1,1), space = "Lab", name="Spearman\nCorrelation") + scale_y_discrete(labels=c("CLS (GSVA)","CLS (ssGSEA)","MES (GSVA)","MES (ssGSEA)","PN (GSVA)","PN (ssGSEA)")) + scale_x_discrete(labels=c("CLS (GSVA)","CLS (ssGSEA)","MES (GSVA)","MES (ssGSEA)","PN (GSVA)","PN (ssGSEA)"))+theme_minimal()+ coord_fixed() + geom_text(aes(Var2, Var1, label = value), color = "black", size = 2) + theme(panel.grid.major = element_blank(), panel.border = element_blank(), panel.background = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), legend.position = "right",legend.justification = "left", legend.key.width = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),text = element_text(size = 6),legend.margin=margin(c(0,0,0,0)))

figs1b=rbind(factors_gbmlgg_tcga[,c("GSVA_CLS","GSVA_MES","GSVA_PN")], factors_gbmlgg_cgga[,c("GSVA_CLS","GSVA_MES","GSVA_PN")], factors_gbmlgg_glass[,c("GSVA_CLS","GSVA_MES","GSVA_PN")]) %>% tidyr::pivot_longer(cols = everything(), names_to = "Subtype", values_to = "Score") %>% dplyr::mutate(Subtype = gsub("^GSVA_", "", Subtype)) %>% ggplot(aes(x = Score, fill = Subtype, color = Subtype)) + geom_density(alpha = 0.4) + scale_fill_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + scale_color_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + theme_classic() + theme(text = element_text(size = 6)) + labs(x = "GSVA Score", y = "Density")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))
figs1c=rbind(factors_gbmlgg_tcga[,c("ssGSEA_CLS","ssGSEA_MES","ssGSEA_PN")], factors_gbmlgg_cgga[,c("ssGSEA_CLS","ssGSEA_MES","ssGSEA_PN")], factors_gbmlgg_glass[,c("ssGSEA_CLS","ssGSEA_MES","ssGSEA_PN")]) %>% tidyr::pivot_longer(cols = everything(), names_to = "Subtype", values_to = "Score") %>% dplyr::mutate(Subtype = gsub("^ssGSEA_", "", Subtype)) %>% ggplot(aes(x = Score, fill = Subtype, color = Subtype)) + geom_density(alpha = 0.4) + scale_fill_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + scale_color_manual(values = c("CLS" = "indianred3", "MES" = "seagreen3", "PN" = "dodgerblue3")) + theme_classic() + theme(text = element_text(size = 6)) + labs(x = "ssGSEA Score", y = "Density")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))


df_concordance = factors_gbmlgg_tcga[, c("Top_Enriched_GBM_Subtype", "Zakharova_2022_GBM_Subtype", "Song_2024_GBM_Subtype", "Wang_2017_GBM_Subtype")]
colnames(df_concordance) = c("GSVA", "Zakharova et al.", "Song et al.", "Wang et al.")
methods = colnames(df_concordance)
kappa_matrix = matrix(1, nrow = length(methods), ncol = length(methods), dimnames = list(methods, methods))

for(i in 1:(length(methods)-1)) {
  for(j in (i+1):length(methods)) {
    valid = df_concordance[[i]] != "N/A" & df_concordance[[j]] != "N/A"
    k_val = irr::kappa2(df_concordance[valid, c(i, j)])$value
    kappa_matrix[i, j] = round(k_val, 2)
    kappa_matrix[j, i] = round(k_val, 2)
  }
}

fig1e = ggplot(reshape2::melt(kappa_matrix), aes(Var2, Var1, fill = value)) + geom_tile(color = "white") + geom_text(aes(label = sprintf("%.2f", value)), color = "black", size = 2) + scale_fill_gradient(low = "white", high = "red", limits = c(0, 1), name = "Cohen's Kappa\nAgreement") + theme_classic() + coord_fixed() + labs(x = NULL, y = NULL) + theme(text = element_text(size = 6), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), legend.key.width = unit(0.75, "lines"), legend.key.height = unit(0.75, "lines"))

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
factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype_Entropy=paste0(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype,"_",factors_gbmlgg_tcga$GBM_Subtype_Shannon_Entropy_Level,"_Entropy")
factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype_Entropy=paste0(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype,"_",factors_gbmlgg_cgga$GBM_Subtype_Shannon_Entropy_Level,"_Entropy")
factors_gbmlgg_glass$Top_Enriched_GBM_Subtype_Entropy=paste0(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype,"_",factors_gbmlgg_glass$GBM_Subtype_Shannon_Entropy_Level,"_Entropy")

temp=merge(factors_gbmlgg_tcga,estimate_deconv,by="TCGA_ID")
fig2a=ggplot(temp, aes(x=Top_Enriched_GBM_Subtype, y=ESTIMATE_Tumor_Purity, fill=Top_Enriched_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=1)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Tumor Purity")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(0.6,1.1)
fig2b=ggplot(temp, aes(x=Top_Enriched_GBM_Subtype, y=ESTIMATE_Immune_Score, fill=Top_Enriched_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=1700)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Immune Score")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(-1500,2500)
figs2a=ggplot(temp, aes(x=Top_Enriched_GBM_Subtype, y=ESTIMATE_Stromal_Score, fill=Top_Enriched_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=1100)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Stromal Score")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(-1500,1750)

temp=rbind(data.frame(Dataset="TCGA",factors_gbmlgg_tcga[,c("GSVA_CLS","GSVA_MES","GSVA_PN","Top_Enriched_GBM_Subtype","GBM_Subtype_Shannon_Entropy","GBM_Subtype_Shannon_Entropy_All","GBM_Subtype_Shannon_Entropy_Level")]),data.frame(Dataset="CGGA",factors_gbmlgg_cgga[,c("GSVA_CLS","GSVA_MES","GSVA_PN","Top_Enriched_GBM_Subtype","GBM_Subtype_Shannon_Entropy","GBM_Subtype_Shannon_Entropy_All","GBM_Subtype_Shannon_Entropy_Level")]),data.frame(Dataset="GLASS",factors_gbmlgg_glass[,c("GSVA_CLS","GSVA_MES","GSVA_PN","Top_Enriched_GBM_Subtype","GBM_Subtype_Shannon_Entropy","GBM_Subtype_Shannon_Entropy_All","GBM_Subtype_Shannon_Entropy_Level")]))
fig2c=ggplot(temp, aes(x=Top_Enriched_GBM_Subtype, y=GBM_Subtype_Shannon_Entropy, fill=Top_Enriched_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=6.25)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Shannon Entropy (GBM Subtype)")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(2,7.5)
figs2c=ggplot(temp, aes(x=Top_Enriched_GBM_Subtype, y=GBM_Subtype_Shannon_Entropy_All, fill=Top_Enriched_GBM_Subtype)) + geom_boxplot(outlier.shape=NA) + stat_compare_means(comparisons = list( c("CLS", "MES"), c("MES", "PN"), c("CLS", "PN")), label = "p.signif",  method = "wilcox.test", p.adjust.method = "FDR",size = 1.5, vjust = 0.2, step.increase = 0.07, label.y=12.75)+theme_classic()+scale_fill_manual(values=c(`CLS`="indianred3",`MES`="seagreen3",`PN`="dodgerblue3"))+guides(fill=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))+xlab("GBM Subtype")+ylab("Shannon Entropy (Transcriptome-wide)")+theme(text = element_text(size = 6),legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.position = "top",legend.justification = "left")+ylim(9.5,14)

temp=data.frame(rbind(data.frame(GBM_Subtype=table(temp[temp$GBM_Subtype_Shannon_Entropy_Level=="High","Top_Enriched_GBM_Subtype"]),Shannon_Entropy_Level="High Entropy"),data.frame(GBM_Subtype=table(temp[temp$GBM_Subtype_Shannon_Entropy_Level=="Low","Top_Enriched_GBM_Subtype"]),Shannon_Entropy_Level="Low Entropy")))
colnames(temp)=c("GBM_Subtype","value","Shannon_Entropy_Level")
temp$value=as.numeric(temp$value)
figs2b=ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Shannon_Entropy_Level, fill = GBM_Subtype))+scale_fill_manual(values=c(CLS="indianred3",MES="seagreen3",PN="dodgerblue3"))+ylab("Fraction of Samples")+labs(fill = "GBM\nSubtype")+xlab("Risk Group")+scale_y_continuous(breaks = scales::pretty_breaks(n = 10))+theme_classic()+ theme(text = element_text(size = 6),legend.position = "top",legend.justification = "left")+scale_x_productlist(name = "Risk Group")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))

#################################################
#####Survival (Bulk GBM)#######
#################################################
sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Recurrence_Status=="Primary",] %>% drop_na(OS_Time)
sub_factors_gbmlgg_tcga[,c(15,16)]=sapply(sub_factors_gbmlgg_tcga[,c(15,16)],as.numeric)

temp_cls=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype=="CLS",c("OS","OS_Time")]), data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Song_2024_GBM_Subtype=="CLS",c("OS","OS_Time")]), data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Wang_2017_GBM_Subtype=="CLS",c("OS","OS_Time")]), data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="CLS",c("OS","OS_Time")]))
temp_mes=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype=="MES",c("OS","OS_Time")]), data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Song_2024_GBM_Subtype=="MES",c("OS","OS_Time")]), data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Wang_2017_GBM_Subtype=="MES",c("OS","OS_Time")]), data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="MES",c("OS","OS_Time")]))
temp_pn=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype=="PN",c("OS","OS_Time")]), data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Song_2024_GBM_Subtype=="PN",c("OS","OS_Time")]), data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Wang_2017_GBM_Subtype=="PN",c("OS","OS_Time")]), data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="PN",c("OS","OS_Time")]))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_cls)
figs1d=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("GSVA","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_mes)
figs1e=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("GSVA","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_pn)
figs1f=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("GSVA","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

#################################################
#####limma DEGs (Bulk GBM)#######
#################################################
sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[!is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex),]
sub_factors_gbmlgg_tcga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_tcga$Diagnosis_Age)
sub_cts_gene_gbmlgg_tcga=cts_gene_gbmlgg_tcga[,colnames(cts_gene_gbmlgg_tcga) %in% rownames(sub_factors_gbmlgg_tcga)]
sub_dge_gene_gbmlgg_tcga = DGEList(sub_cts_gene_gbmlgg_tcga)
sub_dge_gene_gbmlgg_tcga = calcNormFactors(sub_dge_gene_gbmlgg_tcga)

design = ~0+Top_Enriched_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+Read_Length
L = makeContrastsDream(design, sub_factors_gbmlgg_tcga, contrasts = c(CLS = "Top_Enriched_GBM_SubtypeCLS - (Top_Enriched_GBM_SubtypeMES+Top_Enriched_GBM_SubtypePN)/2",
                                                                       MES = "Top_Enriched_GBM_SubtypeMES - (Top_Enriched_GBM_SubtypeCLS+Top_Enriched_GBM_SubtypePN)/2",
                                                                       PN = "Top_Enriched_GBM_SubtypePN - (Top_Enriched_GBM_SubtypeMES+Top_Enriched_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_tcga, design, sub_factors_gbmlgg_tcga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_tcga, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_tcga_gbm_GSVA_enrich_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_GSVA_enrich_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_tcga_gbm_GSVA_enrich_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_tcga_gbm_GSVA_enrich_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_GSVA_enrich_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_tcga_gbm_GSVA_enrich_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Zakharova_2022_GBM_Subtype %in% c("PN","MES","CLS") & !is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex),]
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


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Song_2024_GBM_Subtype %in% c("PN","MES","CLS") & !is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex),]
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


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Wang_2017_GBM_Subtype %in% c("PN","MES","CLS") & !is.na(factors_gbmlgg_tcga$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga$Sex),]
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

x_cls=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_cls$padj<0.05,res_gene_tcga_gbm_Zakharova_2022_cls$padj<0.05,res_gene_tcga_gbm_Song_2024_cls$padj<0.05,res_gene_tcga_gbm_Wang_2017_cls$padj<0.05)))
colnames(x_cls)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_cls)=c(paste0("GSVA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_cls$padj<0.05)[2]), " DEGs"), paste0("Zakharova et al.: ",paste0(table(res_gene_tcga_gbm_Zakharova_2022_cls$padj<0.05)[2]), " DEGs"), paste0("Song et al.: ",paste0(table(res_gene_tcga_gbm_Song_2024_cls$padj<0.05)[2]), " DEGs"), paste0("Wang et al.: ",paste0(table(res_gene_tcga_gbm_Wang_2017_cls$padj<0.05)[2]), " DEGs"))
grp_cls=x_cls %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig1b=grp_cls %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="indianred3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "indianred3",combmatrix.panel.line.color = "indianred3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_mes=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_mes$padj<0.05,res_gene_tcga_gbm_Zakharova_2022_mes$padj<0.05,res_gene_tcga_gbm_Song_2024_mes$padj<0.05,res_gene_tcga_gbm_Wang_2017_mes$padj<0.05)))
colnames(x_mes)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_mes)=c(paste0("GSVA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("Zakharova et al.: ",paste0(table(res_gene_tcga_gbm_Zakharova_2022_mes$padj<0.05)[2]), " DEGs"), paste0("Song et al.: ",paste0(table(res_gene_tcga_gbm_Song_2024_mes$padj<0.05)[2]), " DEGs"), paste0("Wang et al.: ",paste0(table(res_gene_tcga_gbm_Wang_2017_mes$padj<0.05)[2]), " DEGs"))
grp_mes=x_mes %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig1c=grp_mes %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="seagreen3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "seagreen3",combmatrix.panel.line.color = "seagreen3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_pn=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_pn$padj<0.05,res_gene_tcga_gbm_Zakharova_2022_pn$padj<0.05,res_gene_tcga_gbm_Song_2024_pn$padj<0.05,res_gene_tcga_gbm_Wang_2017_pn$padj<0.05)))
colnames(x_pn)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_pn)=c(paste0("GSVA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("Zakharova et al.: ",paste0(table(res_gene_tcga_gbm_Zakharova_2022_pn$padj<0.05)[2]), " DEGs"), paste0("Song et al.: ",paste0(table(res_gene_tcga_gbm_Song_2024_pn$padj<0.05)[2]), " DEGs"), paste0("Wang et al.: ",paste0(table(res_gene_tcga_gbm_Wang_2017_pn$padj<0.05)[2]), " DEGs"))
grp_pn=x_pn %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig1d=grp_pn %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="dodgerblue3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "dodgerblue3",combmatrix.panel.line.color = "dodgerblue3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)


sub_factors_gbmlgg_cgga=factors_gbmlgg_cgga[!is.na(factors_gbmlgg_cgga$Diagnosis_Age) & !is.na(factors_gbmlgg_cgga$Sex),]
sub_factors_gbmlgg_cgga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_cgga$Diagnosis_Age)
sub_cts_gene_gbmlgg_cgga=cts_gene_gbmlgg_cgga[,colnames(cts_gene_gbmlgg_cgga) %in% rownames(sub_factors_gbmlgg_cgga)]
sub_dge_gene_gbmlgg_cgga = DGEList(sub_cts_gene_gbmlgg_cgga)
sub_dge_gene_gbmlgg_cgga = calcNormFactors(sub_dge_gene_gbmlgg_cgga)

design = ~0+Top_Enriched_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+CGGA_Dataset_Detailed
L = makeContrastsDream(design, sub_factors_gbmlgg_cgga, contrasts = c(CLS = "Top_Enriched_GBM_SubtypeCLS - (Top_Enriched_GBM_SubtypeMES+Top_Enriched_GBM_SubtypePN)/2",
                                                                       MES = "Top_Enriched_GBM_SubtypeMES - (Top_Enriched_GBM_SubtypeCLS+Top_Enriched_GBM_SubtypePN)/2",
                                                                       PN = "Top_Enriched_GBM_SubtypePN - (Top_Enriched_GBM_SubtypeMES+Top_Enriched_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_cgga, design, sub_factors_gbmlgg_cgga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_cgga, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_cgga_gbm_GSVA_enrich_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_cgga_gbm_GSVA_enrich_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_cgga_gbm_GSVA_enrich_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_cgga_gbm_GSVA_enrich_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_cgga_gbm_GSVA_enrich_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_cgga_gbm_GSVA_enrich_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")


sub_factors_gbmlgg_glass=factors_gbmlgg_glass[!is.na(factors_gbmlgg_glass$Diagnosis_Age) & !is.na(factors_gbmlgg_glass$Sex),]
sub_factors_gbmlgg_glass$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_glass$Diagnosis_Age)
sub_cts_gene_gbmlgg_glass=cts_gene_gbmlgg_glass[,colnames(cts_gene_gbmlgg_glass) %in% rownames(sub_factors_gbmlgg_glass)]
sub_dge_gene_gbmlgg_glass = DGEList(sub_cts_gene_gbmlgg_glass)
sub_dge_gene_gbmlgg_glass = calcNormFactors(sub_dge_gene_gbmlgg_glass)

design = ~0+Top_Enriched_GBM_Subtype+Recurrence_Status+Sex+Scaled_Diagnosis_Age+Tissue_Source_Site_Detailed
L = makeContrastsDream(design, sub_factors_gbmlgg_glass, contrasts = c(CLS = "Top_Enriched_GBM_SubtypeCLS - (Top_Enriched_GBM_SubtypeMES+Top_Enriched_GBM_SubtypePN)/2",
                                                                        MES = "Top_Enriched_GBM_SubtypeMES - (Top_Enriched_GBM_SubtypeCLS+Top_Enriched_GBM_SubtypePN)/2",
                                                                        PN = "Top_Enriched_GBM_SubtypePN - (Top_Enriched_GBM_SubtypeMES+Top_Enriched_GBM_SubtypeCLS)/2"))
vDream = voomWithDreamWeights(sub_dge_gene_gbmlgg_glass, design, sub_factors_gbmlgg_glass, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
mmfit = dream(vDream, design, sub_factors_gbmlgg_glass, L, BPPARAM = SnowParam(workers = 10,exportglobals = F))
efit = eBayes(mmfit)
res_gene_glass_gbm_GSVA_enrich_cls=data.frame(topTable(efit, coef="CLS", sort.by = "none", n = Inf,lfc = 0))
res_gene_glass_gbm_GSVA_enrich_mes=data.frame(topTable(efit, coef="MES", sort.by = "none", n = Inf,lfc = 0))
res_gene_glass_gbm_GSVA_enrich_pn=data.frame(topTable(efit, coef="PN", sort.by = "none", n = Inf,lfc = 0))
colnames(res_gene_glass_gbm_GSVA_enrich_cls)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_glass_gbm_GSVA_enrich_mes)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")
colnames(res_gene_glass_gbm_GSVA_enrich_pn)=c("log2FC","log2Expression","t_Statistic","pval","padj","logOdds_B")


x_meta_cls=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_cls$padj<0.05,res_gene_cgga_gbm_GSVA_enrich_cls$padj<0.05,res_gene_glass_gbm_GSVA_enrich_cls$padj<0.05)))
colnames(x_meta_cls)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_cls)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_cls$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_GSVA_enrich_cls$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_GSVA_enrich_cls$padj<0.05)[2]), " DEGs"))
grp_meta_cls=x_meta_cls %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig3a=grp_meta_cls %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="indianred3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "indianred3",combmatrix.panel.line.color = "indianred3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_meta_mes=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_mes$padj<0.05,res_gene_cgga_gbm_GSVA_enrich_mes$padj<0.05,res_gene_glass_gbm_GSVA_enrich_mes$padj<0.05)))
colnames(x_meta_mes)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_mes)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_GSVA_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_GSVA_enrich_mes$padj<0.05)[2]), " DEGs"))
grp_meta_mes=x_meta_mes %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig3c=grp_meta_mes %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="seagreen3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "seagreen3",combmatrix.panel.line.color = "seagreen3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_meta_pn=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_pn$padj<0.05,res_gene_cgga_gbm_GSVA_enrich_pn$padj<0.05,res_gene_glass_gbm_GSVA_enrich_pn$padj<0.05)))
colnames(x_meta_pn)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_pn)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_GSVA_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_GSVA_enrich_pn$padj<0.05)[2]), " DEGs"))
grp_meta_pn=x_meta_pn %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig3e=grp_meta_pn %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="dodgerblue3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "dodgerblue3",combmatrix.panel.line.color = "dodgerblue3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

##################################################
#####Pathway Enrichment (Bulk GBM)#####
##################################################
dbs = c("GO_Biological_Process_2025","CellMarker_2024")

enrich_gbmlgg_CLS_up=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_cls[,colSums(x_meta_cls)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_cls[res_gene_tcga_gbm_GSVA_enrich_cls$log2FC>0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_CLS_down=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_cls[,colSums(x_meta_cls)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_cls[res_gene_tcga_gbm_GSVA_enrich_cls$log2FC<0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_CLS=rbind(data.frame(head(enrich_gbmlgg_CLS_up[[1]][order(enrich_gbmlgg_CLS_up[[1]]$P.value),],7),Sign="Upregulated"),data.frame(head(enrich_gbmlgg_CLS_down[[1]][order(enrich_gbmlgg_CLS_down[[1]]$P.value),],7),Sign="Downregulated"))
enrich_gbmlgg_CLS$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_CLS$Term)
enrich_gbmlgg_CLS$Adjusted.P.value=signif(enrich_gbmlgg_CLS$Adjusted.P.value,2)
enrich_gbmlgg_CLS$P.value=signif(log10(enrich_gbmlgg_CLS$Adjusted.P.value),1)
enrich_gbmlgg_CLS$Term=str_wrap(enrich_gbmlgg_CLS$Term, width = 40)
fig3b=plotEnrich(enrich_gbmlgg_CLS, showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="indianred4",low="indianred1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))

enrich_gbmlgg_MES_up=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_mes[,colSums(x_meta_mes)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_mes[res_gene_tcga_gbm_GSVA_enrich_mes$log2FC>0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_MES_down=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_mes[,colSums(x_meta_mes)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_mes[res_gene_tcga_gbm_GSVA_enrich_mes$log2FC<0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_MES=rbind(data.frame(head(enrich_gbmlgg_MES_up[[1]][order(enrich_gbmlgg_MES_up[[1]]$P.value),],7),Sign="Upregulated"),data.frame(head(enrich_gbmlgg_MES_down[[1]][order(enrich_gbmlgg_MES_down[[1]]$P.value),],7),Sign="Downregulated"))
enrich_gbmlgg_MES$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_MES$Term)
enrich_gbmlgg_MES$Adjusted.P.value=signif(enrich_gbmlgg_MES$Adjusted.P.value,2)
enrich_gbmlgg_MES$P.value=signif(log10(enrich_gbmlgg_MES$Adjusted.P.value),1)
enrich_gbmlgg_MES$Term=str_wrap(enrich_gbmlgg_MES$Term, width = 40)
fig3d=plotEnrich(enrich_gbmlgg_MES, showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="seagreen4",low="seagreen1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))

enrich_gbmlgg_PN_up=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_pn[,colSums(x_meta_pn)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_pn[res_gene_tcga_gbm_GSVA_enrich_pn$log2FC>0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_PN_down=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_pn[,colSums(x_meta_pn)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_pn[res_gene_tcga_gbm_GSVA_enrich_pn$log2FC<0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_PN=rbind(data.frame(head(enrich_gbmlgg_PN_up[[1]][order(enrich_gbmlgg_PN_up[[1]]$P.value),],7),Sign="Upregulated"),data.frame(head(enrich_gbmlgg_PN_down[[1]][order(enrich_gbmlgg_PN_down[[1]]$P.value),],7),Sign="Downregulated"))
enrich_gbmlgg_PN$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_PN$Term)
enrich_gbmlgg_PN$Adjusted.P.value=signif(enrich_gbmlgg_PN$Adjusted.P.value,2)
enrich_gbmlgg_PN$P.value=signif(log10(enrich_gbmlgg_PN$Adjusted.P.value),1)
enrich_gbmlgg_PN$Term=str_wrap(enrich_gbmlgg_PN$Term, width = 40)
fig3f=plotEnrich(enrich_gbmlgg_PN, showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="dodgerblue4",low="dodgerblue1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))

enrich_gbmlgg_CLS=data.frame(head(enrich_gbmlgg_CLS_up[[2]][order(enrich_gbmlgg_CLS_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],7),Sign="Upregulated")
enrich_gbmlgg_CLS$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_CLS$Term)
enrich_gbmlgg_CLS$Adjusted.P.value=signif(enrich_gbmlgg_CLS$Adjusted.P.value,2)
enrich_gbmlgg_CLS$P.value=round(log10(enrich_gbmlgg_CLS$Adjusted.P.value),1)
enrich_gbmlgg_CLS$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_CLS$Term), width = 30)
figs3a=plotEnrich(enrich_gbmlgg_CLS, showTerms = 7, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="indianred4",low="indianred1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

enrich_gbmlgg_MES=data.frame(head(enrich_gbmlgg_MES_up[[2]][order(enrich_gbmlgg_MES_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],7),Sign="Upregulated")
enrich_gbmlgg_MES$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_MES$Term)
enrich_gbmlgg_MES$Adjusted.P.value=signif(enrich_gbmlgg_MES$Adjusted.P.value,2)
enrich_gbmlgg_MES$P.value=round(log10(enrich_gbmlgg_MES$Adjusted.P.value),1)
enrich_gbmlgg_MES$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_MES$Term), width = 30)
figs3b=plotEnrich(enrich_gbmlgg_MES, showTerms = 7, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="seagreen4",low="seagreen1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

enrich_gbmlgg_PN=data.frame(head(enrich_gbmlgg_PN_up[[2]][order(enrich_gbmlgg_PN_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],7),Sign="Upregulated")
enrich_gbmlgg_PN$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_PN$Term)
enrich_gbmlgg_PN$Adjusted.P.value=signif(enrich_gbmlgg_PN$Adjusted.P.value,2)
enrich_gbmlgg_PN$P.value=round(log10(enrich_gbmlgg_PN$Adjusted.P.value),1)
enrich_gbmlgg_PN$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_PN$Term), width = 30)
figs3c=plotEnrich(enrich_gbmlgg_PN, showTerms = 7, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="dodgerblue4",low="dodgerblue1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

##################################################################
#####Molecular Signature Classification (Bulk GBM)#####
##################################################################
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

x=as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)]))
y=factor(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype)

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

cgga_glm_lasso=data.frame(predict(cvfit_glm_lasso,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="response"))
colnames(cgga_glm_lasso)=gsub("\\..*", "", colnames(cgga_glm_lasso))
cgga_glm_ridge=data.frame(predict(cvfit_glm_ridge,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="response"))
colnames(cgga_glm_ridge)=gsub("\\..*", "", colnames(cgga_glm_ridge))
cgga_glm_elasticnet=data.frame(predict(cvfit_glm_elasticnet,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="response"))
colnames(cgga_glm_elasticnet)=gsub("\\..*", "", colnames(cgga_glm_elasticnet))
cgga_rf=data.frame(predict(cvfit_rf,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="prob"))
cgga_xgb=data.frame(predict(cvfit_xgb,newdata = as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga)])),type="prob"))

glass_glm_lasso=data.frame(predict(cvfit_glm_lasso,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="response"))
colnames(glass_glm_lasso)=gsub("\\..*", "", colnames(glass_glm_lasso))
glass_glm_ridge=data.frame(predict(cvfit_glm_ridge,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="response"))
colnames(glass_glm_ridge)=gsub("\\..*", "", colnames(glass_glm_ridge))
glass_glm_elasticnet=data.frame(predict(cvfit_glm_elasticnet,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="response"))
colnames(glass_glm_elasticnet)=gsub("\\..*", "", colnames(glass_glm_elasticnet))
glass_rf=data.frame(predict(cvfit_rf,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="prob"))
glass_xgb=data.frame(predict(cvfit_xgb,newdata = as.matrix(t(cve_gene_gbmlgg_glass[,colnames(cve_gene_gbmlgg_glass) %in% rownames(factors_gbmlgg_glass)])),type="prob"))


temp_pr_cls_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_rf[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_rf[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_rf[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_xgb[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_xgb[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_xgb[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4a_1=ggplot(plot_pr_cls_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_lasso[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_lasso[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_lasso[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_2=ggplot(plot_pr_cls_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_ridge[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_ridge[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_ridge[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_3=ggplot(plot_pr_cls_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_4=ggplot(plot_pr_cls_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_rf[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_rf[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_rf[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_5=ggplot(plot_pr_cls_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_xgb[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_xgb[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_xgb[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))


temp_roc_cls_glm_lasso=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_lasso[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_lasso[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_lasso[,-1]),levels = c(1,0)))
temp_roc_cls_glm_ridge=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_ridge[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_ridge[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_ridge[,-1]),levels = c(1,0)))
temp_roc_cls_glm_elasticnet=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_elasticnet[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_elasticnet[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_elasticnet[,-1]),levels = c(1,0)))
temp_roc_cls_rf=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_rf[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_rf[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_rf[,-1]),levels = c(1,0)))
temp_roc_cls_xgb=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_xgb[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_xgb[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_xgb[,-1]),levels = c(1,0)))

figs4a_1=ggroc(temp_roc_cls_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_lasso[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_lasso[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_lasso[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_2=ggroc(temp_roc_cls_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_ridge[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_ridge[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_ridge[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_3=ggroc(temp_roc_cls_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_elasticnet[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_elasticnet[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_elasticnet[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_4=ggroc(temp_roc_cls_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_rf[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_rf[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_rf[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_5=ggroc(temp_roc_cls_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_xgb[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_xgb[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_xgb[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))


temp_pr_mes_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_rf[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_rf[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_rf[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_xgb[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_xgb[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_xgb[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4b_1=ggplot(plot_pr_mes_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_lasso[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_lasso[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_lasso[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_2=ggplot(plot_pr_mes_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_ridge[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_ridge[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_ridge[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_3=ggplot(plot_pr_mes_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_4=ggplot(plot_pr_mes_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_rf[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_rf[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_rf[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_5=ggplot(plot_pr_mes_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_xgb[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_xgb[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_xgb[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))


temp_roc_mes_glm_lasso=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_lasso[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_lasso[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_lasso[,-2]),levels = c(1,0)))
temp_roc_mes_glm_ridge=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_ridge[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_ridge[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_ridge[,-2]),levels = c(1,0)))
temp_roc_mes_glm_elasticnet=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_elasticnet[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_elasticnet[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_elasticnet[,-2]),levels = c(1,0)))
temp_roc_mes_rf=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_rf[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_rf[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_rf[,-2]),levels = c(1,0)))
temp_roc_mes_xgb=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_xgb[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_xgb[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_xgb[,-2]),levels = c(1,0)))

figs4b_1=ggroc(temp_roc_mes_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_lasso[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_lasso[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_lasso[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_2=ggroc(temp_roc_mes_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_ridge[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_ridge[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_ridge[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_3=ggroc(temp_roc_mes_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_elasticnet[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_elasticnet[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_elasticnet[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_4=ggroc(temp_roc_mes_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_rf[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_rf[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_rf[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_5=ggroc(temp_roc_mes_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_xgb[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_xgb[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_xgb[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))


temp_pr_pn_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_rf[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_rf[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_rf[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_xgb[factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_xgb[factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_xgb[factors_gbmlgg_glass$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4c_1=ggplot(plot_pr_pn_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_lasso[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_lasso[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_lasso[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_2=ggplot(plot_pr_pn_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_ridge[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_ridge[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_ridge[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_3=ggplot(plot_pr_pn_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_4=ggplot(plot_pr_pn_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_rf[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_rf[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_rf[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_5=ggplot(plot_pr_pn_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_xgb[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_xgb[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_xgb[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkorchid","royalblue")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))


temp_roc_pn_glm_lasso=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_lasso[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_lasso[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_lasso[,-3]),levels = c(1,0)))
temp_roc_pn_glm_ridge=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_ridge[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_ridge[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_ridge[,-3]),levels = c(1,0)))
temp_roc_pn_glm_elasticnet=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_elasticnet[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_elasticnet[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_elasticnet[,-3]),levels = c(1,0)))
temp_roc_pn_rf=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_rf[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_rf[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_rf[,-3]),levels = c(1,0)))
temp_roc_pn_xgb=list(roc(sapply(factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_xgb[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_xgb[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_xgb[,-3]),levels = c(1,0)))

figs4c_1=ggroc(temp_roc_pn_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_lasso[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_lasso[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_lasso[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_2=ggroc(temp_roc_pn_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_ridge[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_ridge[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_ridge[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_3=ggroc(temp_roc_pn_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_elasticnet[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_elasticnet[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_elasticnet[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_4=ggroc(temp_roc_pn_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_rf[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_rf[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_rf[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_5=ggroc(temp_roc_pn_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_xgb[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_xgb[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_xgb[[3]]$auc[1],2),")")), values = c("darkorange","darkorchid","royalblue"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))

factors_gbmlgg_tcga$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=apply(tcga_glm_elasticnet, 1, function(x) { colnames(tcga_glm_elasticnet)[which.max(x)] })
factors_gbmlgg_cgga$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=apply(cgga_glm_elasticnet, 1, function(x) { colnames(cgga_glm_elasticnet)[which.max(x)] })
factors_gbmlgg_glass$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=apply(glass_glm_elasticnet, 1, function(x) { colnames(glass_glm_elasticnet)[which.max(x)] })

temp_data=rbind(data.frame(Sample_ID=rownames(factors_gbmlgg_tcga),Dataset="TCGA",tcga_glm_elasticnet,Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=factors_gbmlgg_tcga$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype),data.frame(Sample_ID=rownames(factors_gbmlgg_cgga),Dataset="CGGA",cgga_glm_elasticnet,Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=factors_gbmlgg_cgga$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype),data.frame(Sample_ID=rownames(factors_gbmlgg_glass),Dataset="GLASS",glass_glm_elasticnet,Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=factors_gbmlgg_glass$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype))
write.csv(temp_data,"Pub_CMP/Predicted_GBM_Subtypes.csv",row.names = F)

temp_coef=rbind(data.frame(GBM_Subtype="CLS",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$CLS),Estimate=coef(cvfit_glm_elasticnet)$CLS),data.frame(GBM_Subtype="MES",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$MES),Estimate=coef(cvfit_glm_elasticnet)$MES),data.frame(GBM_Subtype="PN",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$PN),Estimate=coef(cvfit_glm_elasticnet)$PN))
temp_coef$id=1:nrow(temp_coef)
temp_coef=(merge(temp_coef,gene_labels,by="Ensembl_Gene_ID",all.x=T) %>% .[order(.$id),])[c(2,1,5,6,3)]
temp_coef[temp_coef$Ensembl_Gene_ID=="(Intercept)",]$HGNC_Symbol="(Intercept)"
temp_coef[temp_coef$Ensembl_Gene_ID=="(Intercept)",]$Entrez_Gene_ID="(Intercept)"
write.csv(temp_coef,"Pub_CMP/GBM_Subtype_Coefficients.csv",row.names = F)

#################################################################
#####Gene Survival Signature (Bulk GBM)#####
#################################################################
sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga[factors_gbmlgg_tcga$Recurrence_Status=="Primary",]
sub_factors_gbmlgg_tcga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_tcga$Diagnosis_Age)
sub_factors_gbmlgg_cgga=factors_gbmlgg_cgga[factors_gbmlgg_cgga$Recurrence_Status=="Primary",]
sub_factors_gbmlgg_cgga$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_cgga$Diagnosis_Age)
sub_factors_gbmlgg_glass=factors_gbmlgg_glass[factors_gbmlgg_glass$Recurrence_Status=="Primary",]
sub_factors_gbmlgg_glass$Scaled_Diagnosis_Age=scale(sub_factors_gbmlgg_glass$Diagnosis_Age)

dge_gene_gbmlgg_tcga_subset = DGEList(cts_gene_gbmlgg_tcga[,colnames(cts_gene_gbmlgg_tcga) %in% rownames(sub_factors_gbmlgg_tcga)])
dge_gene_gbmlgg_tcga_subset = calcNormFactors(dge_gene_gbmlgg_tcga_subset)
design = ~0+Read_Length
v_gene_gbmlgg_tcga_subset = voomWithDreamWeights(dge_gene_gbmlgg_tcga_subset, design, sub_factors_gbmlgg_tcga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
cve_gene_gbmlgg_tcga_subset = removeBatchEffect(v_gene_gbmlgg_tcga_subset$E,batch=sub_factors_gbmlgg_tcga$Read_Length)

dge_gene_gbmlgg_cgga_subset = DGEList(cts_gene_gbmlgg_cgga[,colnames(cts_gene_gbmlgg_cgga) %in% rownames(sub_factors_gbmlgg_cgga)])
dge_gene_gbmlgg_cgga_subset = calcNormFactors(dge_gene_gbmlgg_cgga_subset)
design = ~0+CGGA_Dataset_Detailed
v_gene_gbmlgg_cgga_subset = voomWithDreamWeights(dge_gene_gbmlgg_cgga_subset, design, sub_factors_gbmlgg_cgga, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
cve_gene_gbmlgg_cgga_subset = removeBatchEffect(v_gene_gbmlgg_cgga_subset$E,batch=sub_factors_gbmlgg_cgga$CGGA_Dataset_Detailed)

dge_gene_gbmlgg_glass_subset = DGEList(cts_gene_gbmlgg_glass[,colnames(cts_gene_gbmlgg_glass) %in% rownames(sub_factors_gbmlgg_glass)])
dge_gene_gbmlgg_glass_subset = calcNormFactors(dge_gene_gbmlgg_glass_subset)
design = ~0+Tissue_Source_Site_Detailed
v_gene_gbmlgg_glass_subset = voomWithDreamWeights(dge_gene_gbmlgg_glass_subset, design, sub_factors_gbmlgg_glass, BPPARAM = SnowParam(workers = 10,exportglobals = F),plot = F)
cve_gene_gbmlgg_glass_subset = removeBatchEffect(v_gene_gbmlgg_glass_subset$E,batch=sub_factors_gbmlgg_glass$Tissue_Source_Site_Detailed)

cl = makeCluster(detectCores())
clusterEvalQ(cl, { library("survival"); library("dplyr") })
subtypes = c("All", "CLS", "MES", "PN")
signatures = list()
for (sub in subtypes) {
  if (sub == "All") {
    tcga_fac = sub_factors_gbmlgg_tcga
    tcga_expr = cve_gene_gbmlgg_tcga_subset
    cgga_fac = sub_factors_gbmlgg_cgga
    cgga_expr = cve_gene_gbmlgg_cgga_subset
    glass_fac = sub_factors_gbmlgg_glass
    glass_expr = cve_gene_gbmlgg_glass_subset
  } else {
    tcga_idx = which(sub_factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype == sub)
    tcga_fac = sub_factors_gbmlgg_tcga[tcga_idx, ]
    tcga_expr = cve_gene_gbmlgg_tcga_subset[, colnames(cve_gene_gbmlgg_tcga_subset) %in% rownames(tcga_fac)]
    cgga_idx = which(sub_factors_gbmlgg_cgga$Top_Enriched_GBM_Subtype == sub)
    cgga_fac = sub_factors_gbmlgg_cgga[cgga_idx, ]
    cgga_expr = cve_gene_gbmlgg_cgga_subset[, colnames(cve_gene_gbmlgg_cgga_subset) %in% rownames(cgga_fac)]
    glass_idx = which(sub_factors_gbmlgg_glass$Top_Enriched_GBM_Subtype == sub)
    glass_fac = sub_factors_gbmlgg_glass[glass_idx, ]
    glass_expr = cve_gene_gbmlgg_glass_subset[, colnames(cve_gene_gbmlgg_glass_subset) %in% rownames(glass_fac)]
  }
  run_parallel_cox = function(expr_mat, fac_df, is_glass = FALSE) {
    res = parLapply(cl, 1:nrow(expr_mat), function(x, expr, fac, glass_flag) {
      fac$Gene = unlist(expr[x, colnames(expr) %in% rownames(fac)])
      form = if(glass_flag) as.formula("Surv(OS_Time_Months * 30.417, OS) ~ Gene + Sex + Scaled_Diagnosis_Age") else as.formula("Surv(OS_Time, OS) ~ Gene + Sex + Scaled_Diagnosis_Age")
      surv = summary(coxph(form, data = fac, robust = T))
      data.frame(Ensembl_Gene_ID = rownames(expr)[x], Coef = surv$coefficients[1, 2], Low95CI = surv$conf.int[1, 3], Up95CI = surv$conf.int[1, 4], pval = surv$coefficients[1, 6])
    }, expr = expr_mat, fac = fac_df, glass_flag = is_glass)
    df = bind_rows(res)
    rownames(df) = df$Ensembl_Gene_ID
    return(df)
  }
  surv_tcga = run_parallel_cox(tcga_expr, tcga_fac, FALSE)
  surv_cgga = run_parallel_cox(cgga_expr, cgga_fac, FALSE)
  surv_glass = run_parallel_cox(glass_expr, glass_fac, TRUE)
  meta_res = lapply(rownames(surv_tcga), function(gene) {
    hr = c(surv_tcga[gene, "Coef"], surv_cgga[gene, "Coef"], surv_glass[gene, "Coef"])
    up = c(surv_tcga[gene, "Up95CI"], surv_cgga[gene, "Up95CI"], surv_glass[gene, "Up95CI"])
    lo = c(surv_tcga[gene, "Low95CI"], surv_cgga[gene, "Low95CI"], surv_glass[gene, "Low95CI"])
    if (any(is.na(hr)) || any(hr <= 0)) return(NULL)
    yi = log(hr); vi = ((log(up) - log(lo)) / (2 * 1.96))^2
    tryCatch({
      m = rma(yi = yi, vi = vi, method = "REML")
      data.frame(Ensembl_Gene_ID = gene, HR = exp(m$beta[1,1]), SE = m$se, zval = m$zval, pval = m$pval, I2 = m$I2)
    }, error = function(e) return(NULL))
  }) %>% bind_rows()
  signatures[[sub]] = meta_res %>% filter(!is.na(pval) & !is.na(HR)) %>% filter(I2 < 25 & pval < 0.05) %>% arrange(pval, desc(abs(log(HR)))) %>% head(5)
  gc()
}
surv_signature_all = signatures[["All"]]
surv_signature_cls = signatures[["CLS"]]
surv_signature_mes = signatures[["MES"]]
surv_signature_pn  = signatures[["PN"]]

surv_sig=transform(merge(data.frame(rbind(surv_signature_all,surv_signature_cls,surv_signature_mes,surv_signature_pn),Signature=c(rep("All",5),rep("CLS",5),rep("MES",5),rep("PN",5))), gene_labels, by = "Ensembl_Gene_ID")[, c(7, 1, 8, 9, 2)])
surv_sig$Coefficient=log(surv_sig$HR)
surv_sig=surv_sig[,-5]
colnames(surv_sig)=c("Signature Group", "Ensembl Gene ID", "HGNC Symbol", "Entrez Gene ID", "Coefficient")
surv_sig$Coefficient=signif(surv_sig$Coefficient,3)
write.csv(surv_sig[order(surv_sig$`Signature Group`),],"Pub_CMP/GBM_Survival_Coefficients.csv",row.names=F)

compute_risk_score_from_cts = function(cts, meta_genes_df) {
  genes = intersect(meta_genes_df$Ensembl_Gene_ID, rownames(cts))
  coef_df = meta_genes_df %>% filter(Ensembl_Gene_ID %in% genes)
  cts_sub = cts[coef_df$Ensembl_Gene_ID, , drop = FALSE]
  log_cts = log2(cts_sub + 1)
  expr_normalized = sweep(log_cts, 2, apply(log_cts, 2, median), FUN = "-")
  weights = log(coef_df$HR)
  raw_score = colSums(sweep(expr_normalized, 1, weights, FUN = "*"))
  return(as.vector(raw_score))
}
signatures = list(All = surv_signature_all, CLS = surv_signature_cls, MES = surv_signature_mes, PN = surv_signature_pn)
for (sig_name in names(signatures)) {
  sig = signatures[[sig_name]]
  rs_col = if (sig_name == "All") "Risk_Score" else paste0("Risk_Score_", sig_name)
  rg_col = if (sig_name == "All") "Risk_Group" else paste0("Risk_Group_", sig_name)
  tcga_raw_rs = compute_risk_score_from_cts(dge_gene_gbmlgg_tcga_subset$counts, sig)
  if (sig_name == "All") {
    tcga_cutoff = quantile(tcga_raw_rs, probs = c(1/2), na.rm = TRUE)
  } else {
    tcga_sub_idx = which(sub_factors_gbmlgg_tcga$Top_Enriched_GBM_Subtype == sig_name)
    tcga_cutoff = quantile(tcga_raw_rs[tcga_sub_idx], probs = c(1/2), na.rm = TRUE)
  }
  process_cohort = function(factors_df, counts_matrix, sig_name, cutoff) {
    if (sig_name == "All") {
      rs = compute_risk_score_from_cts(counts_matrix, sig)
      rg = ifelse(rs > cutoff, "High-Risk", "Low-Risk")
      return(list(rs = rs, rg = rg))
    } else {
      rs = rep(NA, nrow(factors_df)); rg = rep(NA, nrow(factors_df))
      idx = which(factors_df$Top_Enriched_GBM_Subtype == sig_name)
      if (length(idx) > 0) {
        sub_rs = compute_risk_score_from_cts(counts_matrix[, idx, drop = FALSE], sig)
        rs[idx] = sub_rs
        rg[idx] = ifelse(sub_rs > cutoff, "High-Risk", "Low-Risk")
      }
      return(list(rs = rs, rg = rg))
    }
  }
  tcga_res = process_cohort(sub_factors_gbmlgg_tcga, dge_gene_gbmlgg_tcga_subset$counts, sig_name, tcga_cutoff)
  sub_factors_gbmlgg_tcga[[rs_col]] = tcga_res$rs; sub_factors_gbmlgg_tcga[[rg_col]] = tcga_res$rg
  cgga_res = process_cohort(sub_factors_gbmlgg_cgga, dge_gene_gbmlgg_cgga_subset$counts, sig_name, tcga_cutoff)
  sub_factors_gbmlgg_cgga[[rs_col]] = cgga_res$rs; sub_factors_gbmlgg_cgga[[rg_col]] = cgga_res$rg
  glass_res = process_cohort(sub_factors_gbmlgg_glass, dge_gene_gbmlgg_glass_subset$counts, sig_name, tcga_cutoff)
  sub_factors_gbmlgg_glass[[rs_col]] = glass_res$rs; sub_factors_gbmlgg_glass[[rg_col]] = glass_res$rg
}

sub_factors_gbmlgg=rbind(data.frame(Dataset="TCGA",sub_factors_gbmlgg_tcga[,c("OS_Time","OS","Risk_Group","Risk_Score","Risk_Group_CLS","Risk_Score_CLS","Risk_Group_MES","Risk_Score_MES","Risk_Group_PN","Risk_Score_PN","Top_Enriched_GBM_Subtype","Diagnosis_Age","Sex")]),data.frame(Dataset="CGGA",sub_factors_gbmlgg_cgga[,c("OS_Time","OS","Risk_Group","Risk_Score","Risk_Group_CLS","Risk_Score_CLS","Risk_Group_MES","Risk_Score_MES","Risk_Group_PN","Risk_Score_PN","Top_Enriched_GBM_Subtype","Diagnosis_Age","Sex")]),data.frame(Dataset="GLASS",OS_Time=30.417*sub_factors_gbmlgg_glass[,c("OS_Time_Months")],sub_factors_gbmlgg_glass[,c("OS","Risk_Group","Risk_Score","Risk_Group_CLS","Risk_Score_CLS","Risk_Group_MES","Risk_Score_MES","Risk_Group_PN","Risk_Score_PN","Top_Enriched_GBM_Subtype","Diagnosis_Age","Sex")]))
sub_factors_gbmlgg$Risk_Group = factor(sub_factors_gbmlgg$Risk_Group, levels = c("Low-Risk", "High-Risk"))
sub_factors_gbmlgg$Risk_Group_CLS = factor(sub_factors_gbmlgg$Risk_Group_CLS, levels = c("Low-Risk", "High-Risk"))
sub_factors_gbmlgg$Risk_Group_MES = factor(sub_factors_gbmlgg$Risk_Group_MES, levels = c("Low-Risk", "High-Risk"))
sub_factors_gbmlgg$Risk_Group_PN = factor(sub_factors_gbmlgg$Risk_Group_PN, levels = c("Low-Risk", "High-Risk"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group, data = sub_factors_gbmlgg)
fig5a = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (All)")

df_plot = sub_factors_gbmlgg
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5a=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) + xlab("Time (Months)") + ylab("Probability of Survival (All)"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group_CLS, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype=="CLS",])
fig5b = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (CLS)")

df_plot = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype == "CLS", ]
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group_CLS, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5b=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) + xlab("Time (Months)") + ylab("Probability of Survival (CLS)"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group_MES, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype=="MES",])
fig5c = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (MES)")

df_plot = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype == "MES", ]
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group_MES, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5c=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) + xlab("Time (Months)") + ylab("Probability of Survival (MES)"))

fit=survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group_PN, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype=="PN",])
fig5d = (ggsurvplot(fit, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = T, conf.int = F, palette = c("blue", "red"), legend.labs = paste0(c("Low-Risk", "High-Risk"), "\n(n=", summary(fit)$n, ")"), pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3))[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center") + xlab("Time (Months)") + ylab("Probability of Survival (PN)")

df_plot = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype == "PN", ]
df_plot$Dataset_Risk = factor(paste(df_plot$Dataset, df_plot$Risk_Group_PN, sep = "-"), levels = c("TCGA-Low-Risk", "TCGA-High-Risk", "CGGA-Low-Risk", "CGGA-High-Risk", "GLASS-Low-Risk", "GLASS-High-Risk"))
fit_single = survfit(Surv(OS_Time/30.417, OS) ~ Dataset_Risk, data = df_plot)
group_counts = summary(fit_single)$n
legend_labels_with_n = paste0(c("TCGA\n(Low-Risk)", "TCGA\n(High-Risk)", "CGGA\n(Low-Risk)", "CGGA\n(High-Risk)", "GLASS\n(Low-Risk)", "GLASS\n(High-Risk)"), " (n=", group_counts, ")")
figs5d=(ggsurvplot(fit_single, legend.title = "Risk\nGroup", surv.median.line = "hv", pval = TRUE, break.time.by = 12, risk.table = F, conf.int = F, palette = c("darkorange1", "darkorange4", "darkorchid1", "darkorchid4", "royalblue1", "royalblue4"), legend.labs = legend_labels_with_n, pval.coord = c(35, 0.5), xlim = c(0, 60), pval.size = 3, ggtheme = theme_classic(), size = 0.5, censor.size = 3)[[1]] + theme(text = element_text(size = 6), legend.key.height = unit(0.25, "lines"), legend.position = "top", legend.justification = "center", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0)) + guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) + xlab("Time (Months)") + ylab("Probability of Survival (PN)"))

fit2_all = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg))
fit2_cls = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group_CLS + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype=="CLS",]))
fit2_mes = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group_MES + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype=="MES",]))
fit2_pn = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group_PN + Sex + Diagnosis_Age + strata(Dataset), data = sub_factors_gbmlgg[sub_factors_gbmlgg$Top_Enriched_GBM_Subtype=="PN",]))
df = data.frame(Model = c("All", "CLS", "MES", "PN"), Risk_Group = rep("High-Risk", 4), HR = c(fit2_all$coefficients[1, 2], fit2_cls$coefficients[1, 2], fit2_mes$coefficients[1, 2], fit2_pn$coefficients[1, 2]), lower_CI = c(fit2_all$conf.int[1, 3], fit2_cls$conf.int[1, 3], fit2_mes$conf.int[1, 3], fit2_pn$conf.int[1, 3]), upper_CI = c(fit2_all$conf.int[1, 4], fit2_cls$conf.int[1, 4], fit2_mes$conf.int[1, 4], fit2_pn$conf.int[1, 4]), pval = c(fit2_all$coefficients[1, 5], fit2_cls$coefficients[1, 5], fit2_mes$coefficients[1, 5], fit2_pn$coefficients[1, 5]))
ref_row = data.frame(Model = c("All", "CLS", "MES", "PN"), Risk_Group = "Low-Risk", HR = 1, lower_CI = 1, upper_CI = 1, pval = NA)
df_all = rbind(ref_row, df)
df_all$Model = factor(df_all$Model, levels = c("All", "CLS", "MES", "PN"))
df_all$Risk_Group = factor(df_all$Risk_Group, levels = c("Low-Risk", "High-Risk"))
df_all = df_all[order(df_all$Model, df_all$Risk_Group), ]
df_all$Label = ifelse(df_all$Risk_Group == "Low-Risk", paste0(df_all$Model, " - Low-Risk"), paste0(df_all$Model, " - High-Risk\nHR=", round(df_all$HR, 2), " [", round(df_all$lower_CI, 2), "-", round(df_all$upper_CI, 2), "]"))
df_all$Label = factor(df_all$Label, levels = rev(df_all$Label))
figs5e = ggplot(df_all, aes(x = Label, y = HR, ymin = lower_CI, ymax = upper_CI)) + geom_pointrange(size = 0.5) + geom_hline(yintercept = 1, linetype = "dashed", color = "red") + coord_flip() + scale_y_log10(breaks = c(1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 3.25, 3.5, 3.75, 4)) + labs(x = "Comparison Group", y = "Hazard Ratio (95% CI)") + theme_classic() + theme(panel.grid.minor = element_blank(), axis.text.y = element_text(hjust = 1), text = element_text(size = 6))

temp = data.frame(rbind(data.frame(GBM_Subtype = table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group == "High-Risk", "Top_Enriched_GBM_Subtype"]), Risk_Group = "High-Risk"), data.frame(GBM_Subtype = table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group == "Low-Risk", "Top_Enriched_GBM_Subtype"]), Risk_Group = "Low-Risk")))
colnames(temp) = c("GBM_Subtype", "value", "Risk_Group")
temp$value = as.numeric(temp$value)
temp$Risk_Group = factor(temp$Risk_Group, levels = c("Low-Risk", "High-Risk"))
figs5f = ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Risk_Group, fill = GBM_Subtype)) + scale_fill_manual(values = c(CLS = "indianred3", MES = "seagreen3", PN = "dodgerblue3")) + ylab("Fraction of Samples") + labs(fill = "GBM\nSubtype") + xlab("Risk Group") + scale_y_continuous(breaks = scales::pretty_breaks(n = 10)) + theme_classic() + theme(text = element_text(size = 6),legend.position = "right",legend.justification = "left") + scale_x_productlist(name = "Risk Group")+guides(fill = guide_legend( keywidth = unit(0.5, "lines"), keyheight = unit(0.5, "lines") ))

sorted_sig = surv_sig[order(surv_sig$`Signature Group`), ]
gene_ensembl = sorted_sig$`Ensembl Gene ID`
gene_hgnc = sorted_sig$`HGNC Symbol`
gene_pathway = factor(sorted_sig$`Signature Group`, levels = c("All", "CLS", "MES", "PN"))
temp2 = data.frame(TCGA_CLS = res_gene_tcga_gbm_GSVA_enrich_cls$t_Statistic[match(gene_ensembl, rownames(res_gene_tcga_gbm_GSVA_enrich_cls))], CGGA_CLS = res_gene_cgga_gbm_GSVA_enrich_cls$t_Statistic[match(gene_ensembl, rownames(res_gene_cgga_gbm_GSVA_enrich_cls))], GLASS_CLS = res_gene_glass_gbm_GSVA_enrich_cls$t_Statistic[match(gene_ensembl, rownames(res_gene_glass_gbm_GSVA_enrich_cls))], TCGA_MES = res_gene_tcga_gbm_GSVA_enrich_mes$t_Statistic[match(gene_ensembl, rownames(res_gene_tcga_gbm_GSVA_enrich_mes))], CGGA_MES = res_gene_cgga_gbm_GSVA_enrich_mes$t_Statistic[match(gene_ensembl, rownames(res_gene_cgga_gbm_GSVA_enrich_mes))], GLASS_MES = res_gene_glass_gbm_GSVA_enrich_mes$t_Statistic[match(gene_ensembl, rownames(res_gene_glass_gbm_GSVA_enrich_mes))], TCGA_PN = res_gene_tcga_gbm_GSVA_enrich_pn$t_Statistic[match(gene_ensembl, rownames(res_gene_tcga_gbm_GSVA_enrich_pn))], CGGA_PN = res_gene_cgga_gbm_GSVA_enrich_pn$t_Statistic[match(gene_ensembl, rownames(res_gene_cgga_gbm_GSVA_enrich_pn))], GLASS_PN = res_gene_glass_gbm_GSVA_enrich_pn$t_Statistic[match(gene_ensembl, rownames(res_gene_glass_gbm_GSVA_enrich_pn))])
temp2=as.matrix(temp2)
rownames(temp2) = gene_ensembl
subtemp2 = t(scale(t(temp2)))
colnames(subtemp2)=c("TCGA (CLS)","CGGA (CLS)","GLASS (CLS)","TCGA (MES)","CGGA (MES)","GLASS (MES)","TCGA (PN)","CGGA (PN)","GLASS (PN)")
rownames(subtemp2) = gene_hgnc
row_ha = rowAnnotation(`Signature\nGroup` = gene_pathway, col = list(`Signature\nGroup` = c(All = "black", CLS = "indianred3", MES = "seagreen3", PN = "dodgerblue3")), annotation_legend_param = list(`Signature\nGroup` = list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 5))), show_annotation_name = FALSE, show_legend = TRUE, annotation_name_gp = gpar(fontsize = 6))
col_ha = HeatmapAnnotation(Dataset = c("TCGA", "CGGA", "GLASS", "TCGA", "CGGA", "GLASS", "TCGA", "CGGA", "GLASS"), col = list(Dataset = c(TCGA = "darkorange", CGGA = "darkorchid", GLASS = "royalblue")), annotation_legend_param = list(Dataset = list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 5))), show_annotation_name = FALSE, show_legend = TRUE, annotation_name_gp = gpar(fontsize = 6))
figs5g = ggplotify::as.grob(Heatmap(subtemp2, show_row_names = TRUE, show_column_names = TRUE, left_annotation = row_ha, top_annotation = col_ha, name = "Scaled\nModerated\nt-Statistic", heatmap_legend_param = list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 5), legend_height = unit(2, "cm")), cluster_rows = TRUE, cluster_columns = TRUE, row_split = gene_pathway, row_gap = unit(2, "mm"), row_title_gp = gpar(fontsize = 6), column_names_gp = gpar(fontsize = 5), row_names_gp = gpar(fontsize = 5), rect_gp = gpar(col = "white", lwd = 0.5)))

run_deg_enrich_pipeline = function(cohort_prefix, factors_df, cts_matrix, risk_col, subtype_col = NULL, target_subtype = NULL, batch_var) {
  sub_factors = factors_df[!is.na(factors_df$Diagnosis_Age) & !is.na(factors_df$Sex), ]
  if (!is.null(subtype_col) && !is.null(target_subtype)) { 
    sub_factors = sub_factors[sub_factors[[subtype_col]] == target_subtype, ] 
  }
  sub_factors$Scaled_Diagnosis_Age = scale(sub_factors$Diagnosis_Age)
  sub_cts = cts_matrix[, colnames(cts_matrix) %in% rownames(sub_factors), drop = FALSE]
  sub_factors[, risk_col] = sapply(sub_factors[, risk_col], switch, "High-Risk" = "High", "Low-Risk" = "Low")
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
  if (any(is.na(yi)) || any(is.na(vi)) || any(vi <= 0)) return(NULL)
  res = tryCatch({
    m = rma(yi = yi, vi = vi, method = "REML")
    data.frame(Ensembl_Gene_ID = gene, log2FC = m$beta[1,1], SE = m$se, zval = m$zval, pval = m$pval, I2 = m$I2)
  }, error = function(e) return(NULL))
  return(res)
}

run_meta_subtype = function(dfs) {
  genes = rownames(dfs[[1]])
  out = lapply(genes, run_rma_dge, dfs = dfs) %>% bind_rows()
  out$padj = p.adjust(out$pval, method = "BH")
  return(out)
}

signatures = c("All", "CLS", "MES", "PN")
results_list = list()
for (sig in signatures) {
  r_col = if (sig == "All") "Risk_Group" else paste0("Risk_Group_", sig)
  sub_col = if (sig != "All") "Top_Enriched_GBM_Subtype" else NULL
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
  enrich_combined$P.value = round(log10(enrich_combined$Adjusted.P.value), 1)
  enrich_combined$Term = str_wrap(enrich_combined$Term, width = 40)
  enrich_combined$Sign=factor(enrich_combined$Sign,levels = c("Low-Risk","High-Risk"))
  results_list[[sig]] = enrich_combined
}

fig5e=plotEnrich(results_list[[1]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="darkgrey",low="black",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))
fig5f=plotEnrich(results_list[[2]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="indianred4",low="indianred1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))
fig5g=plotEnrich(results_list[[3]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="seagreen4",low="seagreen1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))
fig5h=plotEnrich(results_list[[4]], showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="dodgerblue4",low="dodgerblue1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))

#########################################################################
#####Assemble Plots#####
#########################################################################
plot1_1=plot_grid(fig1a, labels = c('A'), label_size = 10, rel_widths = c(1),ncol = 1)
plot1_2=plot_grid(fig1b, fig1c, fig1d, labels = c('B', 'C', 'D'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plot1_3=plot_grid(NULL, fig1e, NULL, labels = c('','E',''), label_size = 10, rel_widths = c(0.1, 1, 0.1),ncol = 3)

pdf("Pub_CMP/Fig1.pdf",height=7,width=6.5)
plot_grid("",plot1_1,plot1_2,plot1_3, ncol = 1,rel_heights=c(0.1*4/6*7/9,1.25,0.8,1))
dev.off()

plots1_1=plot_grid(NULL, figs1a, NULL, labels = c('','A',''), label_size = 10, rel_widths = c(0.1, 1, 0.1),ncol = 3)
plots1_2=plot_grid(figs1b, figs1c, labels = c( 'B', 'C'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots1_3=plot_grid(figs1d, figs1e, figs1f, labels = c('D', 'E', 'F'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig1.pdf",height=7,width=6.5)
plot_grid("",plots1_1,plots1_2,plots1_3, ncol = 1,rel_heights=c(0.1,1.25,0.8,1))
dev.off()


plot2_1=plot_grid(fig2a, fig2b, fig2c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/Fig2.pdf",height=3,width=6.5)
plot_grid("",plot2_1, ncol = 1,rel_heights=c(0.1*4/6,1))
dev.off()

plots2_1=plot_grid(figs2a, figs2b, figs2c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig2.pdf",height=3,width=6.5)
plot_grid(1,plots2_1, ncol = 1,rel_heights=c(0.1,1))
dev.off()


plot3_1=plot_grid(fig3a, fig3b, labels = c('A', 'B'), label_size = 10, rel_widths = c(0.85, 1),ncol = 2)
plot3_2=plot_grid(fig3c, fig3d, labels = c('C', 'D'), label_size = 10, rel_widths = c(0.85, 1),ncol = 2)
plot3_3=plot_grid(fig3e, fig3f, labels = c('E', 'F'), label_size = 10, rel_widths = c(0.85, 1),ncol = 2)

pdf("Pub_CMP/Fig3.pdf",height=9,width=6.5)
plot_grid("",plot3_1, plot3_2,plot3_3, ncol = 1,rel_heights=c(0.1,1,1,1))
dev.off()

plots3_1=plot_grid(figs3a, figs3b, figs3c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig3.pdf",height=2.5,width=6.5)
plot_grid("",plots3_1, ncol = 1,rel_heights=c(0.1,1))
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

pdf("Pub_CMP/Fig5.pdf",height=10,width=6.5)
plot_grid("",plot5_1,plot5_2,plot5_3,plot5_4, ncol = 1,rel_heights=c(0.1,1,1,1.5,1.5))
dev.off()

plots5_1=plot_grid(figs5a, figs5b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots5_2=plot_grid(figs5c, figs5d, labels = c('C', 'D'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots5_3=plot_grid(figs5e, figs5f, labels = c('E', 'F'), label_size = 10, rel_widths = c(1,1),ncol = 2)
plots5_4=plot_grid(NULL, figs5g, NULL, labels = c('G', '', ''), label_size = 10, rel_widths = c(0.1,1,0.1),ncol = 3)

pdf("Pub_CMP/SupFig5.pdf",height=10,width=6.5)
plot_grid("",plots5_1,plots5_2,plots5_3,plots5_4, ncol = 1,rel_heights=c(0.1,1.1,1.1,0.75,1.25))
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
tabs_7=read.csv("Pub_CMP/Predicted_GBM_Subtypes.csv")

wb = createWorkbook()
addWorksheet(wb, "Supplemental Table 1")
addWorksheet(wb, "Supplemental Table 2")
addWorksheet(wb, "Supplemental Table 3")
addWorksheet(wb, "Supplemental Table 4")
addWorksheet(wb, "Supplemental Table 5")
addWorksheet(wb, "Supplemental Table 6")
addWorksheet(wb, "Supplemental Table 7")

writeData(wb, "Supplemental Table 1", tabs_1, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 2", tabs_2, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 3", tabs_3, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 4", tabs_4, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 5", tabs_5, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 6", tabs_6, startRow = 1, startCol = 1)
writeData(wb, "Supplemental Table 7", tabs_7, startRow = 1, startCol = 1)

saveWorkbook(wb, file = "Pub_CMP/Supplemental_Tables.xlsx", overwrite = TRUE)

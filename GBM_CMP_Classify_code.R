#####Load libraries#####
options(future.globals.maxSize=6000*1024^2)
library(BiocParallel)
library(caret)
library(car)
library(carSurv)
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
library(limma)
library(magick)
library(matrixStats)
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
enrich_scores_tcga=data.frame(t(gbm_es_tcga))

gbmPar_cgga = gsvaParam(cve_gene_gbmlgg_cgga, c(molecular_signature),maxDiff = T)
gbm_es_cgga = gsva(gbmPar_cgga)
enrich_scores_cgga=data.frame(t(gbm_es_cgga))

gbmPar_glass = gsvaParam(cve_gene_gbmlgg_glass, c(molecular_signature),maxDiff = T)
gbm_es_glass = gsva(gbmPar_glass)
enrich_scores_glass=data.frame(t(gbm_es_glass))

enrich_scores=rbind(enrich_scores_tcga,enrich_scores_cgga,enrich_scores_glass)
colnames(enrich_scores)=paste0("GSVA_",colnames(enrich_scores))
cutoff=c(0.1,0.06,0.03)
labels=sapply(apply(t(enrich_scores), MARGIN = 2, which.max), switch, "1" = "CLS", "2" = "MES", "3" = "PN", USE.NAMES = F)

write.csv(data.frame(Sample_ID=rownames(enrich_scores),enrich_scores,Top_Enriched_GBM_Subtype=labels),"Pub_CMP/Glioblastoma_Subtype_Info.csv",row.names = F)

factors_gbmlgg_tcga2=cbind(factors_gbmlgg_tcga,data.frame(enrich_scores,Top_Enriched_GBM_Subtype=labels)[rownames(enrich_scores) %in% rownames(factors_gbmlgg_tcga),])
factors_gbmlgg_cgga2=cbind(factors_gbmlgg_cgga,data.frame(enrich_scores,Top_Enriched_GBM_Subtype=labels)[rownames(enrich_scores) %in% rownames(factors_gbmlgg_cgga),])
factors_gbmlgg_glass2=cbind(factors_gbmlgg_glass,data.frame(enrich_scores,Top_Enriched_GBM_Subtype=labels)[rownames(enrich_scores) %in% rownames(factors_gbmlgg_glass),])

column_ha = HeatmapAnnotation(
  `GBM\nSubtype`=cbind(`GSVA`=as.character(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype),
                           `Zakharova et al.`=as.character(factors_gbmlgg_tcga2$Zakharova_2022_GBM_Subtype),
                           `Song et al.`=as.character(factors_gbmlgg_tcga2$Song_2024_GBM_Subtype),
                           `Wang et al.`=as.character(factors_gbmlgg_tcga2$Wang_2017_GBM_Subtype)),
  col = list(`GBM\nSubtype` = c(CLS="indianred3", MES="seagreen3", PN="dodgerblue3", `N/A`="white", NEU="orange")),
  annotation_legend_param = list(`GBM\nSubtype` = list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 5))),
  annotation_name_gp = gpar(fontsize = 6)
  )
temp=enrich_scores[rownames(enrich_scores) %in% rownames(factors_gbmlgg_tcga),c(1:3)]
colnames(temp)=c("CLS","MES","PN")
fig1a=ggplotify::as.grob(Heatmap(t(temp),show_column_names=F,top_annotation=packLegend(column_ha),name="GSVA\nEnrichment\nScore",heatmap_legend_param = list(title_gp = gpar(fontsize = 6),labels_gp = gpar(fontsize = 5)), row_names_gp = gpar(fontsize = 6)))


figs1a=ggplot(melt(round(cor(enrich_scores[rownames(enrich_scores) %in% c(rownames(factors_gbmlgg_tcga),rownames(factors_gbmlgg_cgga),rownames(factors_gbmlgg_glass)),],method = "spearman"),2)), aes(Var2, Var1, fill = value))+geom_tile(color = "white")+labs(x ="GSVA Enrichment Score", y = "GSVA Enrichment Score")+scale_fill_gradient2(low = "cadetblue2", high = "orangered2", mid = "white", midpoint = 0, limit = c(-1,1), space = "Lab", name="Spearman\nCorrelation") +  scale_y_discrete(labels=c("CLS","MES","PN")) + scale_x_discrete(labels=c("CLS","MES","PN"))+theme_minimal()+ coord_fixed() + geom_text(aes(Var2, Var1, label = value), color = "black", size = 2) + theme(panel.grid.major = element_blank(), panel.border = element_blank(), panel.background = element_blank(), axis.ticks = element_blank(),legend.position = "top",legend.justification = "left", legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.75, "lines"),legend.title = element_text(margin = margin(r = 25)),text = element_text(size = 6),legend.margin=margin(c(0,0,0,-25)))

figs1b=ggplot(rbind(factors_gbmlgg_tcga2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")],factors_gbmlgg_cgga2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")],factors_gbmlgg_glass2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")]), aes(x=GSVA_CLS))+geom_density(alpha=1,fill="indianred3")+theme_classic()+theme(text = element_text(size = 6))+xlab("CLS GSVA Score")+ylab("Density")
figs1c=ggplot(rbind(factors_gbmlgg_tcga2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")],factors_gbmlgg_cgga2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")],factors_gbmlgg_glass2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")]), aes(x=GSVA_MES))+geom_density(alpha=1,fill="seagreen3")+theme_classic()+theme(text = element_text(size = 6))+xlab("MES GSVA Score")+ylab("Density")
figs1d=ggplot(rbind(factors_gbmlgg_tcga2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")],factors_gbmlgg_cgga2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")],factors_gbmlgg_glass2[,c("GSVA_CLS","GSVA_MES","GSVA_PN")]), aes(x=GSVA_PN))+geom_density(alpha=1,fill="dodgerblue3")+theme_classic()+theme(text = element_text(size = 6))+xlab("PN GSVA Score")+ylab("Density")

#################################################
#####Survival (Bulk GBM)#######
#################################################
temp=rbind(data.frame(Dataset="TCGA",factors_gbmlgg_tcga2[factors_gbmlgg_tcga2$Recurrence_Status=="Primary"&factors_gbmlgg_tcga2$Dropped_Sample==F,c("Top_Enriched_GBM_Subtype","GSVA_CLS","GSVA_MES","GSVA_PN","Diagnosis_Age","Sex","OS","OS_Time")]),data.frame(Dataset="CGGA",factors_gbmlgg_cgga2[factors_gbmlgg_cgga2$Recurrence_Status=="Primary"&factors_gbmlgg_cgga2$Dropped_Sample==F,c("Top_Enriched_GBM_Subtype","GSVA_CLS","GSVA_MES","GSVA_PN","Diagnosis_Age","Sex","OS","OS_Time")]),data.frame(Dataset="GLASS",factors_gbmlgg_glass2[factors_gbmlgg_glass2$Recurrence_Status=="Primary"&factors_gbmlgg_glass2$Dropped_Sample==F,c("Top_Enriched_GBM_Subtype","GSVA_CLS","GSVA_MES","GSVA_PN","Diagnosis_Age","Sex","OS")],OS_Time=30.417*factors_gbmlgg_glass2[factors_gbmlgg_glass2$Recurrence_Status=="Primary"&factors_gbmlgg_glass2$Dropped_Sample==F,c("OS_Time_Months")]))

fit1=survfit(Surv(OS_Time/30.417, OS) ~ Top_Enriched_GBM_Subtype, data = temp)
fig3a=(ggsurvplot(fit1,legend.title = "GBM\nSubtype",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, conf.int = F,palette = c("indianred3","seagreen3","dodgerblue3"),legend.labs=c("CLS", "MES", "PN"),pval.coord = c(30, 0.5),test.for.trend = T,xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="GBM\nSubtype", nrow = 1, byrow = TRUE))

fit1=survfit(Surv(OS_Time/30.417, OS) ~ Top_Enriched_GBM_Subtype, data = temp[temp$Dataset=="TCGA",])
figs3a=(ggsurvplot(fit1,legend.title = "GBM\nSubtype",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, conf.int = F,palette = c("indianred3","seagreen3","dodgerblue3"),legend.labs=c("CLS", "MES", "PN"),pval.coord = c(30, 0.5),test.for.trend = T,xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="GBM\nSubtype", nrow = 2, byrow = TRUE))

fit1=survfit(Surv(OS_Time/30.417, OS) ~ Top_Enriched_GBM_Subtype, data = temp[temp$Dataset=="CGGA",])
figs3b=(ggsurvplot(fit1,legend.title = "GBM\nSubtype",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, conf.int = F,palette = c("indianred3","seagreen3","dodgerblue3"),legend.labs=c("CLS", "MES", "PN"),pval.coord = c(30, 0.5),test.for.trend = T,xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="GBM\nSubtype", nrow = 2, byrow = TRUE))

fit1=survfit(Surv(OS_Time/30.417, OS) ~ Top_Enriched_GBM_Subtype, data = temp[temp$Dataset=="GLASS",])
figs3c=(ggsurvplot(fit1,legend.title = "GBM\nSubtype",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, conf.int = F,palette = c("indianred3","seagreen3","dodgerblue3"),legend.labs=c("CLS", "MES", "PN"),pval.coord = c(30, 0.5),test.for.trend = T,xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="GBM\nSubtype", nrow = 2, byrow = TRUE))

fit2 = summary(coxph(Surv(OS_Time/30.417, OS) ~ Top_Enriched_GBM_Subtype+Sex+Diagnosis_Age+strata(Dataset), data = temp))
df=data.frame(GBM_Subtype=c("CLS","MES","PN"),HR=c(1,fit2$coefficients[,2][1:2]),lower_CI=c(1,fit2$conf.int[,3][1:2]),upper_CI=c(1,fit2$conf.int[,4][1:2]),pval=c(1,fit2$coefficients[,5][1:2]))
df$GBM_Subtype=paste0(df$GBM_Subtype, " (HR=",round(df$HR,2),")\n(",round(df$lower_CI,2),"-",round(df$upper_CI,2),")")
df$GBM_Subtype[1]="CLS (Reference)"
fig3b=ggplot(df, aes(x = factor(GBM_Subtype,levels=rev(unique(GBM_Subtype))), y = HR, ymin = lower_CI, ymax = upper_CI)) + geom_pointrange(size = 0.5) + geom_hline(yintercept = 1, linetype = "dashed", color = "red") + coord_flip() + scale_y_log10(breaks = c(0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5)) + labs( x = "GBM Subtype", y = "Hazard Ratio (95% CI)") + theme_classic() + theme(panel.grid.minor = element_blank(), axis.text.y = element_text(hjust = 1),text = element_text(size = 6))

fit2 = summary(coxph(Surv(OS_Time/30.417, OS) ~ GSVA_CLS+GSVA_MES+GSVA_PN+Sex+Diagnosis_Age+strata(Dataset), data = temp))
df=data.frame(GBM_Subtype=c("CLS","MES","PN"),HR=c(fit2$coefficients[,2][1:3]),lower_CI=c(fit2$conf.int[,3][1:3]),upper_CI=c(fit2$conf.int[,4][1:3]),pval=c(fit2$coefficients[,5][1:3]))
df$GBM_Subtype=paste0(df$GBM_Subtype, " (HR=",round(df$HR,2),")\n(",round(df$lower_CI,2),"-",round(df$upper_CI,2),")")
figs3d=ggplot(df, aes(x = factor(GBM_Subtype,levels=rev(unique(GBM_Subtype))), y = HR, ymin = lower_CI, ymax = upper_CI)) + geom_pointrange(size = 0.5) + geom_hline(yintercept = 1, linetype = "dashed", color = "red") + coord_flip() + scale_y_log10(breaks = c(0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7)) + labs( x = "GBM Subtype", y = "Hazard Ratio (95% CI)") + theme_classic() + theme(panel.grid.minor = element_blank(), axis.text.y = element_text(hjust = 1),text = element_text(size = 6))

sub_factors_gbmlgg_tcga2=factors_gbmlgg_tcga2[factors_gbmlgg_tcga2$Recurrence_Status=="Primary",] %>% drop_na(OS_Time)
sub_factors_gbmlgg_tcga2[,c(15,16)]=sapply(sub_factors_gbmlgg_tcga2[,c(15,16)],as.numeric)

temp_cls=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Zakharova_2022_GBM_Subtype=="CLS",c("OS","OS_Time")]),
               data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Song_2024_GBM_Subtype=="CLS",c("OS","OS_Time")]),
               data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Wang_2017_GBM_Subtype=="CLS",c("OS","OS_Time")]),
               data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="CLS",c("OS","OS_Time")]))

temp_mes=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Zakharova_2022_GBM_Subtype=="MES",c("OS","OS_Time")]),
              data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Song_2024_GBM_Subtype=="MES",c("OS","OS_Time")]),
              data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Wang_2017_GBM_Subtype=="MES",c("OS","OS_Time")]),
              data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="MES",c("OS","OS_Time")]))

temp_pn=rbind(data.frame(Annotation="Zakharova\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Zakharova_2022_GBM_Subtype=="PN",c("OS","OS_Time")]),
              data.frame(Annotation="Song\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Song_2024_GBM_Subtype=="PN",c("OS","OS_Time")]),
              data.frame(Annotation="Wang\net al.",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Wang_2017_GBM_Subtype=="PN",c("OS","OS_Time")]),
              data.frame(Annotation="GSVA",sub_factors_gbmlgg_tcga2[sub_factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="PN",c("OS","OS_Time")]))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_cls)
fig1e=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("GSVA","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_mes)
fig1f=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("GSVA","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

fit= survfit(Surv(OS_Time/30.417, OS) ~ Annotation, data = temp_pn)
fig1g=(ggsurvplot(fit,legend.title = "Annotation",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, test.for.trend = T, conf.int = F,palette = c("black","red","blue","green"),legend.labs=c("GSVA","Song\net al.","Wang\net al.","Zakharova\net al."),pval.coord = c(30, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")+guides(colour=guide_legend(title="Annotation", nrow = 2, byrow = TRUE))

#################################################
#####limma DEGs (Bulk GBM)#######
#################################################
sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga2[!is.na(factors_gbmlgg_tcga2$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga2$Sex),]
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


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga2[factors_gbmlgg_tcga2$Zakharova_2022_GBM_Subtype %in% c("PN","MES","CLS") & !is.na(factors_gbmlgg_tcga2$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga2$Sex),]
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


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga2[factors_gbmlgg_tcga2$Song_2024_GBM_Subtype %in% c("PN","MES","CLS") & !is.na(factors_gbmlgg_tcga2$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga2$Sex),]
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


sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga2[factors_gbmlgg_tcga2$Wang_2017_GBM_Subtype %in% c("PN","MES","CLS") & !is.na(factors_gbmlgg_tcga2$Diagnosis_Age) & !is.na(factors_gbmlgg_tcga2$Sex),]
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


sub_factors_gbmlgg_cgga=factors_gbmlgg_cgga2[!is.na(factors_gbmlgg_cgga2$Diagnosis_Age) & !is.na(factors_gbmlgg_cgga2$Sex),]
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


sub_factors_gbmlgg_glass=factors_gbmlgg_glass2[!is.na(factors_gbmlgg_glass2$Diagnosis_Age) & !is.na(factors_gbmlgg_glass2$Sex),]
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
fig2a=grp_meta_cls %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="indianred3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "indianred3",combmatrix.panel.line.color = "indianred3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_meta_mes=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_mes$padj<0.05,res_gene_cgga_gbm_GSVA_enrich_mes$padj<0.05,res_gene_glass_gbm_GSVA_enrich_mes$padj<0.05)))
colnames(x_meta_mes)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_mes)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_GSVA_enrich_mes$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_GSVA_enrich_mes$padj<0.05)[2]), " DEGs"))
grp_meta_mes=x_meta_mes %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig2c=grp_meta_mes %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="seagreen3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "seagreen3",combmatrix.panel.line.color = "seagreen3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

x_meta_pn=data.frame(t(data.frame(res_gene_tcga_gbm_GSVA_enrich_pn$padj<0.05,res_gene_cgga_gbm_GSVA_enrich_pn$padj<0.05,res_gene_glass_gbm_GSVA_enrich_pn$padj<0.05)))
colnames(x_meta_pn)=rownames(dge_gene_gbmlgg_tcga)
rownames(x_meta_pn)=c(paste0("TCGA: ",paste0(table(res_gene_tcga_gbm_GSVA_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("CGGA: ",paste0(table(res_gene_cgga_gbm_GSVA_enrich_pn$padj<0.05)[2]), " DEGs"), paste0("GLASS: ",paste0(table(res_gene_glass_gbm_GSVA_enrich_pn$padj<0.05)[2]), " DEGs"))
grp_meta_pn=x_meta_pn %>% as_tibble(rownames = "Annotation") %>% gather(Gene, Member, -Annotation) %>%filter(Member) %>% dplyr::select(-Member) %>% group_by(Gene) %>% dplyr::summarize(Annotation = list(Annotation))
fig2e=grp_meta_pn %>% ggplot(aes(x = Annotation))+scale_x_upset(n_intersections = 7)+geom_bar(fill="dodgerblue3")+xlab("")+ylab("# of Intersecting DEGs")+theme_classic()+ theme(text = element_text(size = 6), axis.text.y=element_text(size = 6),legend.position="none")+theme_combmatrix(combmatrix.panel.point.color.fill = "dodgerblue3",combmatrix.panel.line.color = "dodgerblue3",combmatrix.label.height = unit(2,"lines"),combmatrix.label.make_space = T,combmatrix.panel.point.size = 1,combmatrix.panel.line.size = 0.3)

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
fig2b=plotEnrich(enrich_gbmlgg_CLS, showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="indianred4",low="indianred1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))

enrich_gbmlgg_MES_up=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_mes[,colSums(x_meta_mes)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_mes[res_gene_tcga_gbm_GSVA_enrich_mes$log2FC>0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_MES_down=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_mes[,colSums(x_meta_mes)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_mes[res_gene_tcga_gbm_GSVA_enrich_mes$log2FC<0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_MES=rbind(data.frame(head(enrich_gbmlgg_MES_up[[1]][order(enrich_gbmlgg_MES_up[[1]]$P.value),],7),Sign="Upregulated"),data.frame(head(enrich_gbmlgg_MES_down[[1]][order(enrich_gbmlgg_MES_down[[1]]$P.value),],7),Sign="Downregulated"))
enrich_gbmlgg_MES$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_MES$Term)
enrich_gbmlgg_MES$Adjusted.P.value=signif(enrich_gbmlgg_MES$Adjusted.P.value,2)
enrich_gbmlgg_MES$P.value=signif(log10(enrich_gbmlgg_MES$Adjusted.P.value),1)
enrich_gbmlgg_MES$Term=str_wrap(enrich_gbmlgg_MES$Term, width = 40)
fig2d=plotEnrich(enrich_gbmlgg_MES, showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="seagreen4",low="seagreen1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))

enrich_gbmlgg_PN_up=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_pn[,colSums(x_meta_pn)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_pn[res_gene_tcga_gbm_GSVA_enrich_pn$log2FC>0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_PN_down=enrichr(gene=gene_labels[gene_labels$Ensembl_Gene_ID %in% unique(colnames(x_meta_pn[,colSums(x_meta_pn)==3])) & gene_labels$Ensembl_Gene_ID %in% rownames(res_gene_tcga_gbm_GSVA_enrich_pn[res_gene_tcga_gbm_GSVA_enrich_pn$log2FC<0,]),]$HGNC_Symbol, dbs)
gc()
enrich_gbmlgg_PN=rbind(data.frame(head(enrich_gbmlgg_PN_up[[1]][order(enrich_gbmlgg_PN_up[[1]]$P.value),],7),Sign="Upregulated"),data.frame(head(enrich_gbmlgg_PN_down[[1]][order(enrich_gbmlgg_PN_down[[1]]$P.value),],7),Sign="Downregulated"))
enrich_gbmlgg_PN$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_PN$Term)
enrich_gbmlgg_PN$Adjusted.P.value=signif(enrich_gbmlgg_PN$Adjusted.P.value,2)
enrich_gbmlgg_PN$P.value=signif(log10(enrich_gbmlgg_PN$Adjusted.P.value),1)
enrich_gbmlgg_PN$Term=str_wrap(enrich_gbmlgg_PN$Term, width = 40)
fig2f=plotEnrich(enrich_gbmlgg_PN, showTerms = 14, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+ facet_grid(.~Sign)+scale_fill_continuous(high="dodgerblue4",low="dodgerblue1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(),legend.position = "bottom",legend.justification = "left",legend.key.width  = unit(0.75, "lines"),legend.key.height = unit(0.4, "lines"),legend.margin=margin(c(0,0,0,-25)))+ guides(fill=guide_colourbar(title="Log10 Adjusted\np-value"))


enrich_gbmlgg_CLS=data.frame(head(enrich_gbmlgg_CLS_up[[2]][order(enrich_gbmlgg_CLS_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],7),Sign="Upregulated")
enrich_gbmlgg_CLS$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_CLS$Term)
enrich_gbmlgg_CLS$Adjusted.P.value=signif(enrich_gbmlgg_CLS$Adjusted.P.value,2)
enrich_gbmlgg_CLS$P.value=round(log10(enrich_gbmlgg_CLS$Adjusted.P.value),1)
enrich_gbmlgg_CLS$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_CLS$Term), width = 30)
figs2a=plotEnrich(enrich_gbmlgg_CLS, showTerms = 7, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="indianred4",low="indianred1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

enrich_gbmlgg_MES=data.frame(head(enrich_gbmlgg_MES_up[[2]][order(enrich_gbmlgg_MES_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],7),Sign="Upregulated")
enrich_gbmlgg_MES$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_MES$Term)
enrich_gbmlgg_MES$Adjusted.P.value=signif(enrich_gbmlgg_MES$Adjusted.P.value,2)
enrich_gbmlgg_MES$P.value=round(log10(enrich_gbmlgg_MES$Adjusted.P.value),1)
enrich_gbmlgg_MES$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_MES$Term), width = 30)
figs2b=plotEnrich(enrich_gbmlgg_MES, showTerms = 7, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="seagreen4",low="seagreen1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

enrich_gbmlgg_PN=data.frame(head(enrich_gbmlgg_PN_up[[2]][order(enrich_gbmlgg_PN_up[[2]]$P.value),] %>% .[grepl("Human",.$Term) & grepl("Cortex|Brain",.$Term),],7),Sign="Upregulated")
enrich_gbmlgg_PN$Term=sub('(.*)\\s\\(.*', '\\1',enrich_gbmlgg_PN$Term)
enrich_gbmlgg_PN$Adjusted.P.value=signif(enrich_gbmlgg_PN$Adjusted.P.value,2)
enrich_gbmlgg_PN$P.value=round(log10(enrich_gbmlgg_PN$Adjusted.P.value),1)
enrich_gbmlgg_PN$Term=str_wrap(gsub(" Human","",enrich_gbmlgg_PN$Term), width = 30)
figs2c=plotEnrich(enrich_gbmlgg_PN, showTerms = 7, numChar = 100,xlab="Enriched Terms",ylab="Gene Count",orderBy = "P.value")+theme_classic()+scale_fill_continuous(high="dodgerblue4",low="dodgerblue1",labels = scales::label_number(accuracy = 1))+ theme(text = element_text(size = 6), plot.title = element_blank(), legend.position = "bottom", legend.justification = "left", legend.box.just = "left", legend.margin = margin(t = -5, r = 0, b = 0, l = -35), legend.box.margin = margin(0, 0, 0, 0), legend.key.width  = unit(0.75, "lines"), legend.key.height = unit(0.4, "lines"))+ guides(fill=guide_colourbar(title="Log10\nAdjusted\np-value"))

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

x=as.matrix(t(cve_gene_gbmlgg_cgga[,colnames(cve_gene_gbmlgg_cgga) %in% rownames(factors_gbmlgg_cgga2)]))
y=factor(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype)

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


temp_pr_cls_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_rf[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_rf[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_rf[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_cls_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = tcga_xgb[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = cgga_xgb[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="CLS",1], scores.class1 = glass_xgb[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="CLS",1], curve = TRUE))
plot_pr_cls_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_cls_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4a_1=ggplot(plot_pr_cls_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_lasso[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_lasso[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_lasso[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_2=ggplot(plot_pr_cls_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_ridge[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_ridge[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_ridge[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_3=ggplot(plot_pr_cls_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_glm_elasticnet[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_4=ggplot(plot_pr_cls_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_rf[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_rf[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_rf[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4a_5=ggplot(plot_pr_cls_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_cls_xgb[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_cls_xgb[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_cls_xgb[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))


temp_roc_cls_glm_lasso=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_lasso[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_lasso[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_lasso[,-1]),levels = c(1,0)))
temp_roc_cls_glm_ridge=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_ridge[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_ridge[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_ridge[,-1]),levels = c(1,0)))
temp_roc_cls_glm_elasticnet=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_glm_elasticnet[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_glm_elasticnet[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_glm_elasticnet[,-1]),levels = c(1,0)))
temp_roc_cls_rf=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_rf[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_rf[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_rf[,-1]),levels = c(1,0)))
temp_roc_cls_xgb=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(tcga_xgb[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(cgga_xgb[,-1]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=1,"MES"=0,"PN"=0),predictor = rowSums(glass_xgb[,-1]),levels = c(1,0)))

figs4a_1=ggroc(temp_roc_cls_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_lasso[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_lasso[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_lasso[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_2=ggroc(temp_roc_cls_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_ridge[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_ridge[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_ridge[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_3=ggroc(temp_roc_cls_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_glm_elasticnet[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_glm_elasticnet[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_glm_elasticnet[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_4=ggroc(temp_roc_cls_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_rf[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_rf[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_rf[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4a_5=ggroc(temp_roc_cls_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_cls_xgb[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_cls_xgb[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_cls_xgb[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))


temp_pr_mes_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_rf[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_rf[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_rf[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_mes_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = tcga_xgb[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = cgga_xgb[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="MES",2], scores.class1 = glass_xgb[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="MES",2], curve = TRUE))
plot_pr_mes_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_mes_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4b_1=ggplot(plot_pr_mes_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_lasso[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_lasso[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_lasso[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_2=ggplot(plot_pr_mes_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_ridge[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_ridge[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_ridge[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_3=ggplot(plot_pr_mes_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_glm_elasticnet[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_4=ggplot(plot_pr_mes_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_rf[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_rf[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_rf[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4b_5=ggplot(plot_pr_mes_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_mes_xgb[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_mes_xgb[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_mes_xgb[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))


temp_roc_mes_glm_lasso=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_lasso[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_lasso[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_lasso[,-2]),levels = c(1,0)))
temp_roc_mes_glm_ridge=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_ridge[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_ridge[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_ridge[,-2]),levels = c(1,0)))
temp_roc_mes_glm_elasticnet=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_glm_elasticnet[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_glm_elasticnet[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_glm_elasticnet[,-2]),levels = c(1,0)))
temp_roc_mes_rf=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_rf[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_rf[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_rf[,-2]),levels = c(1,0)))
temp_roc_mes_xgb=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(tcga_xgb[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(cgga_xgb[,-2]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=1,"PN"=0),predictor = rowSums(glass_xgb[,-2]),levels = c(1,0)))

figs4b_1=ggroc(temp_roc_mes_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_lasso[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_lasso[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_lasso[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_2=ggroc(temp_roc_mes_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_ridge[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_ridge[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_ridge[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_3=ggroc(temp_roc_mes_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_glm_elasticnet[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_glm_elasticnet[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_glm_elasticnet[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_4=ggroc(temp_roc_mes_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_rf[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_rf[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_rf[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4b_5=ggroc(temp_roc_mes_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_mes_xgb[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_mes_xgb[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_mes_xgb[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))


temp_pr_pn_glm_lasso=list(pr.curve(scores.class0 = tcga_glm_lasso[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_lasso[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_lasso[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_lasso[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_glm_lasso[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_glm_lasso[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_glm_lasso = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_lasso[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_glm_ridge=list(pr.curve(scores.class0 = tcga_glm_ridge[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_ridge[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_ridge[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_ridge[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_glm_ridge[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_glm_ridge[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_glm_ridge = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_ridge[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_glm_elasticnet=list(pr.curve(scores.class0 = tcga_glm_elasticnet[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_glm_elasticnet[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_glm_elasticnet[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_glm_elasticnet[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_glm_elasticnet[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_glm_elasticnet[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_glm_elasticnet = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_glm_elasticnet[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_rf=list(pr.curve(scores.class0 = tcga_rf[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_rf[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_rf[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_rf[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_rf[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_rf[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_rf = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_rf[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))
temp_pr_pn_xgb=list(pr.curve(scores.class0 = tcga_xgb[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = tcga_xgb[factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = cgga_xgb[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = cgga_xgb[factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE), pr.curve(scores.class0 = glass_xgb[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype=="PN",3], scores.class1 = glass_xgb[factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype!="PN",3], curve = TRUE))
plot_pr_pn_xgb = bind_rows(lapply(1:3, function(i){curve = temp_pr_pn_xgb[[i]]$curve; data.frame(Recall = curve[,1], Precision = curve[,2], Class = (c("TCGA", "CGGA", "GLASS"))[i])}))

fig4c_1=ggplot(plot_pr_pn_glm_lasso, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Lasso GLM)") + xlab("Recall (Lasso GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_lasso[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_lasso[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_lasso[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_2=ggplot(plot_pr_pn_glm_ridge, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Ridge GLM)") + xlab("Recall (Ridge GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_ridge[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_ridge[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_ridge[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_3=ggplot(plot_pr_pn_glm_elasticnet, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Elastic Net GLM)") + xlab("Recall (Elastic Net GLM)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_glm_elasticnet[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_4=ggplot(plot_pr_pn_rf, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (Random Forest)") + xlab("Recall (Random Forest)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_rf[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_rf[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_rf[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
fig4c_5=ggplot(plot_pr_pn_xgb, aes(x=Recall, y=Precision, color=factor(Class,levels=unique(Class)))) + geom_line(size=0.5) + theme_classic() + ylab("Precision (XGBoost)") + xlab("Recall (XGBoost)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUPRC=",signif(temp_pr_pn_xgb[[1]]$auc.davis.goadrich,2),")"),paste0("CGGA (AUPRC=",signif(temp_pr_pn_xgb[[2]]$auc.davis.goadrich,2),")"),paste0("GLASS (AUPRC=",signif(temp_pr_pn_xgb[[3]]$auc.davis.goadrich,2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.425, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))


temp_roc_pn_glm_lasso=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_lasso[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_lasso[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_lasso[,-3]),levels = c(1,0)))
temp_roc_pn_glm_ridge=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_ridge[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_ridge[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_ridge[,-3]),levels = c(1,0)))
temp_roc_pn_glm_elasticnet=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_glm_elasticnet[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_glm_elasticnet[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_glm_elasticnet[,-3]),levels = c(1,0)))
temp_roc_pn_rf=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_rf[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_rf[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_rf[,-3]),levels = c(1,0)))
temp_roc_pn_xgb=list(roc(sapply(factors_gbmlgg_tcga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(tcga_xgb[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_cgga2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(cgga_xgb[,-3]),levels = c(1,0)),roc(sapply(factors_gbmlgg_glass2$Top_Enriched_GBM_Subtype, switch,"CLS"=0,"MES"=0,"PN"=1),predictor = rowSums(glass_xgb[,-3]),levels = c(1,0)))

figs4c_1=ggroc(temp_roc_pn_glm_lasso)+theme_classic()+ylab("Sensitivity (Lasso GLM)")+xlab("Specificity (Lasso GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_lasso[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_lasso[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_lasso[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_2=ggroc(temp_roc_pn_glm_ridge)+theme_classic()+ylab("Sensitivity (Ridge GLM)")+xlab("Specificity (Ridge GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_ridge[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_ridge[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_ridge[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_3=ggroc(temp_roc_pn_glm_elasticnet)+theme_classic()+ylab("Sensitivity (Elastic Net GLM)")+xlab("Specificity (Elastic Net GLM)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_glm_elasticnet[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_glm_elasticnet[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_glm_elasticnet[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_4=ggroc(temp_roc_pn_rf)+theme_classic()+ylab("Sensitivity (Random Forest)")+xlab("Specificity (Random Forest)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_rf[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_rf[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_rf[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))
figs4c_5=ggroc(temp_roc_pn_xgb)+theme_classic()+ylab("Sensitivity (XGBoost)")+xlab("Specificity (XGBoost)")+labs(color = "Dataset")+scale_color_manual(labels = c(paste0("TCGA (AUROC=",signif(temp_roc_pn_xgb[[1]]$auc[1],2),")"),paste0("CGGA (AUROC=",signif(temp_roc_pn_xgb[[2]]$auc[1],2),")"),paste0("GLASS (AUROC=",signif(temp_roc_pn_xgb[[3]]$auc[1],2),")")), values = c("darkorange","darkviolet","darkcyan"))+theme(legend.position = c(0.525, 0.425))+theme(text = element_text(size = 6),legend.key.height = unit(0.5, "lines"),legend.background = element_rect(fill = NA, colour = NA))


factors_gbmlgg_tcga2$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=apply(tcga_glm_elasticnet, 1, function(x) { colnames(tcga_glm_elasticnet)[which.max(x)] })
factors_gbmlgg_cgga2$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=apply(cgga_glm_elasticnet, 1, function(x) { colnames(cgga_glm_elasticnet)[which.max(x)] })
factors_gbmlgg_glass2$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=apply(glass_glm_elasticnet, 1, function(x) { colnames(glass_glm_elasticnet)[which.max(x)] })


temp_data=rbind(data.frame(Sample_ID=rownames(factors_gbmlgg_tcga2),Dataset="TCGA",tcga_glm_elasticnet,Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=factors_gbmlgg_tcga2$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype),
                data.frame(Sample_ID=rownames(factors_gbmlgg_cgga2),Dataset="CGGA",cgga_glm_elasticnet,Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=factors_gbmlgg_cgga2$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype),
                data.frame(Sample_ID=rownames(factors_gbmlgg_glass2),Dataset="GLASS",glass_glm_elasticnet,Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype=factors_gbmlgg_glass2$Predicted_GLM_ElasticNet_Top_Enriched_GBM_Subtype))
write.csv(temp_data,"Pub_CMP/Predicted_GBM_Subtypes.csv",row.names = F)

temp_coef=rbind(data.frame(GBM_Subtype="CLS",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$CLS),Estimate=coef(cvfit_glm_elasticnet)$CLS),
                data.frame(GBM_Subtype="MES",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$MES),Estimate=coef(cvfit_glm_elasticnet)$MES),
                data.frame(GBM_Subtype="PN",Ensembl_Gene_ID=names(coef(cvfit_glm_elasticnet)$PN),Estimate=coef(cvfit_glm_elasticnet)$PN))
temp_coef$id=1:nrow(temp_coef)
temp_coef=(merge(temp_coef,gene_labels,by="Ensembl_Gene_ID",all.x=T) %>% .[order(.$id),])[c(2,1,5,6,3)]
temp_coef[temp_coef$Ensembl_Gene_ID=="(Intercept)",]$HGNC_Symbol="(Intercept)"
temp_coef[temp_coef$Ensembl_Gene_ID=="(Intercept)",]$Entrez_Gene_ID="(Intercept)"
write.csv(temp_coef,"Pub_CMP/GBM_Subtype_Coefficients.csv",row.names = F)

#################################################################
#####Gene Survival Signature (Bulk GBM)#####
#################################################################
car_stable_filter = function(x, y, threshold) {
  library(carSurv)
  library(caret)
  nzv = nearZeroVar(x)
  if (length(nzv) > 0) x = x[, -nzv, drop=FALSE]
  k = 3
  idx = sample(rep(1:k, length.out=nrow(x)))
  score_list = vector("list", k)
  for (i in 1:k) {
    xi = x[idx != i, , drop=FALSE]
    yi = y[idx != i, , drop=FALSE]
    score_list[[i]] = carSurvScore(yi[,1], yi[,2], xi, denom="sum_w")
  }
  mean_scores = Reduce("+", score_list) / k
  selected = carVarSelect(mean_scores, method="fndr", threshold=threshold)
  selected
}

sub_factors_gbmlgg_tcga=factors_gbmlgg_tcga2[factors_gbmlgg_tcga2$Recurrence_Status=="Primary",] %>% drop_na(OS_Time)
sub_factors_gbmlgg_cgga=factors_gbmlgg_cgga2[factors_gbmlgg_cgga2$Recurrence_Status=="Primary",] %>% drop_na(OS_Time)
sub_factors_gbmlgg_glass=factors_gbmlgg_glass2[factors_gbmlgg_glass2$Recurrence_Status=="Primary",] %>% drop_na(OS_Time_Months)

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


x=as.matrix(t(cve_gene_gbmlgg_tcga_subset))
y=as.matrix(sub_factors_gbmlgg_tcga[,c(16,15)])
colnames(y)=c("time","status")
cvfit_surv=nestcv.glmnet(y = y, x = x, family = "cox", cv.cores = 10, alphaSet=1,n_outer_folds = 5,n_inner_folds = 5,filterFUN = car_stable_filter, filter_options = list(threshold=0.8))

saveRDS(cvfit_surv,"Pub_CMP/GBM_GLM_Cox_Lasso_Survival_Predictor.rds")

surv=head(data.frame(Ensembl_Gene_ID=rownames(cvfit_surv$final_coef),Coefficient=cvfit_surv$final_coef[,c(1)]) %>% .[order(-abs(.$Coefficient)),],7)
surv=(merge(surv,gene_labels,by="Ensembl_Gene_ID")[,c(1,3,4,2)] %>% .[order(-abs(.$Coefficient)),])

sub_factors_gbmlgg_tcga$All_Surv=colSums(sweep(cve_gene_gbmlgg_tcga_subset[match(surv$Ensembl_Gene_ID,rownames(cve_gene_gbmlgg_tcga_subset)),],1,surv$Coefficient,FUN="*"))
sub_factors_gbmlgg_tcga$Risk_Group="Assign"
sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$All_Surv>=surv_cutpoint(data = sub_factors_gbmlgg_tcga, time = "OS_Time", event = "OS", variables = "All_Surv", minprop = 0.25)$cutpoint$cutpoint,]$Risk_Group="High-Risk"
sub_factors_gbmlgg_tcga[sub_factors_gbmlgg_tcga$All_Surv<surv_cutpoint(data = sub_factors_gbmlgg_tcga, time = "OS_Time", event = "OS", variables = "All_Surv", minprop = 0.25)$cutpoint$cutpoint,]$Risk_Group="Low-Risk"

sub_factors_gbmlgg_cgga$All_Surv=colSums(sweep(cve_gene_gbmlgg_cgga_subset[match(surv$Ensembl_Gene_ID,rownames(cve_gene_gbmlgg_cgga_subset)),],1,surv$Coefficient,FUN="*"))
sub_factors_gbmlgg_cgga$Risk_Group="Assign"
sub_factors_gbmlgg_cgga[sub_factors_gbmlgg_cgga$All_Surv>=surv_cutpoint(data = sub_factors_gbmlgg_cgga, time = "OS_Time", event = "OS", variables = "All_Surv", minprop = 0.25)$cutpoint$cutpoint,]$Risk_Group="High-Risk"
sub_factors_gbmlgg_cgga[sub_factors_gbmlgg_cgga$All_Surv<surv_cutpoint(data = sub_factors_gbmlgg_cgga, time = "OS_Time", event = "OS", variables = "All_Surv", minprop = 0.25)$cutpoint$cutpoint,]$Risk_Group="Low-Risk"

sub_factors_gbmlgg_glass$All_Surv=colSums(sweep(cve_gene_gbmlgg_glass_subset[match(surv$Ensembl_Gene_ID,rownames(cve_gene_gbmlgg_glass_subset)),],1,surv$Coefficient,FUN="*"))
sub_factors_gbmlgg_glass$Risk_Group="Assign"
sub_factors_gbmlgg_glass[sub_factors_gbmlgg_glass$All_Surv>=surv_cutpoint(data = sub_factors_gbmlgg_glass, time = "OS_Time_Months", event = "OS", variables = "All_Surv", minprop = 0.25)$cutpoint$cutpoint,]$Risk_Group="High-Risk"
sub_factors_gbmlgg_glass[sub_factors_gbmlgg_glass$All_Surv<surv_cutpoint(data = sub_factors_gbmlgg_glass, time = "OS_Time_Months", event = "OS", variables = "All_Surv", minprop = 0.25)$cutpoint$cutpoint,]$Risk_Group="Low-Risk"

sub_factors_gbmlgg=rbind(data.frame(Dataset="TCGA",sub_factors_gbmlgg_tcga[,c("OS_Time","OS","Risk_Group","Top_Enriched_GBM_Subtype","Diagnosis_Age","Sex")]),data.frame(Dataset="CGGA",sub_factors_gbmlgg_cgga[,c("OS_Time","OS","Risk_Group","Top_Enriched_GBM_Subtype","Diagnosis_Age","Sex")]),data.frame(Dataset="GLASS",OS_Time=30.417*sub_factors_gbmlgg_glass[,c("OS_Time_Months")],sub_factors_gbmlgg_glass[,c("OS","Risk_Group","Top_Enriched_GBM_Subtype","Diagnosis_Age","Sex")]))
write.csv(data.frame(Sample_ID=rownames(sub_factors_gbmlgg),sub_factors_gbmlgg[,c("Dataset","Risk_Group")]),"Pub_CMP/Predicted_GBM_Survival_Groups.csv",row.names=F)

colnames(surv)=c("Ensembl Gene ID", "HGNC Symbol", "Entrez Gene ID", "Coefficient")
surv$Coefficient=signif(surv$Coefficient,3)
write.csv(surv,"Pub_CMP/GBM_Survival_Coefficients.csv",row.names=F)

fit= survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Dataset=="TCGA",])
fig5a=(ggsurvplot(fit,legend.title = "Risk Group",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, conf.int = F,palette = c("blue","red"),legend.labs=c("High-Risk", "Low-Risk"),pval.coord = c(40, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")

fit= survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Dataset=="CGGA",])
fig5b=(ggsurvplot(fit,legend.title = "Risk Group",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, conf.int = F,palette = c("blue","red"),legend.labs=c("High-Risk", "Low-Risk"),pval.coord = c(40, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")

fit= survfit(Surv(OS_Time/30.417, OS) ~ Risk_Group, data = sub_factors_gbmlgg[sub_factors_gbmlgg$Dataset=="GLASS",])
fig5c=(ggsurvplot(fit,legend.title = "Risk Group",surv.median.line = "hv",pval = TRUE, break.time.by = 12,risk.table = T, conf.int = F,palette = c("blue","red"),legend.labs=c("High-Risk", "Low-Risk"),pval.coord = c(40, 0.5),xlim=c(0,60),pval.size = 3,ggtheme = theme_classic(),size=0.5,censor.size=3))[[1]]+theme(text = element_text(size = 6),legend.key.height = unit(0.25, "lines"),legend.position = "top",legend.justification = "center")+xlab("Time (Months)")+ylab("Probability of Survival")


sub_factors_gbmlgg$Risk_Group=factor(sub_factors_gbmlgg$Risk_Group,levels = c("Low-Risk","High-Risk"))
fit2 = summary(coxph(Surv(OS_Time/30.417, OS) ~ Risk_Group+Sex+Diagnosis_Age+strata(Dataset), data = sub_factors_gbmlgg))
df=data.frame(Risk_Group=c("Low-Risk","High-Risk"),HR=c(1,fit2$coefficients[,2][1]),lower_CI=c(1,fit2$conf.int[,3][1]),upper_CI=c(1,fit2$conf.int[,4][1]),pval=c(1,fit2$coefficients[,5][1]))
df$Risk_Group=paste0(df$Risk_Group, " (HR=",round(df$HR,2),")\n(",round(df$lower_CI,2),"-",round(df$upper_CI,2),")")
df$Risk_Group[1]="Low-Risk (Reference)"
fig5d=ggplot(df, aes(x = factor(Risk_Group,levels=rev(unique(Risk_Group))), y = HR, ymin = lower_CI, ymax = upper_CI)) + geom_pointrange(size = 0.5) + geom_hline(yintercept = 1, linetype = "dashed", color = "red") + coord_flip() + scale_y_log10(breaks = c(1,1.25,1.5,1.75,2,2.25,2.5)) + labs( x = "Risk Group", y = "Hazard Ratio (95% CI)") + theme_classic() + theme(panel.grid.minor = element_blank(), axis.text.y = element_text(hjust = 1),text = element_text(size = 6))

temp=data.frame(rbind(data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="High-Risk","Top_Enriched_GBM_Subtype"]),Risk_Group="High-Risk"),data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="Low-Risk","Top_Enriched_GBM_Subtype"]),Risk_Group="Low-Risk")))
colnames(temp)=c("GBM_Subtype","value","Risk_Group")
temp$value=as.numeric(temp$value)
fig5e=ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Risk_Group, fill = GBM_Subtype))+scale_fill_manual(values=c(CLS="indianred3",MES="seagreen3",PN="dodgerblue3"))+ylab("Fraction of Samples")+labs(fill = "GBM\nSubtype")+xlab("Risk Group")+scale_y_continuous(breaks = scales::pretty_breaks(n = 10))+theme_classic()+ theme(text = element_text(size = 6))+scale_x_productlist(name = "Risk Group")


roc_surv_tcga = timeROC(T = sub_factors_gbmlgg_tcga$OS_Time,delta = sub_factors_gbmlgg_tcga$OS,marker = sub_factors_gbmlgg_tcga$All_Surv,cause = 1,times = c(365*3,365*5))
roc_surv_cgga = timeROC(T = sub_factors_gbmlgg_cgga$OS_Time,delta = sub_factors_gbmlgg_cgga$OS,marker = sub_factors_gbmlgg_cgga$All_Surv,cause = 1,times = c(365*3,365*5))
roc_surv_glass = timeROC(T = sub_factors_gbmlgg_glass$OS_Time_Months*30.417,delta = sub_factors_gbmlgg_glass$OS,marker = sub_factors_gbmlgg_glass$All_Surv,cause = 1,times = c(365*3,365*5))

roc_3year=rbind(data.frame(Dataset="TCGA",TP=roc_surv_tcga$TP[,1],FP=roc_surv_tcga$FP[,1]),data.frame(Dataset="CGGA",TP=roc_surv_cgga$TP[,1],FP=roc_surv_cgga$FP[,1]),data.frame(Dataset="GLASS",TP=roc_surv_glass$TP[,1],FP=roc_surv_glass$FP[,1]))
roc_5year=rbind(data.frame(Dataset="TCGA",TP=roc_surv_tcga$TP[,2],FP=roc_surv_tcga$FP[,2]),data.frame(Dataset="CGGA",TP=roc_surv_cgga$TP[,2],FP=roc_surv_cgga$FP[,2]),data.frame(Dataset="GLASS",TP=roc_surv_glass$TP[,2],FP=roc_surv_glass$FP[,2]))

figs5a=ggplot(roc_3year, aes(x=FP, y=TP, color=factor(Dataset,levels=unique(Dataset)))) + geom_line(size=0.5) + theme_classic() + ylab("Sensitivity (3-year)") + xlab("1 - Specificity (3-year)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUC=",signif(roc_surv_tcga$AUC[1],2),")"),paste0("CGGA (AUC=",signif(roc_surv_cgga$AUC[1],2),")"),paste0("GLASS (AUC=",signif(roc_surv_glass$AUC[1],2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.625, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))
figs5b=ggplot(roc_5year, aes(x=FP, y=TP, color=factor(Dataset,levels=unique(Dataset)))) + geom_line(size=0.5) + theme_classic() + ylab("Sensitivity (5-year)") + xlab("1 - Specificity (5-year)") + labs(color="Dataset") + scale_color_manual(labels = c(paste0("TCGA (AUC=",signif(roc_surv_tcga$AUC[2],2),")"),paste0("CGGA (AUC=",signif(roc_surv_cgga$AUC[2],2),")"),paste0("GLASS (AUC=",signif(roc_surv_glass$AUC[2],2),")")), values = c("darkorange","darkviolet","darkcyan")) + theme(legend.position = c(0.625, 0.325), text = element_text(size=6), legend.key.height = unit(0.5, "lines"), legend.background = element_rect(fill = NA, colour = NA))


temp=data.frame(rbind(data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="High-Risk"&sub_factors_gbmlgg$Dataset=="TCGA","Top_Enriched_GBM_Subtype"]),Risk_Group="High-Risk"),data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="Low-Risk"&sub_factors_gbmlgg$Dataset=="TCGA","Top_Enriched_GBM_Subtype"]),Risk_Group="Low-Risk")))
colnames(temp)=c("GBM_Subtype","value","Risk_Group")
temp$value=as.numeric(temp$value)
figs5c=ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Risk_Group, fill = GBM_Subtype))+scale_fill_manual(values=c(CLS="indianred3",MES="seagreen3",PN="dodgerblue3"))+ylab("Fraction of Samples")+labs(fill = "GBM\nSubtype")+xlab("Risk Group")+scale_y_continuous(breaks = scales::pretty_breaks(n = 10))+theme_classic()+ theme(text = element_text(size = 6),legend.key.width = unit(0.75, "lines"))+scale_x_productlist(name = "Risk Group")

temp=data.frame(rbind(data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="High-Risk"&sub_factors_gbmlgg$Dataset=="CGGA","Top_Enriched_GBM_Subtype"]),Risk_Group="High-Risk"),data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="Low-Risk"&sub_factors_gbmlgg$Dataset=="CGGA","Top_Enriched_GBM_Subtype"]),Risk_Group="Low-Risk")))
colnames(temp)=c("GBM_Subtype","value","Risk_Group")
temp$value=as.numeric(temp$value)
figs5d=ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Risk_Group, fill = GBM_Subtype))+scale_fill_manual(values=c(CLS="indianred3",MES="seagreen3",PN="dodgerblue3"))+ylab("Fraction of Samples")+labs(fill = "GBM\nSubtype")+xlab("Risk Group")+scale_y_continuous(breaks = scales::pretty_breaks(n = 10))+theme_classic()+ theme(text = element_text(size = 6),legend.key.width = unit(0.75, "lines"))+scale_x_productlist(name = "Risk Group")

temp=data.frame(rbind(data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="High-Risk"&sub_factors_gbmlgg$Dataset=="GLASS","Top_Enriched_GBM_Subtype"]),Risk_Group="High-Risk"),data.frame(GBM_Subtype=table(sub_factors_gbmlgg[sub_factors_gbmlgg$Risk_Group=="Low-Risk"&sub_factors_gbmlgg$Dataset=="GLASS","Top_Enriched_GBM_Subtype"]),Risk_Group="Low-Risk")))
colnames(temp)=c("GBM_Subtype","value","Risk_Group")
temp$value=as.numeric(temp$value)
figs5e=ggplot(data = temp) + geom_mosaic(aes(weight = value, x = Risk_Group, fill = GBM_Subtype))+scale_fill_manual(values=c(CLS="indianred3",MES="seagreen3",PN="dodgerblue3"))+ylab("Fraction of Samples")+labs(fill = "GBM\nSubtype")+xlab("Risk Group")+scale_y_continuous(breaks = scales::pretty_breaks(n = 10))+theme_classic()+ theme(text = element_text(size = 6),legend.key.width = unit(0.75, "lines"))+scale_x_productlist(name = "Risk Group")

#########################################################################
#####Assemble Plots#####
#########################################################################
plot1_1=plot_grid(fig1a, labels = c('A'), label_size = 10, rel_widths = c(1),ncol = 1)
plot1_2=plot_grid(fig1b, fig1c, fig1d, labels = c('B', 'C', 'D'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plot1_3=plot_grid(fig1e, fig1f, fig1g, labels = c('E', 'F', 'G'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/Fig1.pdf",height=7,width=6.5)
plot_grid("",plot1_1,plot1_2,plot1_3, ncol = 1,rel_heights=c(0.1*4/6*7/9,1.25,0.8,1))
dev.off()

plots1_1=plot_grid(figs1a, figs1b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots1_2=plot_grid(figs1c, figs1d, labels = c('C', 'D'), label_size = 10, rel_widths = c(1, 1),ncol = 2)

pdf("Pub_CMP/SupFig1.pdf",height=4,width=6.5)
plot_grid("",plots1_1,plots1_2, ncol = 1,rel_heights=c(0.1,1,1))
dev.off()


plot2_1=plot_grid(fig2a, fig2b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1.25),ncol = 2)
plot2_2=plot_grid(fig2c, fig2d, labels = c('C', 'D'), label_size = 10, rel_widths = c(1, 1.25),ncol = 2)
plot2_3=plot_grid(fig2e, fig2f, labels = c('E', 'F'), label_size = 10, rel_widths = c(1, 1.25),ncol = 2)

pdf("Pub_CMP/Fig2.pdf",height=9,width=6.5)
plot_grid("",plot2_1,plot2_2,plot2_3, ncol = 1,rel_heights=c(0.1*4/6,1,1,1))
dev.off()

plots2_1=plot_grid(figs2a, figs2b, figs2c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig2.pdf",height=2,width=6.5)
plot_grid(1,plots2_1, ncol = 1,rel_heights=c(0.1,1))
dev.off()


plot3_1=plot_grid(fig3a, fig3b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)

pdf("Pub_CMP/Fig3.pdf",height=3,width=6.5)
plot_grid("",plot3_1, ncol = 1,rel_heights=c(0.1,1))
dev.off()

plots3_1=plot_grid(figs3a, figs3b, figs3c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plots3_2=plot_grid(figs3d, labels = c('D'), label_size = 10, rel_widths = c(1),ncol = 1)

pdf("Pub_CMP/SupFig3.pdf",height=5,width=6.5)
plot_grid("",plots3_1, plots3_2, ncol = 1,rel_heights=c(0.1,1,1))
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


plot5_1=plot_grid(fig5a, fig5b, fig5c, labels = c('A', 'B', 'C'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)
plot5_2=plot_grid(fig5d, fig5e, labels = c('D', 'E'), label_size = 10, rel_widths = c(1, 1),ncol = 2)

pdf("Pub_CMP/Fig5.pdf",height=4,width=6.5)
plot_grid("",plot5_1,plot5_2, ncol = 1,rel_heights=c(0.1,1,1))
dev.off()

plots5_1=plot_grid(figs5a, figs5b, labels = c('A', 'B'), label_size = 10, rel_widths = c(1, 1),ncol = 2)
plots5_2=plot_grid(figs5c, figs5d, figs5e, labels = c('C', 'D', 'E'), label_size = 10, rel_widths = c(1, 1, 1),ncol = 3)

pdf("Pub_CMP/SupFig5.pdf",height=5,width=6.5)
plot_grid("",plots5_1,plots5_2, ncol = 1,rel_heights=c(0.1,1,1))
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
tabs_5=read.csv("Pub_CMP/GBM_Subtype_Coefficients.csv")
tabs_6=read.csv("Pub_CMP/Predicted_GBM_Subtypes.csv")
tabs_7=read.csv("Pub_CMP/Predicted_GBM_Survival_Groups.csv")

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

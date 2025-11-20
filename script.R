###############1. Data preprocessing and saving expression profile data in FPKM format######################
{
library(limma)
setwd("/400T/yangbo/Lili/TCGA_data")
data <- read.table("TCGA-BRCA.star_fpkm.tsv.gz", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
data<-data.frame(data)

## Gene ID conversion (ENSEMBL → SYMBOL) ##
# Import gene map
genemap <- read.table("gencode.v36.annotation.gtf.gene.probemap", header = TRUE)
expr <- data.frame(genemap,data[match(genemap$id,data$Ensembl_ID),]) # Match to the expression matrix
expr <- expr[,-c(1,3:7)] # Remove redundant columns
expr <- expr[!duplicated(expr$gene),] # Use limma to average duplicate genes
expr <- as.data.frame(avereps(expr,ID = expr$gene) )
rownames(expr) <- expr$gene
expr <- expr[,-1]
# Remove rows with all zero values
expr <- expr[rowSums(expr != 0) > 0, ]
# Remove columns with all zero values
expr <- expr[,colSums(expr != 0) > 0]
# Sorting and classification
# Extract the 14th and 15th characters of column names
sub_colnames <- substring(colnames(expr), 14, 15)
# Use order function to sort
sorted_col_index <- order(sub_colnames)
# Adjust column order based on sorted index
expr <- expr[, sorted_col_index]
# Filter cancer samples
group_list <- which(as.numeric(substring(colnames(expr),14,15)) < 10)
expr<-expr[,c(group_list)]
save(expr,file = "log2FPKM.Rdata")

## Convert data back to FPKM format 
## (This breast cancer expression data was downloaded as log2(FPKM+1); conversion to FPKM is needed) ##
RNA_FPKM <- 2^(expr) - 1
save(RNA_FPKM,file = "RNA_FPKM.Rdata")
}

###############2. Load clinical information and extract HER2-positive patients (HER2 subtype is in column GB)#################
{
library(readxl)
setwd("/400T/yangbo/Lili/TCGA_data")
data <- read_excel("Clinical.merge.xlsx", sheet = 1)
type <- data[,c("bcr_patient_barcode","lab_proc_her2_neu_immunohistochemistry_receptor_status")]
# Filter HER2-positive subtype samples
HER2 <- type[which(type$lab_proc_her2_neu_immunohistochemistry_receptor_status == "Positive"),]
# Replace "-" with "." in sample_id
HER2$sample_id <- gsub("-", ".", HER2$bcr_patient_barcode)
# Save HER2-positive sample information
save(HER2,file = "HER2_sample.Rdata")
load("HER2_sample.Rdata")

# Filter HER2-positive samples
# 1. FPKM
load("RNA_FPKM.Rdata")
colnames(RNA_FPKM) <- substr(colnames(RNA_FPKM), 1, 12)  # Keep first 12 characters to match HER2+ samples
HER2_FPKM <- RNA_FPKM[,which(colnames(RNA_FPKM) %in% HER2$sample_id)] # Extract 164 HER2-positive samples
save(HER2_FPKM,file = "HER2_FPKM.Rdata")
dim(HER2_FPKM)
#[1] 56949   164
# 2. log2(FPKM+1)
load("log2FPKM.Rdata")
log2FPKM <- expr
colnames(log2FPKM) <- substr(colnames(log2FPKM), 1, 12)  # Keep first 12 characters
HER2_log2FPKM <- log2FPKM[,which(colnames(log2FPKM) %in% HER2$sample_id)]
save(HER2_log2FPKM,file = "HER2_log2FPKM.Rdata")
dim(HER2_log2FPKM)
#[1] 56949   164
}

###############3. Use ssGSEA to calculate immune-related scores and cluster HER2+ breast cancer immune subtypes################
{
###3.1 ssGSEA Calculate immune-related pathway scores###
BiocManager::install("GSEABase")
library(GSEABase)
library(GSVA)
setwd("/400T/yangbo/Lili/TCGA_data") # Input
load("HER2_log2FPKM.Rdata") # HER2-positive log2(FPKM+1) expression profile
setwd("/400T/yangbo/Lili/immune_type") # Output

## Immune-related gene sets using MSigDB C7 ##
# Read GMT file
#gmt_file <- "c7.all.v2025.1.Hs.symbols.gmt"
#gene_sets <- getGmt(gmt_file)
# View a gene set
#gene_sets[[1]]
# Convert to list
#gene_sets_list <- lapply(gene_sets, geneIds)
#names(gene_sets_list) <- sapply(gene_sets, function(x) x@setName) # 5219 immune pathways

## Use IOBR immune functional gene sets for ssGSEA analysis ##
## IOBR contains 323 immune cell gene sets (MCPcounter, CIBERSORT, xCell, etc.), we select 28 immune cell types from Bindea et al. 2013, Immunity ##
library(IOBR)
data("signature_collection")
names(signature_collection)
# Select 28 immune cell types (Bindea et al. 2013, Immunity)
bindea_all <- signature_collection[grep("Bindea_et_al", names(signature_collection))]

## Run ssGSEA scoring ##
HER2_log2FPKM <- as.matrix(HER2_log2FPKM)  # Ensure numeric matrix
ssgsea_scores <- gsva(HER2_log2FPKM,
                      bindea_all,
                      method = "ssgsea",
                      kcdf = "Gaussian",
                      abs.ranking = TRUE)
ssgsea_scores <- data.frame(ssgsea_scores)
write.csv(ssgsea_scores,file = "ssgsea_scores.csv")


###3.2 Cluster HER2+ breast cancer patients into immune subtypes###
library(ConsensusClusterPlus)
# Transpose matrix: rows = samples, columns = immune features
# Horizontal scaling (row-wise)
scaled_scores <- t(scale(t(ssgsea_scores)))
input_data1 <- as.matrix(scaled_scores)
dir.create("ConsensusClusterResults")
results <- ConsensusClusterPlus(input_data1,
                                maxK = 6,
                                reps = 1000,
                                pItem = 0.8,
                                pFeature = 1.0,
                                clusterAlg = "hc",
                                distance = "pearson",
                                seed = 1234,
                                title = "ConsensusClusterResults",
                                plot = "pdf")
setwd("/400T/yangbo/Lili/immune_type/ConsensusClusterResults")
save(results,file = "consensus_results.Rdata")
# Extract cluster assignments (K=5 is optimal)
cluster_assignments <- results[[5]]$consensusClass

sample_info <- data.frame(Sample = names(cluster_assignments),
                          Cluster = factor(cluster_assignments))
# Draw heatmap
library(pheatmap)
annotation_col <- data.frame(Cluster = factor(cluster_assignments))
rownames(annotation_col) <- names(cluster_assignments)
sorted_samples <- names(sort(cluster_assignments, decreasing = FALSE))
input_data1_sorted <- input_data1[, sorted_samples]
pheatmap(input_data1_sorted, 
         cluster_cols = FALSE,
         annotation_col = annotation_col[sorted_samples, , drop=FALSE],
         show_rownames = FALSE,
         show_colnames = FALSE)
write.csv(sample_info, "Cluster_assignments_K5.csv", row.names = FALSE)
}

###############4. Compare immune features across the five identified subtypes (K=5)####################
{
setwd("/400T/yangbo/Lili/immune_type/immune_diff")
cluster <- read.csv("/400T/yangbo/Lili/immune_type/ConsensusClusterResults/Cluster_assignments_K5.csv")
rownames(cluster) <- cluster$Sample
load("/400T/yangbo/Lili/TCGA_data/HER2_log2FPKM.Rdata")
# Sort expression matrix by C1, C2, C3, C4, C5
sorted_cluster <- cluster[order(cluster[, "Cluster"]), ]
HER2_log2FPKM_sorted <- HER2_log2FPKM[, match(sorted_cluster$Sample, colnames(HER2_log2FPKM))]
save(HER2_log2FPKM_sorted,file = "HER2_log2FPKM_sorted.Rdata")
load("HER2_FPKM_sorted.Rdata")

######4.1 CIBERSORT######
library('CIBERSORT')
# Load LM22 signature matrix (immune cell marker file)
sig_matrix <- system.file("extdata", "LM22.txt", package = "CIBERSORT")
# Set perm = 1000, QN normalization = TRUE/FALSE
library(purrr)
HER2_FPKM_sorted<-as.matrix(HER2_FPKM_sorted)
results <- cibersort(sig_matrix, HER2_FPKM_sorted, perm =1000, QN = F)
setwd("/400T/yangbo/Lili/immune_type/immune_diff/CIBERSORT/FPKM")
write.csv(results,"CIBERSORT_score.csv")
results<-read.csv("CIBERSORT_score.csv")
rownames(results)<-results[,1]
results<-results[,2:23]
}

## Boxplot visualization ##
#setwd("/400T/yangbo/Lili/immune_type/immune_diff/CIBERSORT")#output
setwd("/400T/yangbo/Lili/immune_type/immune_diff/CIBERSORT/FPKM") #output
library(ggpubr)
library(ggplot2)
data<-read.table("CIBERSORT-Results_new.txt",header=T,row.names = 1,sep="\t",check.names=F)
data<-as.data.frame(data)
data$group<-substr(rownames(data),14,15)

a<-ggplot(data,aes(x=group,y=`T.cells.CD8`))+
  geom_boxplot()+
  geom_jitter(width=0.2)+
  theme_bw()+
  labs(x="",y="CD8 T cells")

## Heatmap visualization ##
library(pheatmap)
data1<-data[,1:22]
annotation_col<-data.frame(group=data$group)
rownames(annotation_col)<-rownames(data1)
pheatmap(t(data1),annotation_col=annotation_col,
         color=colorRampPalette(c("navy","white","firebrick3"))(50),
         cluster_cols=F,show_colnames=F,fontsize_row=8)

# Build group information
library(reshape2)
data2<-melt(data,id.vars="group")

## Stacked bar chart of immune cells ##
library(ggplot2)
palette4 <- c("#7690c5", "#f4a582", "#92c5de", "#4393c3", "#b2182b","#d6604d","#fddbc7","#386cb0","#f0027f",
              "#bf5b17","#6a3d9a","#b15928","#1f78b4","#33a02c","#fb9a99","#e31a1c","#fdbf6f",
              "#cab2d6","#ffff99","#b2df8a","#a6cee3","#9e0142")

ggplot(data2, aes(x=group,y=value,fill=variable)) +
  geom_bar(stat="identity",position="fill")+
  scale_fill_manual(values = palette4,name=NULL)+ # IOBR also provides several color palettes, very considerate!
  theme_bw()+
  labs(x="",y="Proportion")+
  theme(axis.text.x=element_text(size=12,color="black"),
        axis.text.y=element_text(size=12,color="black"),
        axis.title=element_text(size=14),
        legend.text=element_text(size=8))

###### 4.2 MCPcounter ######
### MCPcounter ### http://127.0.0.1:41885/graphics/41c917df-955a-4ad0-87f9-213e72cb7416.png
# Online method to read probesets and genes files
if (!requireNamespace("devtools", quietly = TRUE))
  install.packages("devtools")
devtools::install_github('ebecht/MCPcounter',ref='master', subdir='Source',force = TRUE) # Install using install_github function from devtools package

library(MCPcounter)

exp <- read.table("exp.txt",header=T,row.names = 1,sep="\t")
genes<-read.table("genes.txt",sep="\t",header = T,check.names = F)  # Read genes file
probesets<-read.table("probesets.txt",sep="\t",header = T,check.names = F) # Read probesets file

MCPcounter.estimate(
  exp,
  featuresType = "HUGO_symbols",
  probesets=probesets,
  genes=genes,
  outFile = "MCPcounter_scores.txt"
)

## Result visualization ##
scores<-read.table("MCPcounter_scores.txt",header=T,row.names=1,sep="\t")

# Data preparation
scores2<-as.data.frame(t(scores))
scores2$group<-substr(rownames(scores2),14,15)

library(reshape2)
scores2<-melt(scores2,id.vars="group")

# Plotting
library(ggplot2)
p<-ggplot(scores2,aes(x=group,y=value,fill=variable))+
  geom_boxplot()+
  theme_bw()+
  labs(x="",y="MCPcounter scores")+
  theme(axis.text.x=element_text(size=12,color="black"),
        axis.text.y=element_text(size=12,color="black"),
        axis.title=element_text(size=14))
p

### Remove background color
p + theme(panel.grid=element_blank(),
          panel.background=element_blank(),
          axis.line=element_line(size=0.5,colour="black"))

# Set grouping information
annotation_col<-data.frame(group=substr(colnames(scores),14,15))
rownames(annotation_col)<-colnames(scores)

## Heatmap ##
# Custom 0–1 normalization function
normalize <- function(x){
  return((x-min(x))/(max(x)-min(x)))
}

# Normalize res by rows
res<-apply(scores,1,normalize)

mycol<-colorRampPalette(c("#0000FF", "#FFF8DC", "firebrick3"))(500) # Set colors

pheatmap(res,
         cluster_cols = T,
         cluster_rows = T,
         annotation_col=annotation_col,
         scale = "none",
         color=mycol,
         show_colnames=F,
         fontsize_row=8)
###### 4.3 estimate ######
# Set working directory
setwd("/400T/yangbo/Lili/immune_type/ESTIMATE")

# Load sorted expression profile data
exp <- read.table("HER2_log2FPKM_sorted1.txt",header=T,sep="\t",check.names=F)

## estimate ##
library(estimate)
input_file_dir <- 'HER2_log2FPKM_sorted1.txt' # Set path to input expression data
output_file_dir <- 'HER2_estimate_score.gct' 
output_estimate <- 'HER2_estimate_score.xls'

filterCommonGenes(input.f=input_file_dir,
                  output.f=output_file_dir,
                  id="GeneSymbol")

estimateScore(output_file_dir,
              output_estimate,
              platform="illumina") # Other sequencing platforms are also available

# Transpose table
scores<-read.table("HER2_estimate_score.xls",header=T,sep="\t",row.names=1)
scores<-as.data.frame(t(scores))

## Create groups and visualize results ##
scores$group<-substr(rownames(scores),14,15)

library(reshape2)
scores2<-melt(scores,id.vars="group")

scores2$value <- as.numeric(scores2$value)  # Key step: convert to numeric

library(ggplot2)
my_comparisons <- combn(unique(scores2$group),2,simplify=FALSE) # Automatically generate pairwise comparison groups

ggplot(scores2,aes(x=group,y=value,fill=variable))+
  geom_boxplot()+
  theme_bw()+
  labs(x="",y="Estimate scores")+
  stat_compare_means(comparisons = my_comparisons,label = "p.signif")+
  theme(axis.text.x=element_text(size=12,color="black"),
        axis.text.y=element_text(size=12,color="black"),
        axis.title=element_text(size=14))


############### 5. Differential expression analysis and pathway enrichment of five subtypes (using C5 subtype as reference) ##################
{
# Set working directory
setwd("/400T/yangbo/Lili/immune_type/cluster_diff")

## Load data
# Cluster classification information
cluster <- read.csv("/400T/yangbo/Lili/immune_type/ConsensusClusterResults/Cluster_assignments_K5.csv")
# Sorted log2(FPKM+1) expression data
load("/400T/yangbo/Lili/immune_type/immune_diff/HER2_log2FPKM_sorted.Rdata")

###### 5.1 Differential expression analysis using limma package ######
library(limma)
library(dplyr)
BiocManager::install('EnhancedVolcano')
library(EnhancedVolcano)

# Create grouping information
mach_C1<-which(cluster$Cluster == "1")
mach_C2<-which(cluster$Cluster == "2")
mach_C3<-which(cluster$Cluster == "3")
mach_C4<-which(cluster$Cluster == "4")
mach_C5<-which(cluster$Cluster == "5")
C1<-cluster[mach_C1,] #34
C2<-cluster[mach_C2,] #14
C3<-cluster[mach_C3,] #41
C4<-cluster[mach_C4,] #34
C5<-cluster[mach_C5,] #41

### C1 ###
setwd("/400T/yangbo/Lili/immune_type/cluster_diff/C1") # Set output directory
expr <- HER2_log2FPKM_sorted[,c(C1$Sample,C5$Sample)]
group <- ifelse(colnames(expr) %in% C1$Sample, "C1", "C5")
table(group)
#C1 C5 
#34 41 

# Create design matrix
design <- model.matrix(~0 + group)
colnames(design) <- levels(factor(group))
rownames(design)=colnames(expr)
v1 <- voom(expr,design,normalize="quantile")

# Linear model fitting
fit <- lmFit(v1, design)

# Construct contrast matrix for group comparison
contrast.matrix <- makeContrasts(C1 - C5, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Differential expression results
tempOutput <- topTable(fit2,n = Inf, adjust = "fdr")
head(tempOutput)

#### Export differential expression results
nrDEG = na.omit(tempOutput) ## Remove rows or columns containing NA
resulDEG <- nrDEG
write.csv(resulDEG, "C1_limmaOut.csv")

#### Filter all differentially expressed genes
# Typically filter genes using p-value and logFC: Common threshold: P < 0.05, |logFC| > 1
## Here, |logFC| > 1 and padj < 0.05
foldChange = 0.5
P.Value  = 0.05
All_diffgene <- resulDEG[(resulDEG$P.Value < P.Value  & (abs(resulDEG$logFC)>foldChange)),]
# Negative log2FC indicates downregulated genes. Same as (resulDEG$logFC > foldChange | resulDEG$logFC < -foldChange)
write.csv(All_diffgene, "alldiff_all.csv")  ## Output dataset of all DEGs
dim(All_diffgene) ## Number of DEGs (rows)
#[1] 417   6

#### Separately extract upregulated and downregulated genes
# Upregulated genes
diffup <-  All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC > foldChange)),]
#106
write.csv(diffup, "C1_diffup_all.csv")
# Downregulated genes
diffdown <- All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC < -foldChange)),]
#311
write.csv(diffdown, "C1_diffdown_all.csv")

#### Plot volcano plot
pdf("C1_volcano_plot.pdf")
EnhancedVolcano(resulDEG,
                lab = rownames(resulDEG),
                x = 'logFC',
                y = 'adj.P.Val',
                title = 'C1 versus C5',
                pCutoff = 0.05,
                FCcutoff = 0.5,
                xlim = c(-4,4 ),
                colAlpha = 0.8)
dev.off()

### C2 ###
setwd("/400T/yangbo/Lili/immune_type/cluster_diff/C2")# Set output directory
expr <- HER2_log2FPKM_sorted[,c(C2$Sample,C5$Sample)]
group <- ifelse(colnames(expr) %in% C2$Sample, "C2", "C5")
table(group)
#C2 C5 
#14 41

# Create design matrix
design <- model.matrix(~0 + group)
colnames(design) <- levels(factor(group))
rownames(design)=colnames(expr)
v1 <- voom(expr,design,normalize="quantile")

# Linear model fitting
fit <- lmFit(v1, design)

# Construct contrast matrix for group comparison
contrast.matrix <- makeContrasts(C2 - C5, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
# Differential expression results
tempOutput <- topTable(fit2,n = Inf, adjust = "fdr")
head(tempOutput)

#### Export differential expression results
nrDEG = na.omit(tempOutput) ## Remove rows or columns containing NA
resulDEG <- nrDEG
write.csv(resulDEG, "C2_limmaOut.csv")
#resulDEG <- read.csv("C2_limmaOut.csv")
#rownames(resulDEG) <- resulDEG$X

#### Filter all differentially expressed genes
## Use |logFC| > 1 and padj < 0.05
foldChange = 0.55
P.Value  = 0.05
All_diffgene <- resulDEG[(resulDEG$P.Value < P.Value  & (abs(resulDEG$logFC)>foldChange)),]
write.csv(All_diffgene, "alldiff_all.csv")  ## Output dataset of all DEGs
dim(All_diffgene) ## Number of DEGs (rows)
#[1] 426   6

#### Separately extract upregulated and downregulated genes
# Upregulated
diffup <-  All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC > foldChange)),]
#221
write.csv(diffup, "C2_diffup_all.csv")
# Downregulated
diffdown <- All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC < -foldChange)),]
#205
write.csv(diffdown, "C2_diffdown_all.csv")

#### Plot volcano plot
pdf("C2_volcano_plot.pdf")
EnhancedVolcano(resulDEG,
                lab = rownames(resulDEG),
                x = 'logFC',
                y = 'adj.P.Val',
                title = 'C2 versus C5',
                pCutoff = 0.05,
                FCcutoff = 0.5,
                xlim = c(-4,4 ),
                colAlpha = 0.8)
dev.off()

### C3 ###
setwd("/400T/yangbo/Lili/immune_type/cluster_diff/C3")# Set output directory
expr <- HER2_log2FPKM_sorted[,c(C3$Sample,C5$Sample)]
group <- ifelse(colnames(expr) %in% C3$Sample, "C3", "C5")
table(group)
#C3 C5 
#41 41

# Create design matrix
design <- model.matrix(~0 + group)
colnames(design) <- levels(factor(group))
rownames(design)=colnames(expr)
v1 <- voom(expr,design,normalize="quantile")

# Linear model fitting
fit <- lmFit(v1, design)

# Construct contrast matrix
contrast.matrix <- makeContrasts(C3 - C5, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Differential expression results
tempOutput <- topTable(fit2,n = Inf, adjust = "fdr")
head(tempOutput)

#### Export differential expression results
nrDEG = na.omit(tempOutput) ## Remove rows or columns containing NA
resulDEG <- nrDEG
write.csv(resulDEG, "C3_limmaOut.csv")




# Differential gene screening is generally based on p-value and LogFC, with common criteria P < 0.05 and |LogFC| > 1.
## Here we use |logFC| > 1 and padj < 0.05 (P-value)
foldChange = 0.5
P.Value  = 0.05
All_diffgene <- resulDEG[(resulDEG$P.Value < P.Value  & (abs(resulDEG$logFC)>foldChange)),]
# Negative log2 indicates downregulation, can also use (resulDEG$logFC>foldChange | resulDEG$logFC < (-foldChange))
write.csv(All_diffgene, "alldiff_all.csv")  ## Export differential gene dataset
dim(All_diffgene)## Number of differential genes (rows)
#[1] 408   6


# Upregulated genes
diffup <-  All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC > foldChange)),]
#225
write.csv(diffup, "C3_diffup_all.csv")
# Downregulated genes
diffdown <- All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC < -foldChange)),]
#183
write.csv(diffdown, "C3_diffdown_all.csv")


pdf("C3火山图.pdf")
EnhancedVolcano(resulDEG,
                lab = rownames(resulDEG),
                x = 'logFC',
                y = 'adj.P.Val',
                title = 'C3 versus C5',
                pCutoff = 0.05,
                FCcutoff = 0.5,
                xlim = c(-4,4 ),
                colAlpha = 0.8)
dev.off()


###C4###
setwd("/400T/yangbo/Lili/immune_type/cluster_diff/C4")# Set output path
expr <- HER2_log2FPKM_sorted[,c(C4$Sample,C5$Sample)]
group <- ifelse(colnames(expr) %in% C4$Sample, "C4", "C5")
table(group)
#C4 C5 
#34 41 

# Create design matrix
design <- model.matrix(~0 + group)
colnames(design) <- levels(factor(group))
rownames(design)=colnames(expr)
v1 <- voom(expr,design,normalize="quantile")

# Linear model fitting
fit <- lmFit(v1, design)

# Compare sensitive and non-sensitive groups
contrast.matrix <- makeContrasts(C4 - C5, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
# Differential analysis results
tempOutput <- topTable(fit2,n = Inf, adjust = "fdr")
head(tempOutput)


nrDEG = na.omit(tempOutput) ## Remove rows or columns containing NA
resulDEG <- nrDEG
write.csv(resulDEG, "C4_limmaOut.csv")


# Differential gene screening is generally based on p-value and LogFC, with common criteria P < 0.05 and |LogFC| > 1.
## Here we use |logFC| > 1 and padj < 0.05 (P-value)
foldChange = 0.5
P.Value  = 0.05
All_diffgene <- resulDEG[(resulDEG$P.Value < P.Value  & (abs(resulDEG$logFC)>foldChange)),]
# Negative log2 indicates downregulation, can also use (resulDEG$logFC>foldChange | resulDEG$logFC < (-foldChange))
write.csv(All_diffgene, "alldiff_all.csv")  ## Export differential gene dataset
dim(All_diffgene)## Number of differential genes (rows)
#[1] 335   6


# Upregulated
diffup <-  All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC > foldChange)),]
#195
write.csv(diffup, "C4_diffup_all.csv")
# Downregulated
diffdown <- All_diffgene[(All_diffgene$P.Value < P.Value  & (All_diffgene$logFC < -foldChange)),]
#140
write.csv(diffdown, "C4_diffdown_all.csv")


pdf("C4火山图.pdf")
EnhancedVolcano(resulDEG,
                lab = rownames(resulDEG),
                x = 'logFC',
                y = 'adj.P.Val',
                title = 'C4 versus C5',
                pCutoff = 0.05,
                FCcutoff = 0.5,
                xlim = c(-4,4 ),
                colAlpha = 0.8)
dev.off()





#### Perform functional enrichment analysis for C1, C2, C3, and C4 specifically upregulated gene sets ####
### Load differential expression genes ###
setwd("/400T/yangbo/Lili/immune_type/cluster_diff/C2")# Input (C1-C5)
gene <- read.csv("C2_diffup_all.csv")# Upregulated genes (C1-C5)
gene <- gene[,1]

#### Functional enrichment analysis ####
### GO ###
# Load enrichment packages
library(clusterProfiler)
library(topGO)
library(Rgraphviz)
library(pathview)
library(org.Hs.eg.db)
library(DOSE)
library(enrichplot)

# Gene ID conversion: SYMBOL to ENTREZID
gene_t<- bitr(gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")$ENTREZID
gene_t<- na.omit(gene_t)#90\190\209\175
# GO enrichment analysis
GO_gene <- enrichGO(gene = gene_t,
                   OrgDb = org.Hs.eg.db,
                   pvalueCutoff =0.05,
                   qvalueCutoff = 0.05,
                   ont="BP",
                   readable =T)
# Bar plot
pdf(file="C2_GO柱状图.pdf",width = 12,height = 10)
barplot(GO_gene, drop = TRUE, showCategory =28) 
dev.off()
# Dot plot
pdf(file="C2_GO点图.pdf",width = 12,height = 10)
dotplot(GO_gene,showCategory = 28)
dev.off()

# Convert GO results to dataframe
go_res1 <- data.frame(GO_gene)
# Save results
write.csv(go_res1,"GO_C2.csv")#C1-C5

### KEGG enrichment analysis ###
KEGG_gene <- enrichKEGG(gene_t,
                       organism = "hsa",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)
# Bar plot
pdf(file="C2_KEGG柱状图.pdf",width = 12,height = 10)
barplot(KEGG_gene, showCategory =30)
dev.off()
# Dot plot
pdf(file="C2_KEGG点状图.pdf",width = 10,height = 8)
dotplot(KEGG_gene,showCategory =20)
dev.off()

# Convert KEGG results to dataframe
kegg_res1 <- data.frame(KEGG_gene)

# Save results
write.csv(kegg_res1,"KEGG_C2.csv")#C1-C5

# Network relationship graph (relationship between pathways)
KEGG <- pairwise_termsim(KEGG_gene)
enrichplot::emapplot(KEGG,showCategory =30, color = "p.adjust", layout = "kk")


}


{

library(R.utils)# For decompressing .gz files
# Organize clinical data
setwd("/400T/yangbo/Lili/TCGA_data")
## Decompress gz files ##
# List all .gz files
gz_files <- list.files(pattern = "\\.gz$")
gz_files <- gz_files[-2] # Expression data can be read directly from gz
# Decompress all .gz files
for (gz_file in gz_files) {
  txt_file <- sub("\\.gz$", "", gz_file)
  gunzip(gz_file, destname = txt_file, overwrite = TRUE)
  cat(sprintf("Decompressed: %s -> %s\n", gz_file, txt_file))
}
survival <- read.csv("TCGA-BRCA.survival.tsv",header = T,sep = "\t")
clinical <- read.csv("TCGA-BRCA.clinical.tsv",header = T,sep = "\t")
# Load HER2 samples
load("HER2_sample.Rdata")
## Filter HER2 sample data ##
# Survival data
survival$sample_id <- substr(survival$sample, 1, 12)
survival_HER2 <- survival[which(survival$sample_id %in% HER2$bcr_patient_barcode),]
survival_HER2_unique <- survival_HER2[!duplicated(survival_HER2$sample_id), ]# Remove duplicates
# Clinical data
clinical_HER2 <- clinical[which(clinical$submitter_id %in% HER2$bcr_patient_barcode),]
clinical_HER2_unique <- clinical_HER2[!duplicated(clinical_HER2$submitter_id), ]# Remove duplicates
# Save data
setwd("/400T/yangbo/Lili/immune_type/survival")
write.csv(survival_HER2_unique,file = "survival_HER2.csv")
write.csv(clinical_HER2_unique,file = "clinical_HER2.csv")
## Reorganize TCGA_BRCA prognosis data containing PFI and DSS ##
setwd("/400T/yangbo/Lili/TCGA_data")
load("HER2_sample.Rdata")
setwd("/400T/yangbo/Lili/TCGA_data/TCGA-BRCA")
BRCA_survival <- read.table("TCGA_BRCA_survival.txt",header = TRUE, sep = "\t", stringsAsFactors = FALSE)
BRCA_survival_HER2 <- BRCA_survival[which(BRCA_survival$X_PATIENT %in% HER2$bcr_patient_barcode),]
BRCA_survival_HER2_unique <- BRCA_survival_HER2[!duplicated(BRCA_survival_HER2$X_PATIENT),]# Remove duplicates
setwd("/400T/yangbo/Lili/immune_type/survival")
write.csv(BRCA_survival_HER2_unique,file = "BRCA_survival_HER2.csv")

######6.2 KM######
library(survival)
library(survminer)
setwd("/400T/yangbo/Lili/immune_type/survival")
# Survival data
survival <- read.csv("BRCA_survival_HER2.csv")
survival$sample_id <- gsub("-", ".", survival$X_PATIENT)
survival <- survival[,-1]
rownames(survival) <- survival$sample_id
# Cluster information
cluster <- read.csv("/400T/yangbo/Lili/immune_type/ConsensusClusterResults/Cluster_assignments_K5.csv")

### Generate data required for KM curve ###
survival1 <- survival[,-c(1,2,11)]
# Merge data
survival_data <- merge(survival1, cluster,
                       by.x = "sample_id", by.y = "Sample")

####6.2.1 OS ####
setwd("/400T/yangbo/Lili/immune_type/survival/OS")
### Construct Surv object and fit KM curve ###
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS)
fit <- survfit(surv_obj ~ Cluster, data = survival_data)
pdf(file="BRCA_OS.pdf")
### Plot KM curve ###
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            
           risk.table = TRUE,      
           conf.int = FALSE,       
           palette = "nejm",       
           legend.title = "Cluster",
           legend.labs = paste("C", sort(unique(survival_data$Cluster))),
           xlab = "Time (days)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()

####6.2.2 DSS ####
setwd("/400T/yangbo/Lili/immune_type/survival/DSS")
surv_obj <- Surv(time = survival_data$DSS.time, event = survival_data$DSS)
fit <- survfit(surv_obj ~ Cluster, data = survival_data)
pdf(file="BRCA_DSS.pdf")
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,
           risk.table = TRUE,
           conf.int = FALSE,
           palette = "nejm",
           legend.title = "Cluster",
           legend.labs = paste("C", sort(unique(survival_data$Cluster))),
           xlab = "Time (days)", 
           ylab = "DSS",
           risk.table.height = 0.25)
dev.off()

####6.2.3 DFI ####
setwd("/400T/yangbo/Lili/immune_type/survival/DFI")
surv_obj <- Surv(time = survival_data$DFI.time, event = survival_data$DFI)
fit <- survfit(surv_obj ~ Cluster, data = survival_data)
new_survival<-survival_data[survival_data$Cluster%in%c(2,3),]
new_surv_obj <- Surv(time = new_survival$DFI.time, event = new_survival$DFI)
new_fit <- survfit(new_surv_obj ~ Cluster, data = new_survival)
summary(coxph(new_surv_obj ~ Cluster, data = new_survival))
pdf(file="BRCA_DFI.pdf")
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,
           risk.table = TRUE,
           conf.int = FALSE,
           palette = "nejm",
           legend.title = "Cluster",
           legend.labs = paste("C", sort(unique(survival_data$Cluster))),
           xlab = "Time (days)", 
           ylab = "DFI",
           risk.table.height = 0.25)
dev.off()

####6.2.4 PFI ####
setwd("/400T/yangbo/Lili/immune_type/survival/PFI")
surv_obj <- Surv(time = survival_data$PFI.time, event = survival_data$PFI)
fit <- survfit(surv_obj ~ Cluster, data = survival_data)
new_survival<-survival_data[survival_data$Cluster%in%c(2,3),]
new_surv_obj <- Surv(time = new_survival$PFI.time, event = new_survival$PFI)
new_fit <- survfit(new_surv_obj ~ Cluster, data = new_survival)
summary(coxph(new_surv_obj ~ Cluster, data = new_survival))

pdf(file="BRCA_PFI.pdf")
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,
           risk.table = TRUE,
           conf.int = FALSE,
           palette = "nejm",
           legend.title = "Cluster",
           legend.labs = paste("C", sort(unique(survival_data$Cluster))),
           xlab = "Time (days)", 
           ylab = "PFI",
           risk.table.height = 0.25)
dev.off()

}


############### Perform WGCNA (Weighted Gene Co-expression Network Analysis) on C2 and C3 subtypes of the TCGA cohort #################
#BiocManager::install('WGCNA')
library(WGCNA)
# Set working directory
setwd("/400T/yangbo/Lili/immune_type/WGCNA")
## Load data
# Cluster information
cluster <- read.csv("/400T/yangbo/Lili/immune_type/ConsensusClusterResults/Cluster_assignments_K5.csv")
# Sorted log2(FPKM+1) expression data
load("/400T/yangbo/Lili/immune_type/immune_diff/HER2_log2FPKM_sorted.Rdata")
# Load protein-coding genes
gene <- read.table("/400T/reference_genome/hg_19_pro.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

###### C3 ######
# Create grouping information
mach_C3<-which(cluster$Cluster == "3")
C3<-cluster[mach_C3,] #41
expr <- HER2_log2FPKM_sorted[,c(C3$Sample)]
dim(expr)
#[1] 56949    41
# Retain only protein-coding genes
expr <- expr[gene$Gene.name,]
expr <- na.omit(expr)
dim(expr)
#[1] 20481    41
# Transpose matrix (WGCNA requires samples as rows and genes as columns)
expr <- data.frame(t(expr))
dim(expr)
#[1] 41 20481

### 1. Check for missing values and identify outliers ###
gsg = goodSamplesGenes(expr, verbose = 3) #goodSamplesGenes() identifies missing values, low-weight genes, and zero-variance genes.
gsg$allOK #If TRUE, no missing values. If FALSE, remove problematic genes/samples as below.
if (!gsg$allOK) 
{ 
  # Optionally, print removed gene and sample names:
  if (sum(!gsg$goodGenes)>0) 
    printFlush(paste("Removing genes:", paste(names(expr)[!gsg$goodGenes], collapse = ", "))) 
  if (sum(!gsg$goodSamples)>0) 
    printFlush(paste("Removing samples:", paste(rownames(expr)[!gsg$goodSamples], collapse = ", "))) 
  # Remove the problematic genes and samples:
  expr = expr[gsg$goodSamples, gsg$goodGenes] 
}
dim(expr)
#[1] 41 20163

### 2. Cluster all samples to detect outliers ###
sampleTree = hclust(dist(expr), method = "average")
sizeGrWindow(12,9) # Window size
par(cex = 0.6);
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)
# Remove outliers if necessary #
#abline(h = 15, col = "red") # Height to cut tree
#clust = cutreeStatic(sampleTree, cutHeight = 15, minSize = 10)
#table(clust)
#keepSamples = (clust==1)
#datExpr = datExpr0[keepSamples, ]
#nGenes = ncol(datExpr) nSamples = nrow(datExpr)
save(expr,file = "expr.Rdata")
load("expr.Rdata")

### 3. Load phenotype data ###
# Load ESTIMATE immune and stromal scores
estimate_score <- read.table("/400T/yangbo/Lili/immune_type/immune_diff/estimate/estimateScore.txt",header = TRUE, sep = "\t", stringsAsFactors = FALSE)
rownames(estimate_score) <- estimate_score$sample
estimate_score <- estimate_score[,c(1,2)]
estimate_score <- estimate_score[C3$Sample,] # Select C3 subtype data
# Load age data
age <- read.csv("/400T/yangbo/Lili/immune_type/survival/clinical_HER2.csv")
rownames(age) <- age$submitter_id
age <- data.frame(age[,c(6,13)])
age$submitter_id <- gsub("-", ".", age$submitter_id)
rownames(age) <- age$submitter_id
age <- age[C3$Sample,] # Select C3 subtype data
colnames(age) <- c("sample","age")
# Load survival data
survival <- read.csv("/400T/yangbo/Lili/immune_type/survival/survival_HER2.csv")
survival <- survival[,c(3,6)]
survival$sample_id <- gsub("-", ".", survival$sample_id)
rownames(survival) <- survival$sample_id
survival <- survival[C3$Sample,] # Select C3 subtype data
# Combine phenotype data
phentype <- cbind(estimate_score,age,survival)
phentype <- phentype[,-c(3,6)]
save(phentype,file = "phentype.Rdata")
load("phentype.Rdata")
phentype <- phentype[,-1] # Remove stromal score
save(phentype,file = "phentype.Rdata")

## Visualize correlations between phenotype data and gene expression data, reconstruct sample clustering tree
sampleTree2 = hclust(dist(expr), method = "average")
traitColors = numbers2colors(phentype, signed = FALSE) # Use colors to indicate correlation strength
plotDendroAndColors(sampleTree2, traitColors, 
                    groupLabels = names(phentype), 
                    main = "Sample dendrogram and trait heatmap")


### 4. Select optimal soft-thresholding power ###
library(WGCNA)
options(stringsAsFactors = FALSE)
load("expr.Rdata")
load("phentype.Rdata")
# pickSoftThreshold() selects appropriate soft-threshold power to approximate scale-free topology
powers = c(c(1:10), seq(from = 12, to=20, by=2))
sft = pickSoftThreshold(expr, powerVector = powers, verbose = 5)
# Plotting
sizeGrWindow(9, 5)
par(mfrow = c(1,2))
cex1 = 0.9
# Scale-free topology fit index
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],     
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",     
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],     
     labels=powers,cex=cex1,col="red");     
     abline(h=0.85,col="red")  # Recommended threshold is above 0.85
# Mean connectivity
plot(sft$fitIndices[,1], sft$fitIndices[,5], 
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n", 
     main = paste("Mean connectivity")) 
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
# Select optimal threshold
sft$powerEstimate
#[1] 5
softpower <- sft$powerEstimate

### 5. Construct weighted co-expression network and identify gene modules ###
net <- blockwiseModules(
  expr,
  power = softpower,
  maxBlockSize = ncol(expr),
  corType = "pearson", 
  networkType = "unsigned",
  TOMType = "unsigned", 
  minModuleSize = 50,
  mergeCutHeight = 0.3,
  numericLabels = TRUE, 
  saveTOMs = F,
  verbose = 3
)
table(net$colors) 

## Module visualization: cluster dendrogram of genes
moduleColors <- labels2colors(net$colors)
table(moduleColors)
pdf("step5_genes-modules_ClusterDendrogram.pdf",width = 16,height = 12)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                     "Module colors",
                     dendroLabels = FALSE, hang = 0.03,
                     addGuide = TRUE, guideHang = 0.05)
dev.off()
save(net, moduleColors, file = "step5_genes_modules.Rdata")
load("step5_genes_modules.Rdata")


### 6. Associate gene modules with phenotype traits ###
library(WGCNA)
setwd("/400T/yangbo/Lili/immune_type/WGCNA")
rm(list = ls())  
load(file = "expr.Rdata")
load(file = "phentype.Rdata")
load(file = "step5_genes_modules.Rdata")

## Module-trait correlation heatmap
nGenes = ncol(expr);
nSamples = nrow(expr);
MEs0 = moduleEigengenes(expr, moduleColors)$eigengenes
MEs = orderMEs(MEs0)
moduleTraitCor = cor(MEs, phentype, use = "p")
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples);

pdf(file="step6_Module-trait relationships.pdf",width=10,height=12) 
textMatrix = paste(signif(moduleTraitCor, 2), "\n(", 
                   signif(moduleTraitPvalue, 1), ")", sep = "") 
dim(textMatrix) = dim(moduleTraitCor) 
par(mar = c(6, 8.5, 3, 3)) 
labeledHeatmap(Matrix = moduleTraitCor, 
               xLabels = names(phentype), 
               yLabels = names(MEs), 
               ySymbols = names(MEs), 
               colorLabels = FALSE, 
               colors = greenWhiteRed(50), 
               textMatrix = textMatrix, 
               setStdMargins = FALSE, 
               cex.text = 0.5, 
               zlim = c(-1,1), 
               main = paste("Module-trait relationships")) 
dev.off()

## Plot eigengene network
pdf(file="Eigengene dendrogram and Eigengene adjacency heatmap.pdf", width=10, height=12) 
par(cex = 0.9) 
plotEigengeneNetworks(MEs, "", marDendro = c(0,4,1,2), marHeatmap = c(3,4,1,2), cex.lab = 0.8, xLabelsAngle= 90) 
dev.off()

# Blue module (immune) and green module (survival) are of interest
### 7. Gene significance (GS) and module membership (MM) ###
table(moduleColors)
blue_module <- c("blue") # Immune-related
green_module <- c("green") # Survival-related
gene_module <- data.frame(gene=colnames(expr),
                          module=moduleColors)
write.csv(gene_module,file = "step7_gene_moduleColors.csv",row.names = F, quote = F) 
gene_module <- read.csv("step7_gene_moduleColors.csv")
setwd("/400T/yangbo/Lili/immune_type/WGCNA/C3_GO")# Output

## 7.1 Blue module gene set ##
blue_module <- gene_module[which(gene_module$module %in% "blue"),]#1868
blue_module <- blue_module$gene

#### Functional enrichment ####
### GO ###
library(clusterProfiler)
library(topGO)
library(Rgraphviz)
library(pathview)
library(org.Hs.eg.db)
library(DOSE)
library(enrichplot)

gene_t<- bitr(blue_module, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")$ENTREZID
gene_t<- na.omit(gene_t)#1524
GO_gene <- enrichGO(gene = gene_t,
                    OrgDb = org.Hs.eg.db,
                    pvalueCutoff =0.05,
                    qvalueCutoff = 0.05,
                    ont="BP",
                    readable =T)
pdf(file="blue_GO_barplot.pdf",width = 12,height = 12)
barplot(GO_gene, drop = TRUE, showCategory =25) 
dev.off()

pdf(file="blue_GO_dotplot.pdf",width = 12,height = 12)
dotplot(GO_gene,showCategory = 25)
dev.off()

go_res1 <- data.frame(GO_gene)
write.csv(go_res1,"GO_blue.csv")

### KEGG enrichment analysis ###
KEGG_gene <- enrichKEGG(gene_t,
                        organism = "hsa",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05)
pdf(file="blue_KEGG_barplot.pdf",width = 12,height = 12)
barplot(KEGG_gene, showCategory =25)
dev.off()
pdf(file="blue_KEGG_dotplot.pdf",width = 12,height = 12)
dotplot(KEGG_gene,showCategory =25)
dev.off()

kegg_res1 <- data.frame(KEGG_gene)
write.csv(kegg_res1,"KEGG_blue.csv")


## 7.2 Green module gene set ##
green_module <- gene_module[which(gene_module$module %in% "green"),]#880
green_module <- green_module$gene

#### Functional enrichment ####
### GO ###
gene_t<- bitr(green_module, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")$ENTREZID
gene_t<- na.omit(gene_t)#705
GO_gene <- enrichGO(gene = gene_t,
                    OrgDb = org.Hs.eg.db,
                    pvalueCutoff =0.05,
                    qvalueCutoff = 0.05,
                    ont="BP",
                    readable =T)
pdf(file="green_GO_barplot.pdf",width = 12,height = 12)
barplot(GO_gene, drop = TRUE, showCategory =25) 
dev.off()

pdf(file="green_GO_dotplot.pdf",width = 12,height = 12)
dotplot(GO_gene,showCategory = 25)
dev.off()

go_res1 <- data.frame(GO_gene)
write.csv(go_res1,"GO_green.csv")

### KEGG enrichment analysis ###
KEGG_gene <- enrichKEGG(gene_t,
                        organism = "hsa",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05)
pdf(file="green_KEGG_barplot.pdf",width = 12,height = 12)
barplot(KEGG_gene, showCategory =25)
dev.off()

pdf(file="green_KEGG_dotplot.pdf",width = 12,height = 12)
dotplot(KEGG_gene,showCategory =25)
dev.off()

kegg_res1 <- data.frame(KEGG_gene)
write.csv(kegg_res1,"KEGG_green.csv")

### 8. Export genes to Cytoscape (blue and green modules) ###
rm(list = ls())  
setwd("/400T/yangbo/Lili/immune_type/WGCNA")
load(file = "expr.Rdata")
load(file = "phentype.Rdata")
load(file = "step5_genes_modules.Rdata")
module = "green" # Change between "blue" and "green"
setwd("/400T/yangbo/Lili/immune_type/WGCNA/cytoscape")

### Extract genes of interest
gene <- colnames(expr) 
inModule <- moduleColors==module
modgene <- gene[inModule]

### Generate TOM for the module
TOM <- TOMsimilarityFromExpr(expr,power=5)
modTOM <- TOM[inModule,inModule]
dimnames(modTOM) <- list(modgene,modgene)

### Filter top 50 hub genes
nTop = 50
IMConn = softConnectivity(expr[, modgene]) # Calculate connectivity
top = (rank(-IMConn) <= nTop) # Select top 50
filter_modTOM <- modTOM[top, top]

# Export to Cytoscape
cyt <- exportNetworkToCytoscape(filter_modTOM,
                                edgeFile = paste("step8_CytoscapeInput-edges-", paste(module, collapse="-"), ".txt", sep=""),
                                nodeFile = paste("step8_CytoscapeInput-nodes-", paste(module, collapse="-"), ".txt", sep=""),
                                weighted = TRUE,
                                threshold = 0.15,
                                nodeNames = modgene[top], 
                                nodeAttr = moduleColors[inModule][top])

### Filter edges based on weight threshold
blue_module <- read.table("step8_CytoscapeInput-edges-blue.txt",header = TRUE,sep = "\t")
filter_blue_module <- blue_module[which(blue_module$weight > 0.32),]
table(filter_blue_module$toNode)

write.table(  
  x = filter_blue_module,  
  file = "step8_CytoscapeInput-edges-blue1.txt",  
  sep = "\t",         
  row.names = FALSE,    
  col.names = TRUE,     
  quote = FALSE         
)  

green_module <- read.table("step8_CytoscapeInput-edges-green.txt",header = TRUE,sep = "\t")
filter_green_module <- green_module[which(green_module$weight > 0.52),]
table(filter_green_module$fromNode)

write.table(  
  x = filter_green_module,  
  file = "step8_CytoscapeInput-edges-green1.txt",  
  sep = "\t",          
  row.names = FALSE,    
  col.names = TRUE,     
  quote = FALSE         
)  


############################## WGCNA analysis for C2 subtype #################################
# Set working directory
setwd("/400T/yangbo/Lili/immune_type/WGCNA/C2")
library(WGCNA)
## Load data
# Classification information
cluster <- read.csv("/400T/yangbo/Lili/immune_type/ConsensusClusterResults/Cluster_assignments_K5.csv")
# Sorted log2(FPKM+1) expression data
load("/400T/yangbo/Lili/immune_type/immune_diff/HER2_log2FPKM_sorted.Rdata")
# Load coding genes
gene <- read.table("/400T/reference_genome/hg_19_pro.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

###### C2 ######
# Create grouping information
mach_C2<-which(cluster$Cluster == "2")
C2<-cluster[mach_C2,] #14
expr <- HER2_log2FPKM_sorted[,c(C2$Sample)]
dim(expr)
#[1] 56949    14
# Keep only coding genes
expr <- expr[gene$Gene.name,]
expr <- na.omit(expr)
dim(expr)
#[1] 20481    14
# Transpose matrix (WGCNA requires samples as rows and genes as columns)
expr <- data.frame(t(expr))
dim(expr)
#[1] 14 20481

### 1. Check missing values and identify outlier samples ###
gsg = goodSamplesGenes(expr, verbose = 3) # goodSamplesGenes() detects missing values, low weight genes, and zero-variance genes.
gsg$allOK # If TRUE, no missing values exist. If FALSE, remove missing data using the code below.
if (!gsg$allOK) 
{ 
  # Optionally, print the names of genes and samples that are removed: 
  if (sum(!gsg$goodGenes)>0) 
    printFlush(paste("Removing genes:", paste(names(expr)[!gsg$goodGenes], collapse = ", "))) 
  if (sum(!gsg$goodSamples)>0) 
    printFlush(paste("Removing samples:", paste(rownames(expr)[!gsg$goodSamples], collapse = ", "))) 
  # Remove the offending genes and samples from the data: 
  expr = expr[gsg$goodSamples, gsg$goodGenes] 
}
dim(expr)
#[1] 14 19739

### 2. Cluster all samples to detect outliers ###
sampleTree = hclust(dist(expr), method = "average")
sizeGrWindow(12,9) # Plot window size
par(cex = 0.6);
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)
# If there are outliers, remove them #
# Delete outlier samples
abline(h = 115, col = "red") # Threshold height for cutting branches
clust = cutreeStatic(sampleTree, cutHeight = 115, minSize = 10)
# Cut the tree at height 115 and separate outliers
table(clust)
keepSamples = (clust==1)  # Keep non-outlier samples
expr1 = expr[keepSamples, ]  # Remove outliers
nGenes = ncol(expr1)
nSamples = nrow(expr1)
expr <- expr1
save(expr,file = "expr.Rdata")
load("expr.Rdata")

### 3. Load phenotype data ###
# Load immune and stromal scores from estimate
estimate_score <- read.table("/400T/yangbo/Lili/immune_type/immune_diff/estimate/estimateScore.txt",header = TRUE, sep = "\t", stringsAsFactors = FALSE)
rownames(estimate_score) <- estimate_score$sample
estimate_score <- estimate_score[,c(1,2)]
estimate_score <- estimate_score[C2$Sample,] # Select C2 subtype data
# Load age data
age <- read.csv("/400T/yangbo/Lili/immune_type/survival/clinical_HER2.csv")
rownames(age) <- age$submitter_id
age <- data.frame(age[,c(6,13)])
age$submitter_id <- gsub("-", ".", age$submitter_id)
rownames(age) <- age$submitter_id
age <- age[C2$Sample,] # Select C2 subtype data
colnames(age) <- c("sample","age")
# Load survival data
survival <- read.csv("/400T/yangbo/Lili/immune_type/survival/survival_HER2.csv")
survival <- survival[,c(3,6)]
survival$sample_id <- gsub("-", ".", survival$sample_id)
rownames(survival) <- survival$sample_id
survival <- survival[C2$Sample,] # Select C2 subtype
# Combine above data into phenotype data
phentype <- cbind(estimate_score,age,survival)
phentype <- phentype[,-c(3,6)]
phentype <- phentype[,-2] # Remove immune score
# Remove outlier sample data
phentype <- phentype[rownames(expr),]
save(phentype,file = "phentype.Rdata")

## Visualize relationship between phenotype and gene expression, reconstruct sample clustering tree
sampleTree2 = hclust(dist(expr), method = "average")
traitColors = numbers2colors(phentype, signed = FALSE) # Use color to represent association
plotDendroAndColors(sampleTree2, traitColors, 
                    groupLabels = names(phentype), 
                    main = "Sample dendrogram and trait heatmap")

### 4. Select optimal soft-thresholding power ###
library(WGCNA) # Load WGCNA package
options(stringsAsFactors = FALSE) # Enable multithreading
# Load saved data
load("expr.Rdata")
load("phentype.Rdata")
# Select soft-thresholding power (pickSoftThreshold() helps find optimal power value to fit scale-free topology)
powers = c(c(1:10), seq(from = 12, to=20, by=2))
sft = pickSoftThreshold(expr, powerVector = powers, verbose = 5)
# Plotting preparation
sizeGrWindow(9, 5)
par(mfrow = c(1,2))
cex1 = 0.9 # Font size
# Scale-free topology fit index
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],     
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",     
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],     
     labels=powers,cex=cex1,col="red");     
abline(h=0.85,col="red")  # Points above 0.85 are recommended (official threshold)
# Mean connectivity
plot(sft$fitIndices[,1], sft$fitIndices[,5], 
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n", 
     main = paste("Mean connectivity")) 
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
# Select appropriate threshold
sft$powerEstimate
#[1] 10
softpower <- sft$powerEstimate

### 5. Construct weighted co-expression network and identify gene modules ###
net <- blockwiseModules(
  expr,
  power = softpower,
  maxBlockSize = ncol(expr),
  corType = "pearson", # Default is "pearson"; "bicor" is more robust to outliers
  networkType = "unsigned",
  TOMType = "unsigned", 
  minModuleSize = 50,    
  mergeCutHeight = 0.3,  
  numericLabels = TRUE, 
  saveTOMs = F,
  verbose = 3
)
table(net$colors) 

# Explanation of parameters (unchanged code):
# power: selected soft-threshold power
# maxBlockSize: maximum number of genes per block
# corType: correlation method (pearson or bicor)
# networkType: whether negative correlations are considered
# TOMType: type of TOM matrix
# numericLabels: return numeric labels for modules instead of colors
# mergeCutHeight: threshold for merging modules. Higher value = fewer modules
# minModuleSize: minimum number of genes allowed in each module
# Module 0 (grey) indicates genes that are not assigned to any module.

## Module visualization - hierarchical clustering tree
moduleColors <- labels2colors(net$colors)
table(moduleColors)
# Plot module dendrogram and colors
pdf("step5_genes-modules_ClusterDendrogram.pdf",width = 16,height = 12)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
save(net, moduleColors, file = "step5_genes_modules.Rdata")
load("step5_genes_modules.Rdata")

### 6. Associate gene modules with phenotype ###
library(WGCNA)
# Set working directory
setwd("/400T/yangbo/Lili/immune_type/WGCNA/C2")
rm(list = ls())  
load(file = "expr.Rdata")
load(file = "phentype.Rdata")
load(file = "step5_genes_modules.Rdata")

## Heatmap of module-trait correlation
nGenes = ncol(expr);
nSamples = nrow(expr);
# Recalculate module eigengenes
MEs0 = moduleEigengenes(expr, moduleColors)$eigengenes
MEs = orderMEs(MEs0)
moduleTraitCor = cor(MEs, phentype, use = "p"); # Core code for calculating correlation
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples);

pdf(file="step6_Module-trait relationships.pdf",width=10,height=12) 
# Display module-phenotype correlation coefficients and p-values
textMatrix = paste(signif(moduleTraitCor, 2), "\n(", 
                   signif(moduleTraitPvalue, 1), ")", sep = "") 
dim(textMatrix) = dim(moduleTraitCor) 
par(mar = c(6, 8.5, 3, 3)) 
# Display as heatmap
labeledHeatmap(Matrix = moduleTraitCor, 
               xLabels = names(phentype), 
               yLabels = names(MEs), 
               ySymbols = names(MEs), 
               colorLabels = FALSE, 
               colors = greenWhiteRed(50), 
               textMatrix = textMatrix, 
               setStdMargins = FALSE, 
               cex.text = 0.5, 
               zlim = c(-1,1), 
               main = paste("Module-trait relationships")) 
dev.off()

## Plot module eigengene network
pdf(file="Eigengene dendrogram and Eigengene adjacency heatmap.pdf", width=10, height=12) 
par(cex = 0.9) 
plotEigengeneNetworks(MEs, "", marDendro = c(0,4,1,2), marHeatmap = c(3,4,1,2), cex.lab = 0.8, xLabelsAngle= 90) 
dev.off()

# We observed that next we will explore the relationship between this module and stromal traits
### 7. Gene significance (GS) and module membership (MM) ###
table(moduleColors)
# turquoise
# 2015
turquoise_module <- c("turquoise") # stromal-related module
# Extract gene set
gene_module <- data.frame(gene=colnames(expr),
                          module=moduleColors)
write.csv(gene_module,file = "step7_gene_moduleColors.csv",row.names = F, quote = F) 
gene_module <- read.csv("step7_gene_moduleColors.csv")
# Set working directory
setwd("/400T/yangbo/Lili/immune_type/WGCNA/C2/C2_GO") # Output folder

## 7.1 turquoise module gene set ##
turquoise_module <- gene_module[which(gene_module$module %in% "turquoise"),] #2015
turquoise_module <- turquoise_module$gene

#### Functional enrichment analysis ####
### GO ###
# Load required packages
library(clusterProfiler)
library(topGO)
library(Rgraphviz)
library(pathview)
library(org.Hs.eg.db)
library(DOSE)
library(enrichplot)

# Convert gene symbols to ENTREZ IDs
gene_t<- bitr(turquoise_module, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")$ENTREZID
gene_t<- na.omit(gene_t)#1773
# GO enrichment analysis
GO_gene <- enrichGO(gene = gene_t,
                    OrgDb = org.Hs.eg.db,
                    pvalueCutoff =0.05,
                    qvalueCutoff = 0.05,
                    ont="BP",
                    readable =T)
# Barplot
pdf(file="turquoise_GO_barplot.pdf",width = 12,height = 12)
barplot(GO_gene, drop = TRUE, showCategory =25) 
dev.off()
# Dotplot
pdf(file="turquoise_GO_dotplot.pdf",width = 12,height = 12)
dotplot(GO_gene,showCategory = 25)
dev.off()

# Convert GO results to dataframe
go_res1 <- data.frame(GO_gene)
# Save results
write.csv(go_res1,"GO_turquoise.csv")

### KEGG enrichment analysis ###
KEGG_gene <- enrichKEGG(gene_t,
                        organism = "hsa",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05)
# Barplot
pdf(file="turquoise_KEGG_barplot.pdf",width = 12,height = 12)
barplot(KEGG_gene, showCategory =25)
dev.off()
# Dotplot
pdf(file="turquoise_KEGG_dotplot.pdf",width = 12,height = 12)
dotplot(KEGG_gene,showCategory =25)
dev.off()

# Convert KEGG results to dataframe
kegg_res1 <- data.frame(KEGG_gene)
# Save results
write.csv(kegg_res1,"KEGG_turquoise.csv")

### 8. Export genes to Cytoscape (turquoise module) ###
rm(list = ls())  
setwd("/400T/yangbo/Lili/immune_type/WGCNA/C2")# Input
load(file = "expr.Rdata")
load(file = "phentype.Rdata")
load(file = "step5_genes_modules.Rdata")
module = "turquoise" # turquoise module
setwd("/400T/yangbo/Lili/immune_type/WGCNA/C2/cytoscape")# Output

## 1. Extract top variable genes
varGenes <- apply(expr, 2, var)
selectGenes <- order(varGenes, decreasing = TRUE)[1:5000]
expr_top <- expr[, selectGenes]

## 2. Extract module colors for the selected 5000 genes
gene <- colnames(expr)                    
moduleColors_top <- moduleColors[match(selectGenes, 1:ncol(expr))]

## 3. Compute TOM using top genes
TOM <- TOMsimilarityFromExpr(expr_top, power=10)

## 4. Extract genes from the module of interest
inModule <- (moduleColors_top == module)   
modgene <- colnames(expr_top)[inModule]#633
modTOM <- TOM[inModule, inModule]
dimnames(modTOM) <- list(modgene, modgene)


### Filter top 50 genes with highest connectivity
nTop = 50
IMConn = softConnectivity(expr[, modgene]) # Calculate connectivity
top = (rank(-IMConn) <= nTop) # Select top 50
filter_modTOM <- modTOM[top, top]

# Export to Cytoscape
cyt <- exportNetworkToCytoscape(filter_modTOM,
                                edgeFile = paste("step8_CytoscapeInput-edges-", paste(module, collapse="-"), ".txt", sep=""),
                                nodeFile = paste("step8_CytoscapeInput-nodes-", paste(module, collapse="-"), ".txt", sep=""),
                                weighted = TRUE,
                                threshold = 0.15,  # Threshold for weighted edges
                                nodeNames = modgene[top], 
                                nodeAttr = moduleColors_top[inModule][top])

### Filter edges by weight threshold
turquoise_module <- read.table("step8_CytoscapeInput-edges-turquoise.txt",header = TRUE,sep = "\t")
filter_turquoise_module <- turquoise_module[which(turquoise_module$weight > 0.19),]
table(filter_turquoise_module$toNode)
# Save filtered data
write.table(  
  x = filter_turquoise_module,  
  file = "step8_CytoscapeInput-edges-turquoise1.txt",  
  sep = "\t",     
  row.names = FALSE,    
  col.names = TRUE,     
  quote = FALSE         
)  


###############7. Feature selection: selecting marker genes for each class C1–C5 ###################
{
library(limma)
library(dplyr)
library(pheatmap)
library(FactoMineR)
library(factoextra)
library(Rtsne)
library(pROC)
library(MASS)
library(randomForest)

###7.1 Preprocessing & filtering low-expression genes ###
library(limma)
library(dplyr)
setwd("/400T/yangbo/Lili/immune_type/marker_select")
load("/400T/yangbo/Lili/immune_type/immune_diff/HER2_log2FPKM_sorted.Rdata") # Sorted log2FPKM expression values
expr <- HER2_log2FPKM_sorted
group <- read.csv("/400T/yangbo/Lili/immune_type/ConsensusClusterResults/Cluster_assignments_K5.csv") # Cluster information
rownames(group) <- group$Sample
group <- group[order(group[, "Cluster"]), ]

# Alignment check
stopifnot(all(colnames(expr) == rownames(group)))

# Create grouping factor
group_factor <- factor(group$Cluster)
names(group_factor) <- rownames(group)

# (Optional) Remove genes with low informational content: at least 20% of samples with expression > 1 (on log2 scale ≈ FPKM>1)
keep <- rowSums(expr > 1) >= ceiling(ncol(expr) * 0.2)
expr2 <- expr[keep, , drop = FALSE]

### 3. Construct design matrix ###
design <- model.matrix(~0 + group_factor)
colnames(design) <- paste0("C", levels(group_factor))  # C1, C2, C3, C4, C5
rownames(design)=colnames(expr2)

### 4. voom transformation ###
v1 <- voom(expr2, design, normalize.method = "quantile", plot = TRUE)

### 5. Fit linear model ###
fit <- lmFit(v1, design)

### 6. Build contrasts: each class vs other classes ###
contrast.matrix <- makeContrasts(
  C1vsOthers = C1 - (C2+C3+C4+C5)/4,
  C2vsOthers = C2 - (C1+C3+C4+C5)/4,
  C3vsOthers = C3 - (C1+C2+C4+C5)/4,
  C4vsOthers = C4 - (C1+C2+C3+C5)/4,
  C5vsOthers = C5 - (C1+C2+C3+C4)/4,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

### 7. Extract marker genes ###
# Adjustable threshold: adj.P.Val < 0.05 & logFC > 1
marker_list <- lapply(colnames(contrast.matrix), function(ct){
  topTable(fit2, coef = ct, number = Inf, adjust.method = "BH") %>%
    filter(adj.P.Val < 0.05 & logFC > 0.4)
})
names(marker_list) <- colnames(contrast.matrix)
save(marker_list,file = "diff_marker_list.Rdata")
load("diff_marker_list.Rdata")

# All differential expression results
all_marker_list <- lapply(colnames(contrast.matrix), function(ct){
  topTable(fit2, coef = ct, number = Inf, adjust.method = "BH")
})
names(all_marker_list) <- colnames(contrast.matrix)
save(all_marker_list,file = "all_diff_marker_list.Rdata")
load("all_diff_marker_list.Rdata")

# Select top 50 genes per class (non-redundant, only select upregulated genes)
top_n <- 50
selected_genes <- character(0)
candidate_list_unique <- list()

for (cluster_name in names(all_marker_list)) {
  df <- all_marker_list[[cluster_name]] %>%
    tibble::rownames_to_column("Gene") %>%
    arrange(adj.P.Val, desc(logFC)) %>%
    filter(logFC > 0)  # Ensure only upregulated genes are selected
  
  # Remove genes already selected
  df <- df %>% filter(!Gene %in% selected_genes)
  
  # Select top_n genes
  top_df <- head(df, top_n)
  
  # Save
  candidate_list_unique[[cluster_name]] <- top_df
  
  # Update selected genes
  selected_genes <- c(selected_genes, top_df$Gene)
}

# Combine all marker genes for downstream analysis
marker_genes <- unique(unlist(lapply(candidate_list_unique, function(df) df$Gene)))
expr_markers <- expr2[marker_genes, ]
save(candidate_list_unique,expr_markers,file = "top50_candidate_list.Rdata")
load("top50_candidate_list.Rdata")

### 8. PCA visualization ###
expr_markers_t <- t(expr_markers)
pca_res <- PCA(expr_markers_t, graph = FALSE)
pdf("pca_marker_diff.pdf",width = 10,height = 8)
fviz_pca_ind(pca_res,
             habillage = group_factor,
             addEllipses = TRUE,
             ellipse.level = 0.95,
             palette = "jco")
dev.off()

}

###############8. NTP (Nearest Template Prediction) to predict subtypes in validation datasets #####################
{
### Predict subtypes for 9 GEO breast cancer datasets
setwd("/400T/yangbo/Lili/BRCA_GEO") # Working directory
library(remotes)
remotes::install_github("peterawe/CMScaller")
library(CMScaller)


######GSE20685######
###1. Read and process GEO data###
library(GEOquery)
library(limma)
library(affy)
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE20685") # Working directory
# Read GSE expression matrix
expr <- read.table("GSE20685_series_matrix.txt.gz",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   comment.char = "!")   # Skip comments
rownames(expr) <- expr[,1]
expr <- expr[,-1]

# Read GPL annotation file
platform <- read.table("GPL570-55999.txt",
                       header = TRUE, sep = "\t", quote = "",
                       stringsAsFactors = FALSE, comment.char = "#")
platform$Gene.Symbol <-data.frame(sapply(platform$Gene.Symbol,function(x)unlist(strsplit(x,"///"))[1]),stringsAsFactors=F)[,1] # Keep the first gene name
platform <- platform[platform$Gene.Symbol!= "", ]

# Create a data frame to keep original row names & expression data
exp_df <- data.frame(ID = rownames(expr),  expr, stringsAsFactors = FALSE)
data <- platform[,c(1,11)]
# Match
exp_data <- merge(exp_df, data, by = "ID", all.x = TRUE)
exp_data <- na.omit(exp_data) # Remove unmatched NA records

# Check how many duplicated Gene symbols
table(duplicated(exp_data$Gene.Symbol))
exp_data<-exp_data[,-1]
exp_unique <- exp_data[!duplicated(exp_data$Gene.Symbol), ]
rownames(exp_unique)<-exp_unique$Gene.Symbol
exp_unique<-exp_unique[,-ncol(exp_unique)]

# Summary statistics
exp_matrix <- as.matrix(exp_unique)
summary(as.numeric(exp_matrix))

# No need for background correction and quantile normalization, as stated in GEO documentation:
# Processed by MAS5.0 (standard Affymetrix software)
# Trimmed mean scaling = 500
# log2 transformation
# quantile normalization

# limma background correction (optional)
#exp_unique <- backgroundCorrect(exp_unique, method="normexp")
# limma normalization (optional)
#exp_unique <- normalizeBetweenArrays(exp_unique, method="quantile")#327
save(exp_unique, file="exp_unique.Rdata")

###2. Build template###
# Load top50 markers
load("/400T/yangbo/Lili/immune_type/marker_select/top50_candidate_list.Rdata")
# Set working directory
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE20685")
# Load processed expression data
load("exp_unique.Rdata")
# Build template
geneSets <- lapply(candidate_list_unique, function(df) {
  unique(as.character(df$Gene))  # Extract Gene column and remove duplicates
})
names(geneSets) <- c("C1","C2","C3","C4","C5")
template_df <- ntpMakeTemplates(geneSets,resDEG = FALSE)

### Nearest Template Prediction (NTP) to predict sample subtypes (C1–C5) ###
ntp_result <- ntp(
                 exp_unique,
                 templates = template_df,
                 nPerm = 1000,
                 distance = "cosine",
                 nCores = 1,
                 seed = 123,
                 verbose = TRUE,
                 doPlot = FALSE
                 )
save(ntp_result,file = "GSE20685_ntp_result.Rdata")

#####GSE20711######
###1. Read and process GEO data###
library(GEOquery)
library(limma)
library(affy)
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE20711") # Working directory
# Read GSE expression matrix
expr <- read.table("GSE20711_series_matrix.txt.gz",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   comment.char = "!")   # Skip comments
rownames(expr) <- expr[,1]
expr <- expr[,-1]

# Read annotation
library(Biobase)  # pData() from Biobase
anno <- parseGEO("GSE20711_series_matrix.txt.gz")
pheno <- pData(anno@phenoData)

# Read GPL platform annotation
platform <- read.table("GPL570-55999.txt",
                       header = TRUE, sep = "\t", quote = "",
                       stringsAsFactors = FALSE, comment.char = "#")
platform$Gene.Symbol <-data.frame(sapply(platform$Gene.Symbol,function(x)unlist(strsplit(x,"///"))[1]),stringsAsFactors=F)[,1] # Keep first gene name
platform <- platform[platform$Gene.Symbol!= "", ]

# Build data frame to keep ID and expression
exp_df <- data.frame(ID = rownames(expr),  expr, stringsAsFactors = FALSE)
data <- platform[,c(1,11)]
# Match
exp_data <- merge(exp_df, data, by = "ID", all.x = TRUE)
exp_data <- na.omit(exp_data) # Remove NA

# Check duplicated genes
table(duplicated(exp_data$Gene.Symbol))
exp_data<-exp_data[,-1]
exp_unique <- exp_data[!duplicated(exp_data$Gene.Symbol), ]
rownames(exp_unique)<-exp_unique$Gene.Symbol
exp_unique<-exp_unique[,-ncol(exp_unique)]

# Summary statistics
exp_matrix <- as.matrix(exp_unique)
summary(as.numeric(exp_matrix))

# Filter HER2+ positive samples
result <- pheno[grepl("HER2\\+", pheno$characteristics_ch1.9), ]
HER2_exp_unique <- exp_unique[,result$geo_accession]
save(HER2_exp_unique, file="HER2_exp_unique.Rdata")

###2. Build template###
library(CMScaller)
# Load top50 marker genes
load("/400T/yangbo/Lili/immune_type/marker_select/top50_candidate_list.Rdata")
# Set working directory
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE20711")
# Load preprocessed GSE20711 expression data
load("HER2_exp_unique.Rdata")
# Scale expression matrix rows
HER2_exp_scale <- t(scale(t(HER2_exp_unique)))
# Build template
geneSets <- lapply(candidate_list_unique, function(df) {
  unique(as.character(df$Gene))  # Extract Gene column and remove duplicates
})
names(geneSets) <- c("C1","C2","C3","C4","C5")
template_df <- ntpMakeTemplates(geneSets,resDEG = FALSE)

### NTP: Predict sample subtypes ###
ntp_result <- ntp(
  HER2_exp_scale,
  templates = template_df,
  nPerm = 1000,
  distance = "cosine",
  nCores = 1,
  seed = 123,
  verbose = TRUE,
  doPlot = FALSE
)
save(ntp_result,file = "GSE20711_ntp_result.Rdata")
load("GSE20711_ntp_result.Rdata")

# Filter predictions with FDR < 0.05
ntp_cluster <- ntp_result[which(ntp_result$FDR <= 0.05),]
ntp_cluster <- ntp_cluster[,c(1,8)]
ntp_cluster$sample <- rownames(ntp_cluster)

# Set predictions with FDR > 0.05 as "other"
ntp_cluster <- ntp_result
levels(ntp_cluster$prediction) <- c(levels(ntp_cluster$prediction), "other")
ntp_cluster$prediction[ntp_cluster$FDR > 0.05] <- "other"
ntp_cluster <- ntp_cluster[,c(1,8)]
ntp_cluster$sample <- rownames(ntp_cluster)

### Build Surv object and fit KM curve ###
library(survival)
library(survminer)
# Load survival data
load("/400T/yangbo/Lili/BRCA_GEO_data/GSE20711/GSE20711survival.Rdata")
survival <- GSE20711_survival[rownames(ntp_cluster),]
survival <- data.frame(survival)
survival$sample <- rownames(survival) 

# Merge survival and prediction data
survival_data <- merge(survival, ntp_cluster,
                       by.x = "sample", by.y = "sample")

rownames(survival_data) <- survival_data$sample

# Convert time column to numeric
survival_data$OS.time <- as.numeric(survival_data$OS.time)

# Convert event column to integer (remove whitespace first)
survival_data$OS.event <- as.integer(gsub("\\s+", "", survival_data$OS.event))

# Build Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)

# Fit KM
fit <- survfit(surv_obj ~ prediction, data = survival_data)
pdf(file="BRCA_OS.pdf")

### Plot KM curve ###
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank P value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Show confidence intervals
           palette = "nejm",       # Or "jco", "lancet", etc.
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$prediction)),
           xlab = "Time (year)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()

# Save processed survival data
save(survival_data, file="survival_data.Rdata")

### Compare immune group and stroma group ###
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE20711")
library(dplyr)
load("survival_data.Rdata")
survival_data <- survival_data %>%
  mutate(
    group = case_when(
      prediction %in% c("C1", "C3", "C5") ~ "Immune",  # Immune group
      prediction %in% c("C2", "C4")       ~ "Stroma",  # Stroma group
      TRUE                             ~ NA_character_  # Other cases
    )
  )
}

### Plot KM curve ###
# Construct Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)
# KM fitting
fit <- survfit(surv_obj ~ group, data = survival_data)
pdf(file="BRCA_OS_other.pdf")
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank test p-value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Whether to show confidence interval
           palette = "nejm",       # Or choose "jco", "lancet", etc. (color scheme)
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$group)),
           xlab = "Time (year)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()

# Save the processed survival data
save(survival_data, file="survival_data.Rdata")



######GSE21653######
### 1. Read and process GEO data ###
library(GEOquery)
library(limma)
library(affy)
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE21653") # Working directory
# Read GSE expression matrix
expr <- read.table("GSE21653_series_matrix.txt.gz",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   comment.char = "!")   # Skip comments
rownames(expr) <- expr[,1]
expr <- expr[,-1]

## Read annotation files ##
library(Biobase)  # pData() comes from Biobase package
anno <- parseGEO("GSE21653_series_matrix.txt.gz")
load("anno.Rdata")
pheno <- pData(anno@phenoData)

# Read GPL platform annotation file
platform <- read.table("GPL570-55999.txt",
                       header = TRUE, sep = "\t", quote = "",
                       stringsAsFactors = FALSE, comment.char = "#")
platform$Gene.Symbol <-data.frame(sapply(platform$Gene.Symbol,function(x)unlist(strsplit(x,"///"))[1]),stringsAsFactors=F)[,1] # Keep the first gene name
platform <- platform[platform$Gene.Symbol!= "", ]

# Create a dataframe to save original exp1 row names and expression data
exp_df <- data.frame(ID = rownames(expr),  expr, stringsAsFactors = FALSE)
data <- platform[,c(1,11)]
# Match
exp_data <- merge(exp_df, data, by = "ID", all.x = TRUE)
exp_data <- na.omit(exp_data) # Remove unmatched NA values
# Check number of duplicated Gene symbols
table(duplicated(exp_data$Gene.Symbol))
exp_data<-exp_data[,-1]
exp_unique <- exp_data[!duplicated(exp_data$Gene.Symbol), ]
rownames(exp_unique)<-exp_unique$Gene.Symbol
exp_unique<-exp_unique[,-ncol(exp_unique)]
# Summary statistics
exp_matrix <- as.matrix(exp_unique)
summary(as.numeric(exp_matrix))
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#1.700   3.520   4.970   5.357   6.930  14.420 
# Filter HER2+ positive samples
result1 <- pheno[grepl("ERBB2", pheno$characteristics_ch1.9), ]
result2 <- pheno[grepl("ERBB2", pheno$characteristics_ch1.10), ]
result3 <- pheno[grepl("ERBB2", pheno$characteristics_ch1.11), ]
result4 <- pheno[grepl("ERBB2", pheno$characteristics_ch1.12), ]
result  <- pheno[c(result1$geo_accession,result2$geo_accession,result3$geo_accession,result4$geo_accession),]
HER2_exp_unique <- exp_unique[,result$geo_accession]
save(HER2_exp_unique, file="HER2_exp_unique.Rdata")

### 2. Construct templates ###
library(CMScaller)
# Load top 50 differentially expressed genes
load("/400T/yangbo/Lili/immune_type/marker_select/top50_candidate_list.Rdata")
# Set working directory
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE21653")
# Load processed GSE21653 expression data
load("HER2_exp_unique.Rdata")
# Scale rows of the expression matrix
HER2_exp_scale <- t(scale(t(HER2_exp_unique)))
# Construct templates
geneSets <- lapply(candidate_list_unique, function(df) {
  unique(as.character(df$Gene))  # Extract Gene column and remove duplicates
})
names(geneSets) <- c("C1","C2","C3","C4","C5")
template_df <- ntpMakeTemplates(geneSets,resDEG = FALSE)

### Nearest Template Prediction (NTP) to predict sample types (C1-C5) ###
ntp_result <- ntp(
  HER2_exp_scale,
  templates = template_df,
  nPerm = 1000,
  distance = "cosine",
  nCores = 1,
  seed = 123,
  verbose = TRUE,
  doPlot = FALSE
)
save(ntp_result,file = "GSE21653_ntp_result.Rdata")
load("GSE21653_ntp_result.Rdata")
# Filter predictions with FDR < 0.05
ntp_cluster <- ntp_result[which(ntp_result$FDR <= 0.05),]
ntp_cluster <- ntp_cluster[,c(1,8)]
ntp_cluster$sample <- rownames(ntp_cluster)

### Construct Surv object and fit KM curve ###
library(survival)
library(survminer)
# Load survival data
load("/400T/yangbo/Lili/BRCA_GEO_data/GSE21653/GSE21653survival.Rdata")
common_sample <- intersect(rownames(ntp_cluster),rownames(GSE21653_survival))
ntp_cluster <- ntp_cluster[common_sample,]
survival <- GSE21653_survival[common_sample,]
survival <- data.frame(survival)
survival$sample <- rownames(survival) 
# Merge data
survival_data <- merge(survival, ntp_cluster,
                       by.x = "sample", by.y = "sample")

rownames(survival_data) <- survival_data$sample
# Convert time column to numeric (remove spaces automatically)
survival_data$OS.time <- as.numeric(survival_data$OS.time)
# Convert event column to integer (remove spaces first)
survival_data$OS.event <- as.integer(gsub("\\s+", "", survival_data$OS.event))
# Construct Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)
# KM fitting
fit <- survfit(surv_obj ~ prediction, data = survival_data)
survival_data$prediction<-as.character(survival_data$prediction)
new_survival<-survival_data[survival_data$prediction%in%c('C2','C3'),]
new_surv_obj <- Surv(time = new_survival$OS.time, event = new_survival$OS.event)
new_fit <- survfit(new_surv_obj ~ prediction, data = new_survival)
summary(coxph(new_surv_obj ~ prediction, data = new_survival))

pdf(file="BRCA_OS.pdf")
### Plot KM curve ###
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank test p-value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Whether to show confidence interval
           palette = "nejm",       # Or choose "jco", "lancet", etc. (color scheme)
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$prediction)),
           xlab = "Time (month)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()
# Save processed survival data
save(survival_data, file="survival_data.Rdata")

### Compare Immune group and Stroma group ###
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE21653")
library(dplyr)
load("survival_data.Rdata")
survival_data <- survival_data %>%
  mutate(
    group = case_when(
      prediction %in% c("C1", "C3", "C5") ~ "Immune",  # Immune group
      prediction %in% c("C2", "C4")       ~ "Stroma",  # Stroma group
      TRUE                             ~ NA_character_  # Handle other cases
    )
  )

### Plot KM curve ###
# Construct Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)
# KM fitting
fit <- survfit(surv_obj ~ group, data = survival_data)
pdf(file="BRCA_OS_other.pdf")
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank test p-value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Whether to show confidence interval
           palette = "nejm",       # Or choose "jco", "lancet", etc. (color scheme)
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$group)),
           xlab = "Time (year)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()

# Save processed survival data
save(survival_data, file="survival_data.Rdata")

######GSE88770######
###1. Read and organize GEO data###
library(GEOquery)
library(limma)
library(affy)
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE88770") # Set working directory
# Read GSE expression matrix
expr <- read.table("GSE88770_series_matrix.txt.gz",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   comment.char = "!")   # Skip comment lines
rownames(expr) <- expr[,1]
expr <- expr[,-1]

## Read annotation file ##
library(Biobase)  # pData() comes from Biobase package
anno <- parseGEO("GSE88770_series_matrix.txt.gz")
load("anno.Rdata")
pheno <- pData(anno@phenoData)

# Read GPL platform annotation file
platform <- read.table("GPL570-55999.txt",
                       header = TRUE, sep = "\t", quote = "",
                       stringsAsFactors = FALSE, comment.char = "#")
platform$Gene.Symbol <-data.frame(sapply(platform$Gene.Symbol,function(x)unlist(strsplit(x,"///"))[1]),stringsAsFactors=F)[,1] # Keep the first gene symbol
platform <- platform[platform$Gene.Symbol!= "", ]

# Create a dataframe to store original row names and expression data
exp_df <- data.frame(ID = rownames(expr),  expr, stringsAsFactors = FALSE)
data <- platform[,c(1,11)]
# Merge
exp_data <- merge(exp_df, data, by = "ID", all.x = TRUE)
exp_data <- na.omit(exp_data) # Remove unmatched NA values
# Check how many duplicated gene symbols
table(duplicated(exp_data$Gene.Symbol))
exp_data<-exp_data[,-1]
exp_unique <- exp_data[!duplicated(exp_data$Gene.Symbol), ]
rownames(exp_unique)<-exp_unique$Gene.Symbol
exp_unique<-exp_unique[,-ncol(exp_unique)]
# Summary statistics
exp_matrix <- as.matrix(exp_unique)
summary(as.numeric(exp_matrix))
# Min.  1st Qu.  Median   Mean  3rd Qu.  Max. 
#2.063   3.932   5.584   5.982   7.751  14.891 
# Filter HER2+ positive samples
result <- pheno[grepl("Positive", pheno$characteristics_ch1.8), ]
HER2_exp_unique <- exp_unique[,result$geo_accession]
save(HER2_exp_unique, file="HER2_exp_unique.Rdata")

###2. Construct templates###
library(CMScaller)
# Load top 50 differential expression genes
load("/400T/yangbo/Lili/immune_type/marker_select/top50_candidate_list.Rdata")
# Set working directory
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE88770")
# Load processed GSE88770 expression data
load("HER2_exp_unique.Rdata")
# Scale normalize the rows of expression matrix
HER2_exp_scale <- t(scale(t(HER2_exp_unique)))
# Build templates
geneSets <- lapply(candidate_list_unique, function(df) {
  unique(as.character(df$Gene))  # Extract Gene column and remove duplicates
})
names(geneSets) <- c("C1","C2","C3","C4","C5")
template_df <- ntpMakeTemplates(geneSets,resDEG = FALSE)

### NTP prediction: predict sample subtypes (C1-C5) in validation data ###
ntp_result <- ntp(
  HER2_exp_scale,
  templates = template_df,
  nPerm = 1000,
  distance = "cosine",
  nCores = 1,
  seed = 123,
  verbose = TRUE,
  doPlot = FALSE
)
save(ntp_result,file = "GSE88770_ntp_result.Rdata")
load("GSE88770_ntp_result.Rdata")
# Filter predictions with FDR<0.05
ntp_cluster <- ntp_result[which(ntp_result$FDR <= 0.05),]
ntp_cluster <- ntp_cluster[,c(1,8)]
ntp_cluster$sample <- rownames(ntp_cluster)
# Assign FDR>0.05 predictions as "other" for comparison
# ntp_cluster <- ntp_result
# levels(ntp_cluster$prediction) <- c(levels(ntp_cluster$prediction), "other")
# ntp_cluster$prediction[ntp_cluster$FDR > 0.05] <- "other"
# ntp_cluster <- ntp_cluster[,c(1,8)]
# ntp_cluster$sample <- rownames(ntp_cluster)

### Construct Surv object and fit KM curve ###
library(survival)
library(survminer)
# Load survival data
load("/400T/yangbo/Lili/BRCA_GEO_data/GSE88770/GSE88770survival.Rdata")
common_sample <- intersect(rownames(ntp_cluster),rownames(GSE88770_survival))
ntp_cluster <- ntp_cluster[common_sample,]
survival <- GSE88770_survival[common_sample,]
survival <- data.frame(survival)
survival$sample <- rownames(survival) 
# Merge data
survival_data <- merge(survival, ntp_cluster,
                       by.x = "sample", by.y = "sample")

rownames(survival_data) <- survival_data$sample
# Convert time column to numeric (remove whitespace automatically)
survival_data$OS.time <- as.numeric(survival_data$OS.time)
# Convert event column to numeric (remove whitespace first)
survival_data$OS.event <- as.integer(gsub("\\s+", "", survival_data$OS.event))
# Construct Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)
# KM fit
fit <- survfit(surv_obj ~ prediction, data = survival_data)
pdf(file="BRCA_OS.pdf")
### Plot KM curve ###
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank test p-value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Show confidence interval
           palette = "nejm",       # Or choose "jco", "lancet", etc.
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$prediction)),
           xlab = "Time (year)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()
# Save organized survival data
save(survival_data, file="survival_data.Rdata")



### Compare C5 subtype with other subtypes ###
load("survival_data.Rdata")
library(dplyr)
survival_data$subtype <- survival_data$prediction
# Replace other subtypes as "other"
survival_data <- survival_data %>%
  mutate(
    subtype = case_when(
      subtype == "C5" ~ "C5",        # Keep C5
      grepl("^C[1-4]$", subtype) ~ "other",  # Match C1-C4
      TRUE ~ as.character(subtype)    # Keep other non-C values unchanged
    )
  )

### Plot KM curve ###
# Construct Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)
# KM fit
fit <- survfit(surv_obj ~ subtype, data = survival_data)
pdf(file="BRCA_OS_other.pdf")
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank test p-value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Show confidence interval
           palette = "nejm",       # Or choose "jco", "lancet", etc. (color scheme)
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$subtype)),
           xlab = "Time (year)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()
# Save organized survival data
save(survival_data, file="survival_data.Rdata")


###### Merge six sets of prognostic data for analysis (samples correctly predicted by NTP) ######
library(survival)
library(survminer)
## Set working directory ##
setwd("/400T/yangbo/Lili/BRCA_GEO/survival") # Save integrated survival data

## Load validation datasets ##
# GSE20711
load("../GSE20711/survival_data.Rdata")
GSE20711 <- survival_data
rm(survival_data)
# GSE21653
load("../GSE21653/survival_data.Rdata")
GSE21653 <- survival_data
rm(survival_data)
GSE21653 <- GSE21653[,c(1:3,9,10)]
# Convert survival time to years
GSE21653$OS.time <- GSE21653$OS.time/12
# GSE48390
load("../GSE48390/survival_data.Rdata")
GSE48390 <- survival_data
rm(survival_data)
# GSE88770
load("../GSE88770/survival_data.Rdata")
GSE88770 <- survival_data
rm(survival_data)
GSE88770 <- GSE88770[,c("sample","OS.event","OS.time","prediction","FDR")]

## Merge four survival datasets ##
survival_data <- rbind(GSE20711[,1:5], GSE21653, GSE48390[,1:5], GSE88770)
# Construct Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)
# KM fit
fit <- survfit(surv_obj ~ prediction, data = survival_data)

survival_data$prediction <- as.character(survival_data$prediction)
new_survival <- survival_data[survival_data$prediction %in% c('C2','C3'),]
new_surv_obj <- Surv(time = new_survival$OS.time, event = new_survival$OS.event)
new_fit <- survfit(new_surv_obj ~ prediction, data = new_survival)
summary(coxph(new_surv_obj ~ prediction, data = new_survival))
pdf(file="BRCA_OS.pdf")
### Plot KM curve ###
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank test p-value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Show confidence interval
           palette = "nejm",       # Or choose "jco", "lancet", etc. (color scheme)
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$prediction)),
           xlab = "Time (year)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()

## Compare Immune group and Stroma group ##
setwd("/400T/yangbo/Lili/BRCA_GEO/survival")
library(dplyr)
load("survival_data.Rdata")
survival_data <- survival_data %>%
  mutate(
    group = case_when(
      prediction %in% c("C1", "C3", "C5") ~ "Immune",  # Immune group
      prediction %in% c("C2", "C4")       ~ "Stroma",  # Stroma group
      TRUE                             ~ NA_character_  # Handle other cases
    )
  )

### Plot KM curve ###
# Construct Surv object
surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS.event)
# KM fit
fit <- survfit(surv_obj ~ group, data = survival_data)
pdf(file="BRCA_OS_other.pdf")
ggsurvplot(fit,
           data = survival_data,
           pval = TRUE,            # Show log-rank test p-value
           risk.table = TRUE,      # Show risk table
           conf.int = FALSE,       # Show confidence interval
           palette = "nejm",       # Or choose "jco", "lancet", etc. (color scheme)
           legend.title = "Cluster",
           legend.labs = sort(unique(survival_data$group)),
           xlab = "Time (year)", 
           ylab = "Overall survival probability",
           risk.table.height = 0.25)
dev.off()

# Save organized survival data
save(survival_data, file="survival_data.Rdata")


############### 10. Plot heatmap of NTP prediction results ######################
{
# GSE20711 / GSE21653 / GSE48390 / GSE88770
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
# Load top 50 differentially expressed genes
load("/400T/yangbo/Lili/immune_type/marker_select/top50_candidate_list.Rdata")
# Set working directory
setwd("/400T/yangbo/Lili/BRCA_GEO/GSE20711") # GSE20711 / GSE21653 / GSE48390 / GSE88770
# Load processed expression data
load("HER2_exp_unique.Rdata")
# Scale rows of expression matrix
HER2_exp_scale <- t(scale(t(HER2_exp_unique)))
# Load predicted cluster data
load("GSE20711_ntp_result.Rdata") # GSE20711 / GSE21653 / GSE48390 / GSE88770
# Filter predictions with FDR < 0.05
ntp_cluster <- ntp_result[which(ntp_result$FDR <= 0.05),]
ntp_cluster <- ntp_cluster[,c(1,8)]
ntp_cluster$sample <- rownames(ntp_cluster)

# Prepare marker genes ----
# geneSets: list(C1=..., C2=..., ...) constructed previously
geneSets <- lapply(candidate_list_unique, function(df) {
  unique(as.character(df$Gene))  # Extract Gene column and remove duplicates
})
marker_list <- geneSets
marker_genes <- unique(unlist(marker_list))

# Extract expression matrix (scaled HER2_exp_scale)
plot_mat <- HER2_exp_scale[intersect(rownames(HER2_exp_scale), marker_genes), ntp_cluster$sample]

# Sample annotation (using NTP prediction results)
sample_anno <- data.frame(
  Cluster = factor(ntp_cluster$prediction, levels = c("C1","C2","C3","C4","C5"))
)
rownames(sample_anno) <- ntp_cluster$sample

# Define colors ----
anno_colors <- list(
  Cluster = c(
    C1 = "#E41A1C", 
    C2 = "#377EB8", 
    C3 = "#4DAF4A", 
    C4 = "#984EA3", 
    C5 = "#FF7F00"
  )
)
col_fun <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))  # Z-score color scale

# Row split: based on which cluster the marker belongs to ----
gene2cluster <- unlist(lapply(names(marker_list), function(cl){
  setNames(rep(cl, length(marker_list[[cl]])), marker_list[[cl]])
}))
gene2cluster <- gene2cluster[rownames(plot_mat)]  # Maintain order

row_split <- factor(gene2cluster, levels = c("C1","C2","C3","C4","C5"))

# Column annotation (sample classification) ----
ha_col <- HeatmapAnnotation(
  Cluster = sample_anno$Cluster,
  col = anno_colors,
  annotation_legend_param = list(Cluster = list(title = "NTP Cluster"))
)

# Plot ComplexHeatmap ----
pdf("ComplexHeatmap.pdf", width = 8, height = 12)
Heatmap(
  plot_mat,
  name = "Z-score",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split,          # Row split: cluster each marker belongs to
  top_annotation = ha_col,        # Sample annotation
  show_row_names = TRUE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 6),
  column_split = sample_anno$Cluster,  # Column split: predicted sample subtype
  border = FALSE
)
dev.off()
}


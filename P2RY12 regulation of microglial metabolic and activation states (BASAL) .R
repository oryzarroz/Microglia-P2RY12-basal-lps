#Load packages
#library(htmltools)
library(DESeq2)
library(ggrepel)# Avoid overlapping labels
library(ggplot2)
library(reshape)
#library(KEGGREST)
library(apeglm)
library(clusterProfiler)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(dplyr)
#library(SummarizedExperiment)
#BiocManager::install("RDAVIDWebService", force = TRUE)
#library(RDAVIDWebService)
#Importing data for to use DESeq
count_data2024<-read.csv('Eyo_lab_RNAseq_data_Analysis_July_2024_Count_Table-txi-normcounts.csv', header=TRUE, sep = ',', dec=".")
# Define columns/rows to remove
cols_to_remove <- c("FWT_2", "MWT_5")
# Remove these columns from count_data2024
count_data2024<- count_data2024[, !colnames(count_data2024) %in% cols_to_remove]
# Check the updated column names
colnames(count_data2024)
#Metadata
col_data2024<-read.csv('ColData2024.csv', sep = ',', row.names = 1)
# Remove same rows from col_data2024 (metadata)
col_data2024 <- col_data2024[!rownames(col_data2024) %in% cols_to_remove, ]
col_data2024
#Eploring
colnames(count_data2024)
head(count_data2024)
rownames(col_data2024)
#Transforming data into matrix
countDataMatrix2024 <- as.matrix(count_data2024[,-1])   # Extract counts & Ignore first column (geneID) and first row (sample names)
mode(countDataMatrix2024) <- "integer"   # Convert to integer
rownames(countDataMatrix2024) <- count_data2024[,1]     # Set rownames to geneIDs
#All row names and col names the same?
colnames(countDataMatrix2024)
rownames(col_data2024)
all(colnames(countDataMatrix2024) %in% rownames(col_data2024))
#Same order?
all(colnames(countDataMatrix2024) == rownames(col_data2024))
#DESeqDataSet Object
ddsFullx <-  DESeqDataSetFromMatrix(countDataMatrix2024, 
                                    col_data2024, 
                                    ~ sex + genotype + sex:genotype)

#Removing low values: at least 5 reads reads
keep <- rowSums(counts(ddsFullx)) >= 5
ddsFullx1 <- ddsFullx[keep,]
# Write out normalized counts
#library(tidyverse)
ddsFullx1 <- estimateSizeFactors(ddsFullx1)
ddsFullx1 %>% counts(normalized=TRUE) %>% write.csv("/Users/aidaoryzalopezortiz/Documents/Bulk RNAseq_2024/Eyo_lab_RNAseq_data_Analysis_July_2024_Count_Table-txi-normcounts.csv")
#Exploring counts
# Get log2 counts VST
vsdwk <- vst(ddsFullx1,blind=TRUE)
#############################Data dispersion (boxplot)#############################
boxplot(assay(vsdwk), xlab="", ylab="Log2 counts per million",las=2,main="Normalized Distributions")
# Adding a blue horizontal line that corresponds to the median logCPM
abline(h=median(assay(vsdwk)), col="red")

####################################Deconvolution Analysis: Design from UVA Bioninformatic Core###################################
#Need to take normalized count data
#To make the gene name identical to single-cell data I am going to change all the gene names into CAPS

## Music installation was giving the following errors. Got solved by installing individual package

## ERROR: dependencies ‘TOAST’, ‘Biobase’, ‘SingleCellExperiment’ are not available for package ‘MuSiC’
#install.packages('devtools')
#install.packages('BiocManager')
#library(BiocManager)
#BiocManager::install("Biobase")
#library(Biobase)
#BiocManager::install("SingleCellExperiment")
#library(SingleCellExperiment)
#BiocManager::install("TOAST")
#library(TOAST)
#devtools::install_github('xuranw/MuSiC')
#library(MuSiC)
#BiocManager::install("Seurat")
#library(Seurat)
#library("stringr")
#Load the common genes that are present is both the dataset (single cell and bulk RNAseq data)
Common_Gene_Name <- read.table("/Users/aidaoryzalopezortiz/Documents/Bulk RNAseq_2024/Common_Gene_Name.txt")
Common_Gene_Name_list <- (Common_Gene_Name$V1)
#Load the single cell data and the phenodata.
gene_exprs.matrix <- as.matrix(read.table("/Users/aidaoryzalopezortiz/Documents/Bulk RNAseq_2024/gene_expression_matrix.txt", header=TRUE, row.names=1))
dim(gene_exprs.matrix)
Common_gene_exprs.matrix <- gene_exprs.matrix[Common_Gene_Name_list,]
pheno.matrix <- read.table("/Users/aidaoryzalopezortiz/Documents/Bulk RNAseq_2024/phenodata.txt", header=TRUE, row.names=1)
dim(Common_gene_exprs.matrix)
#We will be using 14,723 genes for this analysis
#Make sce object
library(SingleCellExperiment)
library(S4Vectors)

#update.packages("SingleCellExperiment")
scobjc <- CreateSeuratObject(counts = Common_gene_exprs.matrix, project = "single_cell") ## Input count matrix
scobjc
#AddMetaData(object = s_obj, metadata = meta, col.name = 'cell_subset')
scobj <- AddMetaData(object = scobjc, metadata = pheno.matrix)

# Example conversion
# Extract count matrix
count_matrixdcv <- GetAssayData(scobj, assay = "RNA", slot = "counts")
# Convert to a dense matrix if needed
count_matrix_dense <- as.matrix(count_matrixdcv)
# Prepare colData and rowData
colData <- DataFrame(scobj@meta.data)
rowData <- DataFrame(gene_id = rownames(count_matrix_dense))

# Create SingleCellExperiment object
str(scobj)
scobjmtx<-as.matrix(scobj)
is.matrix(count_matrix_dense)
# Create SingleCellExperiment object
sce <- SingleCellExperiment(
  assays = list(counts = count_matrix_dense),
  colData = colData,
  rowData = rowData
)

# Check the SingleCellExperiment object
sce

#Load the modified bulk RNAseq data and the phenodata
gene_exprs.matrix_bulk <- read.csv("/Users/aidaoryzalopezortiz/Documents/Bulk RNAseq_2024/Eyo_lab_RNAseq_data_Analysis_July_2024_Count_Table-txi-normcounts_gene_names_caps.csv", row.names=1)
dim(gene_exprs.matrix_bulk)
Common_gene_exprs.matrix_bulk <- gene_exprs.matrix_bulk[Common_Gene_Name_list,]
pheno.matrix_bulk <- read.table("/Users/aidaoryzalopezortiz/Documents/Bulk RNAseq_2024/ColData2024.csv", header = TRUE, sep = ",", row.names=1)
dim(Common_gene_exprs.matrix_bulk)
#Make Bulk.eset object
metadata_bulk <- data.frame(labelDescription= c("sex", "genotype", "sex genotype"), row.names=c("sex", "genotype", "sex_genotype"))
Bulk.eset = ExpressionSet(assayData = data.matrix(Common_gene_exprs.matrix_bulk), phenoData =  new("AnnotatedDataFrame", data = pheno.matrix_bulk, varMetadata = metadata_bulk) )
Bulk.eset
#Estimate cell type proportions
library(MuSiC)

?SingleCellExperiment

bulk.mtx = exprs(Bulk.eset) # make bulk RNASeq matrix
Est.prop.EYO_Bulk = music_prop(bulk.mtx = bulk.mtx, sc.sce = sce, clusters = 'cellType',
                               samples = 'sampleNames.1', select.ct = c('OPC', 'astrocytes', 'endothelial', 'microglia',
                                                                        'neurons', 'oligodendrocytes'), verbose = F)
names(Est.prop.EYO_Bulk)
#install.packages("DT")
library(DT)
#install.packages("htmltools", dependencies = TRUE)
#install.packages("magrittr")
library(magrittr)
Est.prop.EYO_Bulk$Est.prop.weighted %>% 
  DT::datatable()
# Deconvolution GRAPH
matdcv =  Est.prop.EYO_Bulk$Est.prop.weighted # select the Est.prop.weighted
matdcv = matdcv - rowMeans(matdcv) # Subtract the row means from each value
# Define the desired order
order <- c("MWT_1", "MWT_3", "MWT_4", "MWT_5","FWT_1", "FWT_2", "FWT_3", "FWT_5", "MKO_1", "MKO_2", "MKO_3", "MKO_4", "MKO_5","FKO_1", "FKO_2", "FKO_3", "FKO_4", "FKO_5")

# Reorder the matrix and annotation dataframe
# Reorder the matrix and annotation dataframe
matdcv_reordered <- matdcv[order,]
pheatmap(matdcv_reordered, cluster_rows = FALSE,fontsize_row = 8.0, treeheight_row=0, treeheight_col=0, cluster_cols = TRUE)

################################Principal Component Analysis##########################\#PCA plot
#library(ggplot2)
# Store the PCA plot in a variable
# Load the package
library(DESeq2)
pcaData <- plotPCA(vsdwk, intgroup = c("S", "G"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
ggsave("PCA_plot_2025paper.png", width = 6, height = 4, dpi = 300)
ggplot(pcaData, aes(PC2, PC1, color =S, shape =G, label = name)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +  # Places labels just above points
  xlab(paste0("PC2: ", percentVar[2], "% variance")) +
  ylab(paste0("PC1: ", percentVar[1], "% variance")) +
  coord_fixed() +
  theme_classic()
dev.off()
######### MG Homeostatic genes#############################################
#library("pheatmap")
genes_hom <- c("P2ry12","Med12l", "Tmem119", "Cx3cr1", "Sall1", "Fcrl2", 
               "Siglech","Gpr34", "Tgfbr1", "Olfml3")

# Define the desired order for the columns (samples)
desired_order <- c("MWT_1", "MWT_3", "MWT_4", 
                   "FWT_1", "FWT_3", "FWT_5",
                   "MKO_1", "MKO_2", "MKO_3", "MKO_4", "MKO_5",
                   "FKO_1", "FKO_2", "FKO_3", "FKO_4", "FKO_5")

# Subset and reorder the data for the first set of genes
# Subset & reorder VST matrix to match `heatmapgenes` order
data_hom <- vst[genes_hom, , drop = FALSE]  

# Ensure gene order is maintained as given
data_hom <- data_hom[match(genes_hom, rownames(data_hom)), ]

# Perform Z-score normalization
scaled_hom <- t(scale(t(data_hom)))




# Define the samples with both Genotype and Sex
sample_groups <- data.frame(Sex = c("Male", "Male", "Male", "Female", "Female", "Female", "Male", "Male", "Male", "Male", "Male", "Female", "Female", "Female", "Female", "Female"),
                            Genotype = c("WT", "WT", "WT", "WT", "WT", "WT", "KO", "KO", "KO", "KO", "KO", "KO", "KO", "KO", "KO", "KO")
                            
)
rownames(sample_groups) <- c("MWT_1", "MWT_3", "MWT_4", "FWT_1", "FWT_3", "FWT_5", "MKO_1", "MKO_2", "MKO_3", "MKO_4", "MKO_5", "FKO_1", "FKO_2", "FKO_3", "FKO_4", "FKO_5")




# Define colors for the annotations
# Define colors for both Sex and Genotype annotations
annotation_colors <- list(
  Genotype = c(WT = "black", KO = "red"),       # Correct 'Genotype' list
  Sex = c(Male = "cyan", Female = "#f88379")  # Correct closing of 'Sex' list
)


# Create the heatmap with both Sex and Genotype annotations
#install.packages("viridis")  # Install the package (only once)
#library(viridis)  # Load the package
# Save as PNG
png("Homeostatic_Genes_Heatmap_2025_Paper.png", width = 6, height = 4, units = "in", res =300)
pheatmap(data_hom,
         cluster_rows = FALSE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         show_colnames = FALSE,
         color = viridis(20, option = "inferno"),
         border_color = NA,
         main = "Homeostatic Genes Heatmap",
         annotation_col = sample_groups,  # Add both Sex and Genotype annotations
         annotation_colors = annotation_colors)
dev.off()
#######Violin Plots Homeostatic Signature##############################
# Reshape the data for ggplot (long format)
df_long <- as.data.frame(t(data_hom)) %>%
  rownames_to_column(var = "sample") %>%
  gather(key = "gene", value = "expression", -sample)

# Join with metadata
df_long <- df_long %>%
  left_join(metadata2, by = "sample")

# Ensure the genotype column is treated as a factor and specify the order
df_long$genotype <- factor(df_long$genotype, levels = c("WT", "KO"))  # Set WT first, then KO

# Create violin plots with data points inside the violin plots
png("Homeostatic_Genes_ViolinPlots_2025_paper.png", width = 6, height = 4, units = "in", res = 300)
ggplot(df_long, aes(x = genotype, y = expression, fill = sex)) +
  geom_violin(trim = FALSE, position = position_dodge(width = 0.9)) +  # Violin plot
  geom_point(position = position_dodge(width = 0.9), size = 1, alpha = 0.8) +  # Data points inside violin
  facet_wrap(~gene, scales = "free") +  # Facet by gene
  theme(strip.text = element_text(size = 8),  # Adjust facet title size (gene names)
        strip.background = element_blank(),  # Remove the boxes around facet titles
        panel.grid = element_blank())   +labs(title = "Expression of Selected Genes", x = "Genotype", y = "Expression (VST)") + 
  scale_fill_manual(values = c("M" = "cyan", "F" = "lightcoral")) +  # Customize fill colors for Male/Female
  scale_y_continuous(labels = comma)  # Avoid scientific notation
dev.off()  # Close the graphics device
############################DAM GENES###########################################
dam_genes <- c("Apoe", "B2m", "Fth1", "Lyz2", "Tyrobp", "Ctsb", "Ctsd", "Trem2", "Axl", "Cst7", "Csf1", "Ccl6", "Itgax", "Clec7a", "Lpl", "Cd9", "Timp2","Ctsl")
# Subset and reorder the data for the first set of genes
data_dam <- vst[dam_genes, , drop = FALSE]  

# Ensure gene order is maintained as given
data_dam <- data_dam[match(dam_genes, rownames(data_dam)), ]
data_dam <- data_dam[, desired_order]
# Perform Z-score normalization
scaled_dam <- t(scale(t(data_dam)))

# Reorder rows to match the specified gene order
# Ensure `dam_genes` is a vector of gene names
data_dam <- data_dam[match(dam_genes, rownames(data_dam)), ]
print(rownames(data_dam))
print(dam_genes)
# Optionally, scale the data by row for the left heatmap
data_dam_scaled <- t(scale(t(data_dam)))
# Create the heatmap with both Sex and Genotype annotations
png("DAM I and II Genes Heatmap_2025_paper.png", width = 6, height = 4, units = "in", res = 300)
pheatmap(data_dam_scaled,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         show_rownames = TRUE,
         show_colnames = FALSE,
         color = viridis(10, option = "inferno"),
         border_color = NA,
         main = "DAM Genes Heatmap",
         annotation_col = sample_groups,  # Add both Sex and Genotype annotations
         annotation_colors = annotation_colors)
dev.off()  # Close the graphics device

#######Violin Plots DAM##############################
library(tidyverse)
# Assuming 'count_data' is the loaded matrix from your bulk RNAseq
# Reorder the columns based on the desired order
count_data_reordered <- count_data2024[, desired_order]
# Check if the reordering is correct
print(colnames(count_data_reordered))
library(ggplot2)
library(dplyr)
# Prepare metadata (assuming you have metadata with genotype and sex columns)
metadata2 <- data.frame(
  sample = colnames(count_data_reordered),
  genotype = c(rep("WT", 6), rep("KO", 10)), # Adjust this based on your actual metadata
  sex = c(rep("M", 3), rep("F", 3), rep("M", 5), rep("F", 5))
)


df_long2 <- as.data.frame(t(data_dam)) %>%
  rownames_to_column(var = "sample") %>%
  gather(key = "gene", value = "expression", -sample)

# Join with metadata
df_long2 <- df_long2 %>%
  left_join(metadata2, by = "sample")

# Ensure the genotype column is treated as a factor and specify the order
df_long2$genotype <- factor(df_long2$genotype, levels = c("WT", "KO"))  # Set WT first, then KO
library(scales)  # Required for comma formatting
# Create violin plots with data points inside the violin plots
png("DAM_ViolinPlots_2025_paper.png", width = 8, height = 6, units = "in", res = 300)


ggplot(df_long2, aes(x = genotype, y = expression, fill = sex)) +
  geom_violin(trim = FALSE, position = position_dodge(width = 0.9)) +  # Violin plot
  geom_point(position = position_dodge(width = 0.9), size = 0.5, alpha = 0.8) +  # Data points
  facet_wrap(~gene, scales = "free") +  # Facet by gene
  scale_y_continuous(labels = scales::comma) +  # Prevent scientific notation
  theme(
    strip.text = element_text(size = 10),  # Adjust facet title size
    strip.background = element_blank(),  # Remove facet background
    panel.grid = element_blank()
  ) +
  labs(title = "Expression of DAM Genes", x = "Genotype", y = "Expression (VST)") +
  scale_fill_manual(values = c("M" = "cyan", "F" = "lightcoral"))  # Customize fill colors
dev.off()  # Close the graphics device
#################Differentially Expressed Genes DEG#########################
#Interaction Effect (sexM.genotypeKO)
ddsFullx1$genotype<-relevel(ddsFullx1$genotype, ref = "wt") #Establishing MALE WT as our reference
#Running DESeq 
ddsFullx2 <- DESeq(ddsFullx1)
ddsFullx2
resultsNames(ddsFullx2)
results(ddsFullx2, name = "sexm.genotypewt") #INTERACTION The term "sexM.genotypeKO" represents the interaction term in OUR DESeq2 model ~ sex + genotype + sex:genotype, and it tells us whether the KO vs. WT effect is different in males vs. females.
res_interaction <- results(ddsFullx2, name = "sexm.genotypeko")  # Adjust based on `resultsNames(ddsFullx)`
#Preparation of the data for volcano plot
# Convert DESeq2 results to a data frame
res_df <- as.data.frame(res_interaction) %>%
  mutate(Significant = ifelse(padj < 0.05, "Yes", "No"))  # Label significant genes
head(res_df)
res_df$gene <- rownames(res_df)  # Create a new column for gene names
res_df <- res_df %>%
  filter(!is.na(padj) & !is.na(log2FoldChange))  # Remove NA values
# Volcano Plot with Gene Labels (Interaction Effect)
ggsave("Volcano_plot_DEGinteractionssexgenotype_2025paper.png", width = 6, height = 4, dpi = 300, bg = "white")
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = Significant, label = gene)) +
  geom_point(size=2, alpha = 1) +
  scale_color_manual(values = c("darkgray", "lightcoral")) +  # Assign colors for NA
  theme_minimal() +
  labs(title = "Interaction Effect: Genotype × Sex",
       x = "Log2 Fold Change (KO Effect Difference in Males vs. Females)",
       y = "-Log10 Adjusted P-Value") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +  
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +  
  geom_text_repel(data = res_df %>% filter(padj < 0.05 & abs(log2FoldChange) > 1),  
                  aes(label = gene),  
                  size = 4, max.overlaps = 15, show.legend = FALSE)  # Only label significant genes
dev.next()
##Labeled genes (Ighv1-18 and Igkv19-93): These genes are significant (padj < 0.05) and highly different between males and females.Their positions on the left (negative log2FC) suggest that the KO effect is stronger in females than in males.Other genes (gray dots) Non-significant genes (padj > 0.05), meaning their KO effect is similar between sexes.

#################Effect of sex (Males vs. Females)############################## 

res_sex <- results(ddsFullx2, name = "sex_m_vs_f")
res_sex_sig <- res_sex %>% 
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  filter(padj < 0.05) %>%
  arrange(padj)
res_sex_sig <- res_sex_sig %>%
  filter(!is.na(padj) & !is.na(log2FoldChange))  # Remove NA values
head(res_sex_sig, 20)  # Show top 20 DEGs
# Convert results to data frame
res_df_sex <- as.data.frame(res_sex) %>%
  mutate(Significant = ifelse(padj < 0.05, "Yes", "No")) %>%
  rownames_to_column("gene")
res_df_sex <- res_df_sex %>%
  mutate(Expression_Category = case_when(
    log2FoldChange < -1 & padj < 0.05 ~ "Female-enriched",
    log2FoldChange > 1 & padj < 0.05 ~ "Male-enriched",
    TRUE ~ "Not significant"
  ))


# Volcano Plot
# Save Plot
ggsave("Volcano_plot_Sex_M_vs_F_2025_paper.png", width = 6, height = 4, dpi = 300, bg = "white")
ggplot(res_df_sex, aes(x = log2FoldChange, y = -log10(padj), color = Expression_Category, label = gene)) +
  geom_point(size=2, alpha = 1) +
  scale_color_manual(values = c("Female-enriched" = "lightcoral", 
                                "Male-enriched" = "cyan3",
                                "Not significant" = "gray")) +  
  theme_minimal() + 
  theme(panel.background = element_rect(fill = "white", color = "white"),
        plot.background = element_rect(fill = "white", color = "white")) +  
  labs(title = "Differential Expression: Males vs. Females",
       x = "Log2 Fold Change (Male vs. Female)",
       y = "-Log10 Adjusted P-Value") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +  
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +  
  geom_text_repel(data = res_df_sex %>% filter(Expression_Category != "Not significant"),  
                  aes(label = gene),  
                  size = 4, max.overlaps = 10, show.legend = FALSE)  
####################DEG KOvsWT####################################
#Extract DEGs KOvsWT
res_genotype <- results(ddsFullx2, name = "genotype_ko_vs_wt")
res_genotype_apeglm <- lfcShrink(ddsFullx2, coef="genotype_ko_vs_wt", type="apeglm")
res_df_genotype_apeglm <- as.data.frame(res_genotype_apeglm)
#order data for volcano plot
res_df_genotype <- as.data.frame(res_genotype) %>%
  mutate(Expression_Category = case_when(
    log2FoldChange < -0.45 & padj < 0.05 ~ "Downregulated",
    log2FoldChange > 0.45 & padj < 0.05 ~ "Upregulated",
    TRUE ~ "Not significant"
  )) %>%
  rownames_to_column("gene")
#With apeglm
res_df_genotype <- as.data.frame(res_df_genotype_apeglm) %>%
  mutate(Expression_Category = case_when(
    log2FoldChange < -0.45 & padj < 0.05 ~ "Downregulated",
    log2FoldChange > 0.45 & padj < 0.05 ~ "Upregulated",
    TRUE ~ "Not significant"
  )) %>%
  rownames_to_column("gene")
res_df_genotype <- res_df_genotype %>%
  filter(!gene %in% c("P2ry12", "Med12l"))  # Remove specific genes
ggplot(res_df_genotype, aes(x = log2FoldChange, y = -log10(padj), color = Expression_Category, label = gene)) +
  geom_point(size=2, alpha = 1) +
  scale_color_manual(values = c("Downregulated" = "blue", 
                                "Upregulated" = "red",
                                "Not significant" = "gray")) +  
  theme_minimal() +  
  theme(panel.background = element_rect(fill = "white", color = "white"),
        plot.background = element_rect(fill = "white", color = "white")) +  
  labs(title = "Differential Expression: KO vs. WT",
       x = "Log2 Fold Change (KO vs. WT)",
       y = "-Log10 Adjusted P-Value") +
  geom_vline(xintercept = c(-0.45, 0.45), linetype = "dashed", color = "black") +  
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +  
  geom_text_repel(data = res_df_genotype %>% filter(Expression_Category != "Not significant"),  
                  aes(label = gene),  
                  size = 3, max.overlaps = 100, show.legend = FALSE) +  
  xlim(-4, 4)  # Set x-axis limits

  

# Save Plot
ggsave("Apeglm_Volcano_plot_KO_vs_WT_2025_paper.png", width = 6, height = 4, dpi = 300, bg = "white")

res_df_genotype <- res_df_genotype %>%
  mutate(neg_log10_padj = -log10(padj))
head(res_df_genotype)
res_df_genotype <- res_df_genotype %>%
  filter(!is.na(padj) & !is.na(log2FoldChange))  # Remove NA values
write.csv(res_df_genotype, "DEG_KO_vs_WT_2025_paper.csv", row.names = TRUE)
deg_data <- read.csv("DEG_KO_vs_WT_2025_paper.csv", header = TRUE)
deg_upregulated <- deg_data %>% 
  filter(padj < 0.05 & log2FoldChange > 0.45)
write.csv(deg_upregulated, "DEG_KO_vs_WT__upregulated2025_paper.csv", row.names = TRUE)
deg_downregulated <- deg_data %>% 
  filter(padj < 0.05 & log2FoldChange < -0.45)
write.csv(deg_downregulated, "DEG_KO_vs_WT_downregulated2025_paper.csv", row.names = TRUE)
#Violin Plots of DEG
#Violin plots of microglial metabolism & homeostasis DEGs
gene_topfdr <- c("Fth1", "Ftl1","Mt1", "Mt2", "Gsto1")
gene_topfdr <- c("Rack1", "Nfkbia", "Socs1","Ccl3")  
vst <- as.data.frame(assay(vsdwtvsko))  # Extract VST matrix and convert to data frame
filtered_data3 <- vst[gene_topfdr, ]
write.csv(filtered_data3, "plot data of microglial iron and oxidative stress genes dec2025.csv", row.names = TRUE)
# Reshape the data for ggplot (long format)
df_long3 <- as.data.frame(t(filtered_data3)) %>% rownames_to_column(var = "sample") %>%
  gather(key = "gene", value = "expression", -sample)

# Join with metadata
df_long3 <- df_long3 %>%
  left_join(metadata2, by = "sample")

# Ensure the genotype column is treated as a factor and specify the order
df_long3$genotype <- factor(df_long3$genotype, levels = c("WT", "KO"))  # Set WT first, then KO
df_long3$gene <- factor(df_long3$gene, levels = gene_topfdr)  # Set order of genes

# Create violin plots with data points inside the violin plots
png("ImmuneSignaling_ViolinPlots_2025_paper_2.png", width = 8, height = 6, units = "in", res = 300)
ggplot(df_long3, aes(x = genotype, y = expression, color=genotype)) +
  geom_violin(trim = FALSE, position = position_dodge(width = 0.9)) +  # Violin plot
  geom_point(position = position_dodge(width = 0.9), size = 1, alpha = 0.8) +  # Data points inside violin
  facet_wrap(~gene, scales = "free") +  # Facet by gene
  theme(
    strip.text = element_text(size = 12),  # Adjust facet title size
    strip.background = element_blank(),  # Remove facet background
    panel.grid = element_blank()) +
  labs(title = "Expression of Selected Genes", x = "Genotype", y = "Expression (VST)") +
  scale_color_manual(values = c("WT" = "black", "KO" = "red"))
dev.off()

library(pheatmap)
library(viridis)

# Define genes in desired order
heatmapgenes <- c("Rps21", "Rplp1", "Rpl14", "Rps20",
                  "Rack1", "Nfkbia", "Socs1", "Ddah1", "Elane",
                  "Lox", "Ccl3", "Ccrl2", "Fth1", "Ftl1", "Gsto1",
                  "Mt2", "Mt1", "Pgk1", "COX1", "Cox7a2l", "ND4",
                  "CYTB", "Cox4i1", "Cox6c", "Cox8a")

# Subset & reorder VST matrix to match `heatmapgenes` order
vst_subset <- vst[heatmapgenes, , drop = FALSE]  

# Ensure gene order is maintained as given
vst_subset <- vst_subset[match(heatmapgenes, rownames(vst_subset)), ]

# Perform Z-score normalization
vst_scaled <- t(scale(t(vst_subset)))

# Define sample annotations
sample_groups <- data.frame(
  Genotype = c("WT", "WT", "WT", "WT", "WT", "WT",
               "KO", "KO", "KO", "KO", "KO", "KO", "KO", "KO", "KO", "KO"),
  row.names = c("MWT_1", "MWT_3", "MWT_4", "FWT_1", "FWT_3", "FWT_5", 
                "MKO_1", "MKO_2", "MKO_3", "MKO_4", "MKO_5",
                "FKO_1", "FKO_2", "FKO_3", "FKO_4", "FKO_5")  
)

# Ensure annotation row names match vst_scaled column names
annotation_col <- sample_groups[colnames(vst_scaled), , drop = FALSE]

# Define colors for annotation
annotation_colors <- list(Genotype = c(WT = "black", KO = "red"))

# ✅ Generate heatmap without clustering & in exact gene order
png("Top_25_UPREG_Genes_Heatmap_2025_Paper.png", width = 6, height = 6, units = "in", res = 300)

print( pheatmap(vst_scaled,
                cluster_rows = FALSE,  # No clustering of genes
                cluster_cols = TRUE,  # No clustering of samples
                show_rownames = TRUE,
                show_colnames = TRUE,  # Show sample names
                color = viridis(10, option = "inferno"),
                border_color = NA,
                main = "Top 25 DEG Heatmap",
                annotation_col = annotation_col,  
                annotation_colors = annotation_colors) )
dev.off()
dev.flush()
#Italic
# Create italic labels for rownames
italic_rownames <- parse(text = paste0("italic('", rownames(vst_scaled), "')"))

# Generate the heatmap
png("Top_25_UPREG_Genes_HeatmapItalic2_2025_Paper.png", width = 8, height = 6, units = "in", res = 300)
print(pheatmap(vst_scaled,
         cluster_rows = FALSE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         labels_row = italic_rownames,  # <- Use expressions here
         color = viridis(10, option = "inferno"),
         border_color = NA,
         main = "Top 25 DEG Heatmap",
         annotation_col = annotation_col,
         annotation_colors = annotation_colors))
dev.off()
pheatmap(vst_scaled,
         cluster_rows = FALSE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         labels_row = italic_rownames,  # <- Use expressions here
         color = viridis(10, option = "inferno"),
         border_color = NA,
         main = "Top 25 DEG Heatmap",
         annotation_col = annotation_col,
         annotation_colors = annotation_colors)

filtered_table_top25 <- res_df_genotype %>%
  filter(gene %in% heatmapgenes)
write.csv(filtered_table_top25, "filtered_table_top25_paper_2025.csv")
#Phagpocytic Genes in WT mice
count_data2024<-read.csv('Eyo_lab_RNAseq_data_Analysis_July_2024_Count_Table-txi-normcounts.csv', header=TRUE, sep = ',', dec=".", row.names = 1)
# Step 3: Subset only WT samples
wt_samples <- rownames(col_data2024[col_data2024$genotype == "wt", ])
wt_counts <- count_data2024[, wt_samples]

# Step 4: Define list of phagocytosis-related genes
phagocytosis_genes <- c("Trem2", "Tyrobp", "Itgam", "Aif1", "C1qa", "C1qb", "C1qc", "Mertk", 
                        "Gas6", "Cd68", "Fcgr1", "Fcgr3", "Cd36", "Lrp1", "Mfge8", "Axl",
                        "Tlr2", "Tlr4", "Sirpa", "Pros1")

# Step 5: Filter for phagocytosis genes
phagenes_present <- intersect(phagocytosis_genes, rownames(wt_counts))
wt_phago <- wt_counts[phagenes_present, ]

# Step 6: Z-score transform (optional, for heatmap visualization)
wt_phago_z <- t(scale(t(wt_phago)))

# Step 7: Plot heatmap
pheatmap(wt_phago_z, 
         cluster_rows = TRUE, 
         cluster_cols = TRUE,
         color = viridis(10, option = "inferno"),
         border_color = NA,
         main = "Phagocytosis Genes in WT Microglia",
         fontsize_row = 9)
dev.off()

# Filter the results for those genes
res_df_phago <- res_df_sex %>% 
  filter(gene %in% phagocytosis_genes)

# View the filtered data
print(res_df_phago)
#####
# Reshape the data for ggplot (long format)
df_longphago <- as.data.frame(t(wt_phago_z)) %>% rownames_to_column(var = "sample") %>%
  gather(key = "gene", value = "expression", -sample)

# Join with metadata
df_longphago <- df_longphago %>%
  left_join(metadata2, by = "sample")

# Ensure the genotype column is treated as a factor and specify the order
df_longphago$sex <- factor(df_longphago$sex, levels = "F", "M")  # Set WT first, then KO
df_longphago$gene <- factor(df_longphago$gene, levels = phagocytosis_genes)  # Set order of genes

# Create violin plots with data points inside the violin plots
png("ImmuneSignaling_ViolinPlots_2025_paper_2.png", width = 8, height = 6, units = "in", res = 300)
ggplot(df_longphago, aes(x = sex, y = expression, color=sex)) +
  geom_violin(trim = FALSE, position = position_dodge(width = 0.9)) +  # Violin plot
  geom_point(position = position_dodge(width = 0.9), size = 1, alpha = 0.8) +  # Data points inside violin
  facet_wrap(~gene, scales = "free") +  # Facet by gene
  theme(
    strip.text = element_text(size = 12),  # Adjust facet title size
    strip.background = element_blank(),  # Remove facet background
    panel.grid = element_blank()) +
  labs(title = "Expression of Selected Genes", x = "Sex", y = "Expression (VST)") +
  scale_color_manual(values = c("F" = "coral", "M" = "cyan"))
dev.off()

write.csv(res_df_phago, "phagocytosis.csv", row.names = TRUE)
## ---- Genes to plot M2MD2----
genes_ribo <- c("Rpl37","Rps15","Rps20")

## ---- (Optional) enforce a specific sample order, if you want it applied in plots ----
desired_order <- c("MWT_1", "MWT_3", "MWT_4",
                   "FWT_1", "FWT_3", "FWT_5",
                   "MKO_1", "MKO_2", "MKO_3", "MKO_4", "MKO_5",
                   "FKO_1", "FKO_2", "FKO_3", "FKO_4", "FKO_5")

## ---- Subset VST to genes of interest (keep order) ----
# assumes 'vst' is a gene x sample matrix/data.frame with rownames = gene symbols
data_ribo <- vst[genes_ribo, , drop = FALSE]
data_ribo <- data_ribo[match(genes_ribo, rownames(data_ribo)), , drop = FALSE]

## ---- (Optional) reorder columns by desired_order if present ----
common_cols <- intersect(colnames(data_ribo), desired_order)
if (length(common_cols) > 0) {
  data_ribo <- data_ribo[, desired_order[desired_order %in% colnames(data_ribo)], drop = FALSE]
}

## ---- Long format & join metadata ----
df_long <- as.data.frame(t(data_ribo)) %>%
  tibble::rownames_to_column(var = "sample") %>%
  tidyr::pivot_longer(cols = -sample, names_to = "gene", values_to = "expression")

# assumes 'metadata2' has columns: sample, genotype, sex
df_long <- df_long %>%
  dplyr::left_join(metadata2, by = "sample")

## ---- Factors & aesthetics ----
# Genotype order WT then KO
df_long$genotype <- factor(df_long$genotype, levels = c("WT","KO"))

# Color map covers either style
fill_vals <- c("WT" = "gray", "KO" = "darkred")

## ---- Violin plots (with points) ----
png("Ribosomal_Genes_ViolinPlots_2025_paper.png", width = 6, height = 4, units = "in", res = 300)
ggplot(df_long, aes(x = genotype, y = expression, fill = genotype)) +
  geom_violin(trim = FALSE, position = position_dodge(width = 0.9)) +
  geom_point(position = position_dodge(width = 0.9), size = 1, alpha = 0.8) +
  facet_wrap(~ gene, scales = "free") +
  labs(title = "Expression of Ribosomal Genes (VST)", x = "Genotype", y = "Expression (VST)") +
  scale_fill_manual(values = fill_vals, name = "Genotype") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(size = 9),
        strip.background = element_blank(),
        panel.grid = element_blank())
dev.off()
dev.flush()


library(Seurat)
library(data.table)
#install.packages('R.utils')
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
#BiocManager::install("AUCell")
library(R.utils)
library(AUCell)
library(ggplot2)
library(patchwork)
library(DESeq2)
library(ggpubr)
library(pheatmap)



BiocManager::install("DESeq2")
BiocManager::install("ggpubr")
BiocManager::install("pheatmap")
#1. Load the count matrix (fread is much faster for large CSVs)
counts <- fread("~/Downloads/GSE109816_normal_heart_umi_matrix.csv.gz")
counts <- as.data.frame(counts)
counts
rownames(counts) <- counts[[1]]
counts <- counts[, -1]

# 2. Load the metadata
metadata <- read.table("~/Downloads/GSE109816_normal_heart_cell_info.txt.gz", 
                       header = TRUE, sep = "\t", row.names = 1)


# 3. Create the Seurat Object
# This automatically aligns the cells in the matrix with the cells in the metadata
heart <- CreateSeuratObject(counts = as.matrix(counts), meta.data = metadata)


head(rownames(heart))
head(heart@meta.data)

heart[["percent.mt"]] <- PercentageFeatureSet(heart, pattern = "^MT-")
# Visualize the QC metrics before filtering
VlnPlot(heart, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)


# Apply the filtering for QC
heart <- subset(heart, subset = nFeature_RNA > 500 & 
                  nFeature_RNA < 7500 & 
                  percent.mt < 20)

#Normalization and Scaling
# 1. Log-normalize the data
heart <- NormalizeData(heart, normalization.method = "LogNormalize", scale.factor = 10000)


# 2. Identify the most variable genes (standard for Seurat objects)
heart <- FindVariableFeatures(heart, selection.method = "vst", nfeatures = 2000)
# Optional: Visualize the top 10 most variable genes
top10 <- head(VariableFeatures(heart), 10)
LabelPoints(plot = VariableFeaturePlot(heart), points = top10, repel = TRUE)


# 3. Scale the data (shifts expression so mean is 0 and variance is 1)
heart <- ScaleData(heart)


# Run PCA using the 2,000 variable genes you found earlier
heart <- RunPCA(heart, features = VariableFeatures(object = heart))

ElbowPlot(heart)
# 1. Find the neighbors and clusters using 20 PCs
heart <- FindNeighbors(heart, dims = 1:20)
heart <- FindClusters(heart, resolution = 0.5)
# 2. Run the UMAP
heart <- RunUMAP(heart, dims = 1:20)
# 3. Plot with the original cell type labels
# Based on your file screenshot, the column is likely 'cell_type'
DimPlot(heart, reduction = "umap", group.by = "Type", label = TRUE) + 
  ggtitle("GSE109816 Heart Cell Types")


# Side-by-side comparison
plot1 <- DimPlot(heart, reduction = "umap", group.by = "Type", label = TRUE) + NoLegend()
plot2 <- DimPlot(heart, reduction = "umap", group.by = "seurat_clusters", label = TRUE) + NoLegend()

library(patchwork)
plot1 + plot2

# Standard PCA plot
DimPlot(heart, reduction = "pca", group.by = "seurat_clusters") + 
  ggtitle("PCA Plot of Heart Cells")


# 1. Run the t-SNE calculation (using the same 20 PCs we used for UMAP)
heart <- RunTSNE(heart, dims = 1:20)

# 2. Plot the t-SNE
DimPlot(heart, reduction = "tsne", group.by = "seurat_clusters") + 
  ggtitle("t-SNE Plot of Heart Cells")




p1 <- DimPlot(heart, reduction = "pca", label = TRUE) + NoLegend() + ggtitle("PCA")
p2 <- DimPlot(heart, reduction = "tsne", label = TRUE) + NoLegend() + ggtitle("t-SNE")
p3 <- DimPlot(heart, reduction = "umap", label = TRUE) + NoLegend() + ggtitle("UMAP")

# Combine them into one window
p1 + p2 + p3










# Check for exact matches
c("CHRDL1", "BRWD3","FTSJ1","SPIN3","DLG3","FHL1", "GABRA3","KIAA1210","PAGE3","NDP","WDR44","PHF8") %in% rownames(heart)

# Plot them side-by-side
FeaturePlot(heart, features = c("CHRDL1", "BRWD3"), cols = c("lightgrey", "red"))
# See which cluster expresses them most clearly
VlnPlot(heart, features = c("CHRDL1", "BRWD3"), group.by = "seurat_clusters")


# List your genes exactly as they appear in rownames
my_9_targets <- c("CHRDL1", "BRWD3","FTSJ1","SPIN3","DLG3","FHL1", "GABRA3","KIAA1210","PAGE3","NDP","WDR44","PHF8")


# Generate the plot
DotPlot(heart, features = my_9_targets, group.by = "seurat_clusters") + 
  RotatedAxis() + 
  scale_colour_gradientn(colours = c("lightgrey", "blue", "red")) +
  ggtitle("Enrichment of 9 Target Genes")


# 1. Use GetAssayData to pull the "data" layer correctly
cells_rankings <- AUCell_buildRankings(GetAssayData(heart, assay = "RNA", layer = "data"))

# 2. Define your gene set (make sure these are the 9 targets)
geneSets <- list(Target9 = my_9_targets)

# 3. Calculate AUC
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)

# 4. Add the score back to your Seurat object
# Note: we use [1,] because we only have one gene set in the list
heart$AUC_Score <- as.numeric(getAUC(cells_AUC)[1,])

# 5. Visualize
FeaturePlot(heart, features = "AUC_Score") + 
  scale_colour_gradientn(colours = c("lightgrey", "blue", "red")) +
  ggtitle("AUCell Enrichment: 9 Target Genes")


# This creates a "Density" plot of your AUCell results
VlnPlot(heart, features = "AUC_Score", pt.size = 0.1) + 
  ggtitle("Statistical Distribution of 9-Gene AUCell Score")






›# This may take a minute or two depending on your computer
all_markers <- FindAllMarkers(heart, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# Look at the top 5 genes for each cluster
library(dplyr)
top5 <- all_markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
# This saves the file to your current working directory
write.csv(top5, file = "~/Downloads/GSE109816_Cluster_Markers_Full.csv", row.names = FALSE)
print(top5)


# Replace 'DCN' with whatever gene you found in your top5 list
FeaturePlot(heart, features = "DCN")

# Create a vector of your new names in order (0 to 6)
new_cluster_ids <- c("Atrial_CM", "Fibroblasts", "Endothelial", "Pericytes", "Myofibroblasts", "Macrophages", "Lymphocytes")

# Assign these names to the object
names(new_cluster_ids) <- levels(heart)
heart <- RenameIdents(heart, new_cluster_ids)

# Plot the final annotated UMAP
DimPlot(heart, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()







# Assign it to a new variable name
load("~/Downloads/GSE183852_DCM_Cells.Robj.gz")



library(readr)
heart_dcm <- read_rds("~/Downloads/GSE183852_DCM_Cells.Robj.gz")
# This tells us the actual file type by looking at the first 4 bytes
readBin("~/Downloads/GSE183852_DCM_Cells.Robj.gz", what = "raw", n = 4)

gunzip("~/Downloads/GSE183852_DCM_Cells.Robj.gz", remove = FALSE)
readBin("~/Downloads/GSE183852_DCM_Cells.Robj", what = "raw", n = 4)

# 1. Unzip the second layer
library(R.utils)
gunzip("~/Downloads/GSE183852_DCM_Cells.Robj", destname = "~/Downloads/GSE183852_DCM_FINAL.Robj", remove = FALSE)

# 2. Check the magic number of the NEW final file
readBin("~/Downloads/GSE183852_DCM_FINAL.Robj", what = "raw", n = 4)
# Load the file into your environment
load("~/Downloads/GSE183852_DCM_FINAL.Robj", verbose = TRUE)

# See the available metadata columns
colnames(HDCM@meta.data)


# See the cell type names used in this study
table(HDCM$Names)
table(HDCM$Condition)
table(HDCM$orig.ident)

# This creates a table comparing Patient ID (rows) to Condition (columns)
table(HDCM$orig.ident, HDCM$Condition)
table(HDCM$orig.ident, HDCM$Names)
table(HDCM$orig.ident[HDCM$Names == "Fibroblasts"])

# Find which unique patient IDs belong to the 'Donor' group
unique(HDCM$orig.ident[HDCM$Condition == "Donor"])
# See the health status (it should contain 'DCM' and maybe 'Control')
table(HDCM$Condition)

# 1. Log-Normalization (Makes the data comparable between cells)
#HDCM <- NormalizeData(HDCM, normalization.method = "LogNormalize", scale.factor = 10000)


#seperate Psuedo-bulk RNA-Seq
my_8_targets <- c("CHRDL1", "BRWD3","FTSJ1","SPIN3","DLG3","FHL1", "GABRA3","KIAA1210")
# 2. Scaling (Essential for Heatmaps and Z-scores)
# We only scale the target genes to save your 16GB RAM
#HDCM <- ScaleData(HDCM, features = my_8_targets)


# This keeps ONLY your 8 genes and removes everything else from the object
HDCM_8genes <- HDCM[my_8_targets, ]
# Now, subsetting by cell type will be INSTANT and use almost no RAM
HDCM_sub <- subset(HDCM_8genes, idents = c("Fibroblasts", "Pericytes"))


# 1. Aggregate to a Matrix (NOT a Seurat object)
pb_matrix <- AggregateExpression(HDCM_sub, 
                                 cells = WhichCells(HDCM_sub, idents = "Fibroblasts"),
                                 group.by = "orig.ident", 
                                 assays = "RNA", 
                                 slot = "counts",
                                 return.seurat = FALSE)$RNA

colSums(pb_matrix)
rowSums(pb_matrix > 0)

# 2. Create the Metadata for DESeq2
# Ensure the order of patients in metadata matches the columns in the matrix
donor_ids <- c("HDCM5", "HDCM7")
pb_meta <- data.frame(
  PatientID = colnames(pb_matrix),
  Condition = ifelse(colnames(pb_matrix) %in% donor_ids, "Donor", "DCM"),
  row.names = colnames(pb_matrix)
)

# Set 'Donor' as the reference level
pb_meta$Condition <- factor(pb_meta$Condition, levels = c("Donor", "DCM"))

dds <- DESeqDataSetFromMatrix(countData = round(pb_matrix), # round ensures integers
                              colData = pb_meta,
                              design = ~ Condition)
# 4. Run the Analysis
dds <- DESeq(dds)
res <- results(dds, contrast = c("Condition", "DCM", "Donor"))

# 5. Look at your 8-9 targets
res_df <- as.data.frame(res)
my_final_results <- res_df[intersect(my_8_targets, rownames(res_df)), ]
print(my_final_results[order(my_final_results$log2FoldChange, decreasing = TRUE), ])
# Save the 8-gene validation results
write.csv(my_final_results, file = "~/Downloads/8_Gene_Signature_DESeq2_Validation.csv")



library(ggplot2)
library(ggpubr) # For easy p-value brackets

# DESeq2 normalized counts
plot_counts <- counts(dds, normalized = TRUE)

# make plotting dataframe
df_plot <- data.frame(
  Sample = colnames(plot_counts),
  CHRDL1 = as.numeric(plot_counts["CHRDL1", ]),
  Condition = pb_meta$Condition
)

# extract padj automatically
chr_padj <- signif(res["CHRDL1", "padj"], 3)

ggplot(df_plot, aes(x = Condition, y = CHRDL1, fill = Condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.4, width = 0.5) +
  geom_jitter(width = 0.1, size = 4, shape = 21, color = "black") +
  theme_classic() +
  scale_fill_manual(values = c("Donor" = "#00BFC4", "DCM" = "#F8766D")) +
  labs(
    title = "Validation: CHRDL1 in Cardiac Fibroblasts",
    subtitle = "Pseudobulk DESeq2 normalized counts",
    y = "Normalized counts",
    x = ""
  ) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 12, color = "black"),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 12)
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(df_plot$CHRDL1) * 1.08,
    label = paste0("padj = ", chr_padj),
    fontface = "italic"
  )









# 1. Extract the 8 genes from the normalized counts
genes_to_show <- intersect(my_8_targets, rownames(dds))
mat <- counts(dds, normalized = TRUE)[genes_to_show, ]

# 2. Z-score scaling (makes the color represent 'increase/decrease' rather than raw numbers)
mat_scaled <- t(scale(t(mat)))

# 3. Create the Heatmap
pheatmap(mat_scaled, 
         annotation_col = pb_meta[, "Condition", drop = FALSE],
         annotation_colors = list(Condition = c(Donor = "#00BFC4", DCM = "#F8766D")),
         main = "8-Gene Signature: Patient-Level Consistency",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         border_color = NA,
         cluster_cols = TRUE) # This will group similar patients together





gc()
# t-test
HDCM <- ScaleData(HDCM)
HDCM_sub <- subset(HDCM, idents = c("Fibroblasts", "Pericytes"))

# Verify the subset
table(HDCM_sub$Names, HDCM_sub$Condition)

library(AUCell)

# 1. Build Rankings (using SCT data layer)
dcm_rankings <- AUCell_buildRankings(GetAssayData(HDCM_sub, assay = "SCT", layer = "data"))

# 2. Calculate AUC for your 9 targets
dcm_AUC <- AUCell_calcAUC(list(Target8 = my_8_targets), dcm_rankings)

# 3. Add the score back to the subset metadata
HDCM_sub$Target_AUC <- as.numeric(getAUC(dcm_AUC))

my_8_targets <- c("CHRDL1", "BRWD3","FTSJ1","SPIN3","DLG3","FHL1", "GABRA3","KIAA1210")


# This is much faster and uses 90% less RAM
HDCM_sub <- AddModuleScore(HDCM_sub, features = list(my_8_targets), name = "Target_Score")

# The score will be saved as "Target_Score1"
VlnPlot(HDCM_sub, features = "Target_Score1", split.by = "Condition")

# Statistical comparison for Fibroblasts
wilcox.test(Target_Score1 ~ Condition, data = subset(HDCM_sub, idents = "Fibroblasts")@meta.data)


# Run DE on just the 8 genes we found
fib_drivers <- FindMarkers(HDCM_sub, 
                           ident.1 = "DCM", 
                           ident.2 = "Donor", 
                           group.by = "Condition", 
                           subset.ident = "Fibroblasts", 
                           features = intersect(my_8_targets, rownames(HDCM_sub)))

# View the genes sorted by most increased in DCM
fib_drivers[order(fib_drivers$avg_log2FC, decreasing = TRUE), ]

table(HDCM$orig.ident, HDCM$Condition)

# This tests if Target_Score is driven by Condition, while accounting for Age and Sex
summary(lm(Target_Score1 ~ Condition + Age_Group_Tertile + Sex, data = HDCM_sub@meta.data))


# 1. Filter cells to avoid RAM crash
fib_cells <- WhichCells(HDCM_sub, idents = "Fibroblasts")

my_8_targets <- c("CHRDL1", "BRWD3","FTSJ1","SPIN3","DLG3","FHL1", "GABRA3","KIAA1210")


# 2. Aggregate just your target genes by Patient ID (Memory-safe)
patient_avgs <- AggregateExpression(HDCM_sub, 
                                    cells = fib_cells, 
                                    group.by = "orig.ident", 
                                    features = my_8_targets, 
                                    assays = "SCT")$SCT
# 3. Create the Patient-Level Table
bulk_results <- as.data.frame(t(patient_avgs))
donor_ids <- c("HDCM5", "HDCM7") # Your identified donors
bulk_results$Condition <- ifelse(rownames(bulk_results) %in% donor_ids, "Donor", "DCM")

# 4. Final Patient-Level Statistical Test (T-test)
# This proves the result is consistent across the 7 biological replicates
t.test(CHRDL1 ~ Condition, data = bulk_results)



















#QC control
#Check available assays
Assays(HDCM)
# Check layers within the RNA assay (v5 syntax)
Layers(HDCM[["RNA"]])
# Check max value in raw counts
max(GetAssayData(HDCM, assay = "RNA", layer = "counts")) 

# Check max value in the 'data' layer
# If this is small (e.g., < 20), it is likely Log-Normalized
max(GetAssayData(HDCM, assay = "RNA", layer = "data"))

# Calculate the percentage of reads mapping to mitochondrial genes
# Note: In human data, MT genes usually start with "MT-"
HDCM[["percent.mt"]] <- PercentageFeatureSet(HDCM, pattern = "^MT-")

head(HDCM[["percent.mt"]])
# If the result is all zeros, try "^mt-" (case sensitive) or check rownames(HDCM)
VlnPlot(HDCM, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1)

# 1. Apply the 15% filter and standard gene counts
HDCM <- subset(HDCM, 
                     subset = nFeature_RNA > 500 & 
                       nFeature_RNA < 5000 & 
                       percent.mt < 15)

rm(pb_matrix, pb_counts, fibs_only, patient_averages)
gc()


# 1. Identify the 'good' cells without touching the big object
good_cells <- WhichCells(HDCM, 
                         expression = nFeature_RNA > 500 & 
                           nFeature_RNA < 5000 & 
                           percent.mt < 15)

# 2. Extract only those cells
# This is usually lighter than the 'subset' function
HDCM <- HDCM[, good_cells]

# 3. Clean up
gc()

# 2. Check how many cells you kept, it is already a good quality
print(paste("Original cells:", ncol(HDCM)))
print(paste("Clean cells:", ncol(HDCM_final)))


load("~/Downloads/GSE183852_DCM_FINAL.Robj", verbose = TRUE)
#normalization and scale
# 1. Log-Normalization (Makes the data comparable between cells)
HDCM <- NormalizeData(HDCM, normalization.method = "LogNormalize", scale.factor = 10000)

# 2. Scaling (Essential for Heatmaps and Z-scores)
# We only scale the target genes to save your 16GB RAM
HDCM <- ScaleData(HDCM, features = my_8_targets)
my_8_targets <- c("CHRDL1", "BRWD3","FTSJ1","SPIN3","DLG3","FHL1", "GABRA3","KIAA1210")
# 3. Final Module Scoring (On normalized data)
HDCM <- AddModuleScore(HDCM, name = "Signature_Score")

max(GetAssayData(HDCM, layer = "data"))
GetAssayData(HDCM, layer = "scale.data")[1:5, 1:5]

# On Mac/Linux, R generally uses what is available, but you can check the max:
mem.maxVSize()


# Keep only the relevant cell types to save memory
HDCM <- subset(HDCM, idents = c("Fibroblasts", "Pericytes"))


# 1. Aggregate counts to the patient level (Pseudo-bulk)
# We use the 'RNA' assay and 'counts' layer because DESeq2 requires raw integers
pb_matrix <- AggregateExpression(HDCM, 
                                 group.by = "orig.ident", 
                                 assays = "RNA", 
                                 return.seurat = FALSE)$RNA

# 2. Check the size - it should be [Number of Genes] x [7 Patients]
dim(pb_matrix)
# Double check your column names (Patient IDs)
print(colnames(pb_matrix))

# Create the metadata
pb_meta <- data.frame(
  PatientID = colnames(pb_matrix),
  # Replace 'Donor_ID_1' and 'Donor_ID_2' with the actual names from your printout above
  Condition = ifelse(colnames(pb_matrix) %in% c("HDCM5", "HDCM7"), "Donor", "DCM"),
  row.names = colnames(pb_matrix)
)

# Factorize and set 'Donor' as the reference
pb_meta$Condition <- factor(pb_meta$Condition, levels = c("Donor", "DCM"))



table(HDCM$meta)

library(DESeq2)

# Create the DESeq object - we round() because DESeq2 only accepts integers
dds <- DESeqDataSetFromMatrix(countData = round(pb_matrix), 
                              colData = pb_meta, 
                              design = ~ Condition)

# Run the analysis
dds <- DESeq(dds)

# Generate results table
res <- results(dds, contrast = c("Condition", "DCM", "Donor"))
res_df <- as.data.frame(res)



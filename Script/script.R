# =============================================================
# Differential Gene Expression Analysis using DESeq2
# Comparison: Primary Tumor vs Solid Tissue Normal
# =============================================================

# ---- 1. Load library ----
library(DESeq2)

# ---- 2. Load data ----
# Raw count matrix (rows = genes, columns = samples)
count <- as.matrix(read.csv(file.choose(), row.names = 1))

# Sample metadata (rows = samples, columns = sample information)
sample <- read.csv(file.choose(), row.names = 1)

# ---- 3. Explore the data ----
head(count)                 # preview count matrix
dim(count)                  # number of genes x number of samples

head(sample)                # preview sample metadata
table(sample$Sample.Type)   # number of samples in each group
dim(sample)                 # number of samples x number of metadata columns

# Distribution of raw counts
hist(count, col = "red", main = "Histogram", breaks = 10)

# Distribution of log2-transformed counts (+1 to avoid log2(0))
hist(log2(count + 1), col = "red", main = "Distribution of log2(count+1)")

# ---- 4. Check that count and metadata match ----
all(colnames(count) == rownames(sample))   # are samples in the same order?
anyNA(sample)                              # any missing values in metadata?

# Reorder metadata rows to match the count matrix columns
sample <- sample[colnames(count), ]
all(colnames(count) == rownames(sample))   # should be TRUE now

# Save gene names
genes <- row.names(count)

# ---- 5. Define groups to compare ----
cond1 <- "Primary Tumor"          # numerator (group of interest)
cond2 <- "Solid Tissue Normal"    # denominator (reference group)

# ---- 6. Build DESeq2 object ----
dds <- DESeqDataSetFromMatrix(countData = count,
                              colData   = sample,
                              design    = ~ Sample.Type)

# ---- 7. Run DESeq2 analysis ----
# (normalization, dispersion estimation, statistical testing)
dds.run <- DESeq(dds)

# ---- 8. Extract results ----
# Positive log2FC = higher in Primary Tumor
res <- results(dds.run, contrast = c("Sample.Type", cond1, cond2))

# ---- 9. Filter results ----
anyNA(res$padj)                   # check for NA values in adjusted p-value
res <- res[!is.na(res$padj), ]    # remove genes with NA padj

# Keep significant DEGs: padj < 0.05 and |log2FC| > 2
deseq.deg <- res[res$padj < 0.05 & abs(res$log2FoldChange) > 2, ]
nrow(deseq.deg)                   # number of DEGs
head(deseq.deg, 2)                # preview top 2 rows

# ---- 10. Save results ----
write.csv(as.matrix(deseq.deg), file = "DEG-results.csv",
          quote = FALSE, row.names = TRUE)


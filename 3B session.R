#######################################################################
#### 0. Install and Load Required Packages ####
#######################################################################

# Bioconductor provides R packages for analyzing omics data (genomics, transcriptomics, proteomics etc).

if (!requireNamespace("BiocManager", quietly = TRUE)) 
  install.packages("BiocManager")

# Install Bioconductor packages

BiocManager::install(c("GEOquery","affy","arrayQualityMetrics"), force = TRUE)
BiocManager::install(c("htmlTable", "tinytex", "rmarkdown", "knitr"), force = TRUE)

# Install CRAN packages for data manipulation

install.packages("dplyr")

# Load Required Libraries

library(GEOquery)
library(affy) 
library(arrayQualityMetrics)

# -------------------------------------
#### Download Series Matrix Files ####
# -------------------------------------

# Series matrix files are preprocessed text files containing 
# expression values, sample annotations, and probe information.
# Reason: Useful for quick exploratory analysis when raw CEL files are not needed.

gse_data <- getGEO("GSE79973", GSEMatrix = TRUE)

# Extract expression data matrix (genes/probes × samples)
# Rows corresponds to probes and columns corresponds to samples

expression_data <- exprs(gse_data$GSE79973_series_matrix.txt.gz)

# Extract feature (probe annotation) data
# Rows corresponds to probes and columns corresponds to samples

feature_data <-  fData(gse_data$GSE79973_series_matrix.txt.gz)
 
# Extract phenotype (sample metadata) data
# Rows corresponds to samples and columns corresponds to probes

phenotype_data <-  pData(gse_data$GSE79973_series_matrix.txt.gz)

# Check missing values in sample annotation

sum(is.na(phenotype_data$source_name_ch1)) 

# Untar CEL files if compressed as .tar


untar("Raw_Data/GSE79973_RAW.tar", exdir = "Raw_Data/CEL_Files")


#DAta Normalization

normalized_data <- rma(raw_data)

#Boxplot code

boxplot(normalized_data,
        main = "Boxplot of Normalized Data",
        las = 2,                     # rotate sample names
        col = "orange",
        outline = FALSE,
        ylab = "Log2 intensity")


expr_matrix <- as.matrix(normalized_data)

# ----- 🔷 Run PCA -----
pca <- prcomp(t(expr_matrix), scale. = TRUE)

# ----- 📊 Draw PCA Plot -----
plot(pca$x[,1], pca$x[,2],
     pch = 19, col = "green",
     xlab = paste0("PC1 (", round(summary(pca)$importance[2,1]*100, 1), "%)"),
     ylab = paste0("PC2 (", round(summary(pca)$importance[2,2]*100, 1), "%)"),
     main = "PCA Plot of normalized_data")

processed_data <- as.data.frame(exprs(normalized_data))
dim(processed_data)   # Dimensions: number of probes × number of samples
row_median <- rowMedians(as.matrix(processed_data))
hist(row_median,
     breaks = 100,
     freq = FALSE,
     main = "Median Intensity Distribution")
threshold <- 3.5 
abline(v = threshold, col = "black", lwd = 2) 

# Select probes above threshold
indx <- row_median > threshold 
filtered_data <- processed_data[indx, ] 

# Rename filtered expression data with sample metadata
colnames(filtered_data) <- rownames(phenotype_data)

# Overwrite processed data with filtered dataset
processed_data <- filtered_data 

# -----------------------------------
#### Phenotype Data Preparation ####
# -----------------------------------

# Phenotype data contains sample-level metadata such as condition, 
# tissue type, or disease status.
# Required to define experimental groups for statistical analysis.

class(phenotype_data$source_name_ch1) 

# Define experimental groups (normal vs cancer)
groups <- factor(phenotype_data$source_name_ch1,
                 levels = c("gastric mucosa", "gastric adenocarcinoma"),
                 label = c("normal", "cancer"))
 
#To knoww number of genes before filteration 
nrow(exprs(normalized_data))

#Number of genes after filteratio
nrow(exprs(filtered_data))

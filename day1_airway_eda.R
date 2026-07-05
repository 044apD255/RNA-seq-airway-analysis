getwd()

#Day1: Bio data EDA
#Project: winter_bio_project
#Author: Lynn
#Date: 2025-12-21

if (!requireNamespace("BiocManager", quietly = TRUE))  {
  install.packages("BiocManager")
}

pkgs <- c("airway", "SummarizedExperiment", "dplyr", "ggplot2")

for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, ask = FALSE, update = FALSE)
  } 
  library(p, character.only = TRUE)
}

# Check if packages loaded successfully
sessionInfo()

data(airway)
airway

# Check airway dataset loading: class, size, and head()
#(SummarizedExperiment - RangedSummarizedExperiment(containing genomic coordinates))

class(airway)
dim(assay(airway))
head(as.data.frame(colData(airway)))

#step4: Extracting counts and metadata

library(SummarizedExperiment)
counts <- assay(airway)
meta   <- as.data.frame(colData(airway))

dim(counts)
names(meta)
head(meta)

#Step5: ㅡ Create a library size plot using total counts per sample

library(dplyr)
library(ggplot2)
libsize <- colSums(counts)

df_lib <- data.frame(sample = colnames(counts), libsize = libsize) |>
  left_join(meta |> mutate(sample = rownames(meta)), by = "sample")
head(df_lib)

p1 <- ggplot(df_lib, aes(x = sample, y = libsize)) + 
  geom_col() +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Library size per sample", 
       y = "Total counts",
       x = "Samples")

p1

ggsave("figures/day1_library_size.png", plot = p1, width = 7, height = 4)

#PCA 

log_counts <- log2(counts + 1)
# Log-transform counts to handle highly skewed distribution and prevent PCA form being dominated by large values
pca <- prcomp(t(log_counts), center=TRUE, scale. = FALSE)

pca_df <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

# Merge sample column with meta 

meta2 <- meta
meta2$sample <- rownames(meta2)

pca_df <- merge(pca_df, meta2, by = "sample")

# Plot PCA results

library(ggplot2)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = dex)) +
  geom_point(size = 3) +
  theme_bw() +
  labs(
    title = "PCA of airway samples (log2(counts+1))",
    x = "PC1",
    y = "PC2",
    color = "dex"
)

p_pca

##ggsave("figures/day_1PCA.png", plot = p_pca, width = 7, height = 4)

#PCA plot and summary statistics 

percentVar <- (pca$sdev^2) / sum(pca$sdev^2) * 100

ggplot(pca_df, aes(PC1, PC2, color=dex, shape=cell)) +
  geom_point(size=3) +
  theme_bw() +
  labs(
    x = paste0("PC1 (", round(percentVar[1], 1), "%)"),
    y = paste0("PC2 (", round(percentVar[2], 1), "%)"),
    title = "PCA of airway samples"
  )
## ggsave("figures/day_1PCA_stat.png", plot = p2_pca, width = 7, height = 4)
## rm(p2_pca) -> Remove p2_pca from environment



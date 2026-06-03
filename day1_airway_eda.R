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

#패키지 잘  물러와졌는지 확인
sessionInfo()

data(airway)
airway
#불러온 airway 데이터가 잘 불러와졌는지 클래스, 규격확인, head()를 통해서 알아보는 과정  
#(SummarizedExperiment - RangedSummarizedExperiment(유전자의 위치정보 포함))
class(airway)
dim(assay(airway))
head(as.data.frame(colData(airway)))
#step4: counts + metadata 꺼내기
library(SummarizedExperiment)
counts <- assay(airway)
meta   <- as.data.frame(colData(airway))

dim(counts)
names(meta)
head(meta)
#Step5: ㅡ making a library size graph (샘플 별 카운트 총 합계로 그래프 만드는 것)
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
#counts는 분포가 너무 치우쳐서 PCA가 큰 값에 끌려가서 log로 변환해 주기 
pca <- prcomp(t(log_counts), center=TRUE, scale. = FALSE)

pca_df <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

# meta에 sample 열 붙여서 조인
meta2 <- meta
meta2$sample <- rownames(meta2)

pca_df <- merge(pca_df, meta2, by = "sample")

#pca결과 그래프로 만들기 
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

#PCA 그래프 + 통계지표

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
## rm(p2_pca) / Environment에서 p2_pca 지우는 명령어



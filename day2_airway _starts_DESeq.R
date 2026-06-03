getwd()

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
##unlink("C:/Users/lynny/AppData/Local/R/win-library/4.5/00LOCK", recursive = TRUE, force = TRUE)
BiocManager::install("DESeq2")

#Day2: Bio data DESeq - 
#Project: winter_bio_project
#Author: Lynn
#Date: 2025-12-21

#DESeq
#Prep for this session

library(airway)
library(SummarizedExperiment)
library(DESeq2)
library(dplyr)
library(ggplot2)

data(airway)
se <- airway

counts <- assay(se)
meta <- as.data.frame(colData(se))

table(meta$dex) #// 

meta$dex <- relevel(factor(meta$dex), ref = "untrt")
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = meta,
  design    = ~ dex
)

dds <- dds[rowSums(counts(dds)) >= 10, ]

dds <- DESeq(dds)

res <- results(dds, contrast = c("dex", "trt", "untrt"))

res_tbl <- as.data.frame(res) |>
  tibble::rownames_to_column("gene") |>
  arrange(padj)

deg <- res_tbl |>
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) >= 1)

plotMA(res, ylim = c(-5, 5))

vol <- res_tbl |>
  mutate(neglog10_padj = -log10(padj),
         sig = padj < 0.05 & abs(log2FoldChange) >= 1)

ggplot(vol, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point() +
  theme_bw() +
  labs(title = "Volcano plot", x = "log2FoldChange", y = "-log10(padj)")

summary(res)
head(res_tbl, 10)
#기준선표시한 볼케이노 그래프프
ggplot(vol, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_bw() +
  labs(
    title = "Volcano plot",
    x = "log2FoldChange",
    y = "-log10(padj)"
  )

# 상위 유전자만 라벨 붙이기 (padj 기준 상위 10개)
top_genes <- vol |>
  filter(sig) |>
  arrange(padj) |>
  slice(1:10)

##BiocManager::install("ggrepel")
#다운로드된 바이너리 패키지들은 다음의 위치에 있습니다 / C:\Users\lynny\AppData\Local\Temp\RtmpA3fYvF\downloaded_packages / C:\Users\lynny\AppData\Local\Temp\RtmpA3fYvF\downloaded_packages 다운로드 후 

library(ggrepel)

ggplot(vol, aes(log2FoldChange, neglog10_padj)) +
  geom_point(alpha = 0.4) +
  geom_text_repel(
    data = top_genes,
    aes(label = gene),
    size = 3
  ) +
  theme_bw()


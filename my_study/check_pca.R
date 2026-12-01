source("R/load_my_study.R")
d <- load_my_study()
meta <- d$metadata
genes <- d$genes

pca <- prcomp(t(genes), scale. = TRUE, center = TRUE)
scores <- as.data.frame(pca$x[,1:5])
scores$sample_id <- rownames(scores)
scores <- merge(scores, meta, by = "sample_id")

cat("PC1 vs group:\n")
print(aggregate(PC1 ~ group, data = scores, mean))
cat("\nPC1 vs source (CSV vs Excel2):\n")
scores$source <- ifelse(!is.na(scores$group_csv), "CSV", "Excel2")
print(aggregate(PC1 ~ source, data = scores, mean))

# Plot
library(ggplot2)
ggplot(scores, aes(x = PC1, y = PC2, color = group, shape = source)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2") +
  theme_minimal()
ggsave("my_study/figures/pca_group_source.png", width = 7, height = 5)
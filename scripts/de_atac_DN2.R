# Дифференциальный анализ доступности хроматина: DN2 B-клетки, Lupus vs Healthy
# Вход: таблица featureCounts по консенсусным пикам и аннотация HOMER из nf-core/atacseq
# Запуск:  Rscript de_atac_DN2.R <папка consensus>
# Результаты пишутся в текущую папку.

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
dir  <- if (length(args) > 0) args[1] else "."

# ---- 1. Таблица счётов: строки = консенсусные пики, столбцы = образцы ----
fc <- read.delim(file.path(dir, "consensus_peaks.mLb.clN.featureCounts.txt"),
                 comment.char = "#", check.names = FALSE)
counts <- as.matrix(fc[, 7:ncol(fc)])            # первые 6 колонок: Geneid, Chr, Start, End, Strand, Length
rownames(counts) <- fc$Geneid
colnames(counts) <- sub("\\.mLb\\.clN.*$", "", basename(colnames(counts)))   # "Healthy_REP1.mLb.clN.sorted.bam" -> "Healthy_REP1"
coords <- fc[, c("Geneid", "Chr", "Start", "End")]
cat("Пиков:", nrow(counts), " Образцы:", paste(colnames(counts), collapse = ", "), "\n")

# ---- 2. Аннотация HOMER: ближайший ген для каждого пика ----
ann <- read.delim(file.path(dir, "consensus_peaks.mLb.clN.annotatePeaks.txt"),
                  check.names = FALSE, quote = "")
colnames(ann)[1] <- "Geneid"                      # первая колонка HOMER — ID пика
keep_cols <- intersect(c("Geneid", "Annotation", "Distance to TSS", "Gene Name", "Gene Type"), colnames(ann))
ann <- ann[, keep_cols]

# ---- 3. Функция анализа для выбранного набора образцов ----
run_de <- function(samples, tag) {
  cond <- factor(sub("_REP.*$", "", samples), levels = c("Healthy", "Lupus"))
  coldata <- data.frame(row.names = samples, condition = cond)

  dds <- DESeqDataSetFromMatrix(counts[, samples], coldata, design = ~ condition)
  # убираем пики с малым числом ридов: >= 10 ридов хотя бы в 3 образцах
  dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
  dds <- DESeq(dds, quiet = TRUE)

  res <- results(dds, contrast = c("condition", "Lupus", "Healthy"), alpha = 0.05)
  cat("\n=====", tag, ":", paste(samples, collapse = ", "), "=====\n")
  summary(res)

  df <- data.frame(Geneid = rownames(res), as.data.frame(res))
  df <- merge(coords, df, by = "Geneid")
  df <- merge(df, ann, by = "Geneid", all.x = TRUE)
  df <- df[order(df$padj), ]
  write.csv(df, paste0("DE_", tag, ".csv"), row.names = FALSE)

  # значимые пики -> BED для IGV (start в BED 0-based; score = log2FC)
  sig <- df[!is.na(df$padj) & df$padj < 0.05, ]
  cat("Значимых пиков (padj < 0.05):", nrow(sig),
      " открыты сильнее у Lupus:", sum(sig$log2FoldChange > 0),
      " у Healthy:", sum(sig$log2FoldChange < 0), "\n")
  if (nrow(sig) > 0) {
    bed <- data.frame(sig$Chr, sig$Start - 1, sig$End, sig$Geneid,
                      round(sig$log2FoldChange, 2),
                      ifelse(sig$log2FoldChange > 0, "+", "-"))
    write.table(bed, paste0("DE_", tag, "_sig.bed"),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  }

  # графики: MA и volcano
  pdf(paste0("DE_", tag, "_plots.pdf"), width = 7, height = 6)
  plotMA(res, main = paste("MA plot:", tag), ylim = c(-5, 5))
  p <- -log10(df$padj); p[is.na(p)] <- 0
  plot(df$log2FoldChange, p, pch = 20, cex = 0.4,
       col = ifelse(!is.na(df$padj) & df$padj < 0.05, "red", "grey60"),
       xlab = "log2 fold change (Lupus / Healthy)", ylab = "-log10 padj",
       main = paste("Volcano:", tag))
  abline(h = -log10(0.05), lty = 2)
  print(plotPCA(vst(dds, blind = TRUE), intgroup = "condition"))
  dev.off()
  invisible(df)
}

# ---- 4. Два варианта: все образцы и основная группа без выбросов ----
all_samples  <- colnames(counts)
core_samples <- c("Healthy_REP4", "Healthy_REP5", "Healthy_REP6",
                  "Lupus_REP1", "Lupus_REP2", "Lupus_REP3")

# основной вариант: 3 Healthy vs 3 Lupus без выбросов
run_de(core_samples, "core6")
# для сравнения со всеми образцами раскомментируйте строку ниже:
# run_de(all_samples, "all10")
cat("\nГотово. Файлы: DE_*.csv, DE_*_sig.bed, DE_*_plots.pdf\n")

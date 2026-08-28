#!/usr/bin/env Rscript
# 07_plot_apa_glm.R — 可视化 APA GLM 结果

raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) .libPaths(c(raw_args[idx], .libPaths()))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(glue)
  library(ggrepel)
})

plot_glm <- function(dataset_number, workdir = "/s1/SHARE/03_scHDAPA/analysis") {
  csv_file <- glue("{workdir}/{dataset_number}/outputs/database/{dataset_number}_apa_glm.csv")
  fig_dir  <- glue("{workdir}/{dataset_number}/figures/apa")
  if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

  df <- read.csv(csv_file, stringsAsFactors = FALSE)
  has_disease <- !all(is.na(df$disease_fdr))

  for (gran in c("child", "parent")) {
    sub <- df %>% dplyr::filter(granularity == gran)
    if (nrow(sub) == 0) next

    sub$sig_ct  <- !is.na(sub$celltype_fdr) & sub$celltype_fdr < 0.05

    if (has_disease) {
      sub$sig_dis   <- !is.na(sub$disease_fdr) & sub$disease_fdr < 0.05
      sub$sig_label <- dplyr::case_when(
        sub$sig_ct & sub$sig_dis ~ "Both",
        sub$sig_ct               ~ "Cell Type",
        sub$sig_dis              ~ "Disease",
        TRUE                     ~ "NS"
      )
      color_vals <- c("Both" = "#E64B35", "Cell Type" = "#4DBBD5",
                      "Disease" = "#00A087", "NS" = "grey80")

      # -log10(FDR)，floor 避免 Inf
      fdr_floor <- 1e-300
      sub$x_val <- -log10(pmax(sub$disease_fdr,  fdr_floor))
      sub$y_val <- -log10(pmax(sub$celltype_fdr, fdr_floor))
      thresh    <- -log10(0.05)  # ≈ 1.3

      # 截断：99th percentile，超出的点画成三角形压在边界上
      x_cap <- max(ceiling(quantile(sub$x_val, 0.99, na.rm = TRUE)), thresh + 1)
      y_cap <- max(ceiling(quantile(sub$y_val, 0.99, na.rm = TRUE)), thresh + 1)
      sub$x_plot  <- pmin(sub$x_val, x_cap)
      sub$y_plot  <- pmin(sub$y_val, y_cap)
      sub$is_xcap <- sub$x_val > x_cap
      sub$is_ycap <- sub$y_val > y_cap
      sub$shape   <- dplyr::case_when(
        sub$is_xcap & sub$is_ycap ~ 18L,  # 菱形：两轴都截断
        sub$is_xcap               ~ 17L,  # 三角：x 截断
        sub$is_ycap               ~ 17L,  # 三角：y 截断
        TRUE                      ~ 16L   # 圆形：正常
      )

      # 标注 top 基因（两个维度各 top5，按原始值排序）
      top_genes <- bind_rows(
        sub %>% arrange(desc(y_val)) %>% slice_head(n = 5),
        sub %>% arrange(desc(x_val)) %>% slice_head(n = 5)
      ) %>% distinct(gene, .keep_all = TRUE)

      p <- ggplot(sub, aes(x = x_plot, y = y_plot, color = sig_label)) +
        geom_point(aes(shape = shape), alpha = 0.6, size = 1.5) +
        scale_shape_identity() +
        geom_text_repel(data = top_genes,
                        aes(x = x_plot, y = y_plot, label = gene),
                        size = 2.8, max.overlaps = 20, show.legend = FALSE) +
        scale_color_manual(values = color_vals, name = "Significant") +
        geom_hline(yintercept = thresh, linetype = "dashed",
                   color = "#4DBBD5", linewidth = 0.6) +
        geom_vline(xintercept = thresh, linetype = "dashed",
                   color = "#00A087", linewidth = 0.6) +
        annotate("text", x = x_cap, y = thresh, vjust = -0.5, hjust = 1,
                 label = "FDR=0.05", size = 2.5, color = "#4DBBD5") +
        annotate("text", x = thresh, y = y_cap, vjust = -0.5, hjust = 0,
                 label = "FDR=0.05", size = 2.5, color = "#00A087") +
        coord_cartesian(xlim = c(0, x_cap), ylim = c(0, y_cap)) +
        labs(
          title    = glue("{dataset_number} - APA Effect Decomposition ({gran})"),
          subtitle = glue("▲/◆ = capped at 99th pct  |  axes: -log10(FDR)"),
          x = expression(-log[10](FDR[Disease])),
          y = expression(-log[10](FDR[CellType]))
        ) +
        theme_bw(base_size = 12) +
        theme(legend.position  = "right",
              plot.title       = element_text(size = 11),
              plot.subtitle    = element_text(size = 8, color = "grey50"))

    } else {
      # 单分组：barplot，x 轴用 -log10(celltype_fdr)
      fdr_floor <- 1e-300
      sub$x_val <- -log10(pmax(sub$celltype_fdr, fdr_floor))
      thresh    <- -log10(0.05)

      top30 <- sub %>%
        arrange(desc(x_val)) %>%
        slice_head(n = 30) %>%
        mutate(gene = factor(gene, levels = rev(gene)),
               sig  = ifelse(sig_ct, "FDR < 0.05", "NS"))

      p <- ggplot(top30, aes(x = x_val, y = gene, fill = sig)) +
        geom_col() +
        scale_fill_manual(values = c("FDR < 0.05" = "#4DBBD5", "NS" = "grey70"),
                          name = "") +
        geom_vline(xintercept = thresh, linetype = "dashed",
                   color = "#E64B35", linewidth = 0.6) +
        annotate("text", x = thresh, y = Inf, vjust = 1.5, hjust = -0.1,
                 label = "FDR=0.05", size = 2.5, color = "#E64B35") +
        labs(
          title = glue("{dataset_number} - Top APA Cell Type Specificity ({gran})"),
          x = expression(-log[10](FDR[CellType])),
          y = "Gene"
        ) +
        theme_bw(base_size = 12) +
        theme(legend.position = "top",
              plot.title = element_text(size = 11))
    }

    out_pdf <- glue("{fig_dir}/{dataset_number}_apa_glm_{gran}.pdf")
    ggsave(out_pdf, p, width = 7, height = 6)
    message(glue("✓ 保存: {out_pdf}"))
  }
}

plot_glm("GSE130888")
plot_glm("GSE106543")
message("=== 绘图完成 ===")

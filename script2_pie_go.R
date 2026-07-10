
list_of_packages <- c(
  "limma",
  "edgeR",
  "ggplot2",
  "dplyr",
  "plotly",
  "htmlwidgets",
  "RColorBrewer",
  "viridisLite",
  "viridis",
  "stringr",
  "clusterProfiler",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "ChIPseeker",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "tidyr",
  "ggrepel",
  "openxlsx",
  "readxl"
)

lapply(list_of_packages, require, character.only = TRUE)

data_lab <- data %>%
  arrange(desc(perc)) %>%
  mutate(
    prop = n / sum(n),
    ypos = 1 - (cumsum(prop) - 0.5 * prop),
    anno = factor(anno, levels = anno),
    Annoshort = factor(Annoshort, levels = Annoshort)
  )

dmp_annotation_pie <- ggplot(data_lab, aes(x = 1, y = prop, fill = Annoshort)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = pi) +
  theme_void() +
  theme(
    legend.title = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  labs(title = "DMPs' Genomic Annotation") +
  geom_text(
    data = subset(data_lab, inside),
    aes(x = 1, y = ypos, label = anno),
    size = 4
  ) +
  geom_text_repel(
    data = subset(data_lab, !inside),
    aes(x = 1.5, y = ypos, label = anno),
    inherit.aes = FALSE,
    direction = "x",
    force = 2,
    nudge_x = 0.2,
    hjust = 0.9,
    segment.size = 0.4,
    segment.color = "grey50",
    box.padding = 0.5,
    point.padding = 0,
    min.segment.length = 0
  )

plot_go_enrichment <- function(go_data, sample = "TreatVSControl") {
  n_terms <- min(nrow(go_data), 10)

  ggplot(
    go_data[1:n_terms, ],
    aes(
      x = `-log(p-value)`,
      y = reorder(`Ingenuity Canonical Pathways`, `-log(p-value)`),
      fill = `z-score`
    )
  ) +
    geom_bar(stat = "identity") +
    geom_vline(
      xintercept = 1.3,
      linetype = "solid",
      color = "red",
      linewidth = 0.2,
      alpha = 0.3
    ) +
    scale_fill_gradient2(
      low = "#0072B2",
      high = "#E69F00",
      mid = "grey80",
      midpoint = 0,
      name = "z-score"
    ) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid.major = element_line(color = "grey95", size = 0.4),
      panel.grid.minor = element_line(color = "grey95", size = 0.3),
      plot.title = element_blank(),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14, margin = margin(r = 12)),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      legend.key.size = unit(0.4, "cm"),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 10)
    ) +
    xlab("-log(p-value)") +
    ylab(paste0("Enriched BP of ", sample))
}

go_enrichment_plot <- plot_go_enrichment(dat, sample = "DMP")

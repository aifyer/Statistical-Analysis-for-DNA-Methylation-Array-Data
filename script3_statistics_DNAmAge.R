packages <- c(
  "dplyr",
  "readr",
  "stringr",
  "tibble",
  "ggplot2",
  "ggpubr",
  "emmeans"
)

lapply(packages, library, character.only = TRUE)

age_metrics <- c(
  "DNAmAge",
  "DNAmTL",
  "DNAmTLAdjAge",
  "IEAA",
  "IEAAHannum",
  "EEAA"
)

summary_metrics <- c(
  "r_MGUS",
  "r_MM",
  "R2_MGUS",
  "p_MGUS",
  "p_MM",
  "R2_MM",
  "intercept_MGUS",
  "intercept_MM",
  "slope_MGUS",
  "slope_MM",
  "p_slope_difference",
  "p_EAA",
  "ALSM_MGUS_mean",
  "ALSM_MGUS_lowCI",
  "ALSM_MGUS_highCI",
  "ALSM_MM_mean",
  "ALSM_MM_lowCI",
  "ALSM_MM_highCI",
  "ALSM_diff",
  "ALSM_diff_p"
)

statistic_summary <- as.data.frame(
  matrix(
    NA,
    nrow = length(summary_metrics),
    ncol = length(age_metrics),
    dimnames = list(summary_metrics, age_metrics)
  )
)

for (age_metric in age_metrics) {
  message("Running: ", age_metric)
  
  #------------------------------------------------------------
  # 1. Linear Regression
  #------------------------------------------------------------

  residual_metric <- paste0("residuals_", make.names(age_metric))
  fit_age <- lm(as.formula(paste(age_metric, "~ Age")), data = mage)
  mage[[residual_metric]] <- residuals(fit_age)

  fit_lab <- mage %>%
    group_by(Sample_Group) %>%
    summarise(
      model = list(lm(as.formula(paste(age_metric, "~ Age")), data = cur_data())),
      .groups = "drop"
    ) %>%
    mutate(
      slope = sapply(model, \(m) coef(m)[2]),
      intercept = sapply(model, \(m) coef(m)[1]),
      r2 = sapply(model, \(m) summary(m)$r.squared),
      label = paste0(
        Sample_Group,
        ": y = ", round(slope, 3), " x ",
        ifelse(intercept < 0, "- ", "+ "),
        abs(round(intercept, 3)),
        "\nR2 = ", round(r2, 3)
      )
    )

  amage <- mage %>%
    group_by(Sample_Group) %>%
    summarise(
      r = cor(.data[[age_metric]], Age, use = "complete.obs"),
      p = cor.test(.data[[age_metric]], Age)$p.value,
      .groups = "drop"
    )

  lmp <- ggplot(
    mage,
    aes(x = Age, y = .data[[age_metric]], color = Sample_Group)
  ) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 1.4) +
    geom_point(size = 3, alpha = 0.8) +
    scale_color_manual(values = c("MGUS" = "orange", "MM" = "#0072B2")) +
    annotate(
      "text",
      x = max(mage$Age, na.rm = TRUE) - 17,
      y = max(mage[[age_metric]], na.rm = TRUE) + 0.35,
      label = fit_lab$label[fit_lab$Sample_Group == "MGUS"],
      hjust = 0,
      size = 5
    ) +
    annotate(
      "text",
      x = min(mage$Age, na.rm = TRUE),
      y = min(mage[[age_metric]], na.rm = TRUE) + 0.5,
      label = fit_lab$label[fit_lab$Sample_Group == "MM"],
      hjust = 0,
      size = 5
    ) +
    scale_y_continuous(
      limits = c(
        min(mage[[age_metric]], na.rm = TRUE),
        max(mage[[age_metric]], na.rm = TRUE) + 0.4
      )
    ) +
    labs(
      title = age_metric,
      x = "Chronological age (year)",
      y = age_metric,
      color = NULL
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 14),
      legend.position = c(0.15, 0.95),
      legend.direction = "horizontal",
      legend.text = element_text(size = 14),
      legend.background = element_blank()
    )

  #------------------------------------------------------------
  # 2. Residual T.test
  #------------------------------------------------------------
  p_EAA <- t.test(
    as.formula(paste(residual_metric, "~ Sample_Group")),
    data = mage
  )$p.value

  eaap <- ggplot(
    mage,
    aes(
      x = Sample_Group,
      y = .data[[residual_metric]],
      fill = Sample_Group
    )
  ) +
    geom_boxplot(width = 0.5, alpha = 0.6, outlier.shape = NA) +
    geom_jitter(
      aes(color = Sample_Group),
      width = 0.12,
      size = 3,
      alpha = 0.8
    ) +
    scale_fill_manual(values = c("MGUS" = "orange", "MM" = "#0072B2")) +
    scale_color_manual(values = c("MGUS" = "orange", "MM" = "#0072B2")) +
    annotate(
      "text",
      x = 1.5,
      y = max(mage[[residual_metric]], na.rm = TRUE) + 1,
      label = paste0("p = ", signif(p_EAA, 3)),
      hjust = 0.5,
      vjust = -0.2,
      size = 5
    ) +
    labs(
      x = NULL,
      y = paste0(age_metric, " Residual")
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.title.y = element_text(size = 18),
      axis.text = element_text(size = 14),
      legend.position = "none"
    )

  if (age_metric == "DNAmTL") {
    covariates <- c("Sex")
  } else {
    covariates <- c(
      "Sex",
      "CD8T", "CD4T", "NK", "Bcell", "Mono", "Gran",
      "PlasmaBlast", "CD8pCD28nCD45RAn",
      "CD8.naive", "CD4.naive"
    )
  }

  #------------------------------------------------------------
  # 3. ALSM
  #------------------------------------------------------------
  
  fit_alsm <- lm(
    as.formula(
      paste(
        residual_metric,
        "~ Sample_Group +",
        paste(covariates, collapse = " + ")
      )
    ),
    data = mage
  )

  emm <- as.data.frame(emmeans(fit_alsm, ~ Sample_Group))
  emm_pair <- as.data.frame(pairs(emmeans(fit_alsm, ~ Sample_Group)))

  pval_alsm <- emm_pair$p.value[1]

  alsmp <- ggplot(
    emm,
    aes(x = Sample_Group, y = emmean, color = Sample_Group)
  ) +
    geom_point(shape = 15, size = 12) +
    geom_errorbar(
      aes(ymin = lower.CL, ymax = upper.CL),
      width = 0.08
    ) +
    scale_color_manual(values = c("MGUS" = "orange", "MM" = "#0072B2")) +
    annotate(
      "text",
      x = 1.5,
      y = max(emm$upper.CL, na.rm = TRUE) + 0.5,
      label = paste0("p = ", signif(pval_alsm, 3)),
      size = 5
    ) +
    labs(
      x = NULL,
      y = paste0("ALSM of ", age_metric, " Residual")
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.title.y = element_text(size = 10),
      legend.position = "none"
    )
  
  #------------------------------------------------------------
  # 4. Test for Difference in Regression Slopes
  #------------------------------------------------------------
  
  
  fit_slope <- lm(
    as.formula(paste(age_metric, "~ Age * Sample_Group")),
    data = mage
  )

  p_slope_difference <- summary(fit_slope)$coefficients[
    grep("Age:Sample_Group", rownames(summary(fit_slope)$coefficients)),
    "Pr(>|t|)"
  ]

  statistic_summary["r_MGUS", age_metric] <- amage$r[amage$Sample_Group == "MGUS"]
  statistic_summary["r_MM", age_metric] <- amage$r[amage$Sample_Group == "MM"]

  statistic_summary["p_MGUS", age_metric] <- amage$p[amage$Sample_Group == "MGUS"]
  statistic_summary["p_MM", age_metric] <- amage$p[amage$Sample_Group == "MM"]

  statistic_summary["R2_MGUS", age_metric] <- fit_lab$r2[fit_lab$Sample_Group == "MGUS"]
  statistic_summary["R2_MM", age_metric] <- fit_lab$r2[fit_lab$Sample_Group == "MM"]

  statistic_summary["intercept_MGUS", age_metric] <- fit_lab$intercept[fit_lab$Sample_Group == "MGUS"]
  statistic_summary["intercept_MM", age_metric] <- fit_lab$intercept[fit_lab$Sample_Group == "MM"]

  statistic_summary["slope_MGUS", age_metric] <- fit_lab$slope[fit_lab$Sample_Group == "MGUS"]
  statistic_summary["slope_MM", age_metric] <- fit_lab$slope[fit_lab$Sample_Group == "MM"]

  statistic_summary["p_slope_difference", age_metric] <- p_slope_difference
  statistic_summary["p_EAA", age_metric] <- p_EAA

  statistic_summary["ALSM_MGUS_mean", age_metric] <- emm$emmean[emm$Sample_Group == "MGUS"]
  statistic_summary["ALSM_MGUS_lowCI", age_metric] <- emm$lower.CL[emm$Sample_Group == "MGUS"]
  statistic_summary["ALSM_MGUS_highCI", age_metric] <- emm$upper.CL[emm$Sample_Group == "MGUS"]

  statistic_summary["ALSM_MM_mean", age_metric] <- emm$emmean[emm$Sample_Group == "MM"]
  statistic_summary["ALSM_MM_lowCI", age_metric] <- emm$lower.CL[emm$Sample_Group == "MM"]
  statistic_summary["ALSM_MM_highCI", age_metric] <- emm$upper.CL[emm$Sample_Group == "MM"]

  statistic_summary["ALSM_diff", age_metric] <- emm_pair$estimate[1]
  statistic_summary["ALSM_diff_p", age_metric] <- emm_pair$p.value[1]
}

make_rnk <- function(data, direction = "private") {
  ranked_data <- data %>%
    filter(!is.na(p_value), !is.na(gene), p_value > 0, !is.na(effect)) %>%
    mutate(
      direction_value = case_when(
        direction == "private" ~ 1,
        direction == "both" ~ sign(effect)
      ),
      score_raw = direction_value * (-log10(p_value)),
      tie_break = rank(gene, ties.method = "first") * 1e-12,
      score = score_raw + tie_break
    ) %>%
    arrange(desc(score)) %>%
    select(gene, score)

  stopifnot(!any(duplicated(ranked_data$score)))

  ranked_data
}

ora_results <- gost(
  query = gmus,
  organism = "hsapiens",
  sources = c(
    "GO:BP",
    "REAC",
    "TF",
    "MIRNA",
    "HPA",
    "CORUM",
    "HP"
  ),
  correction_method = "g_SCS"
)

ora_results_table <- ora_results$result %>%
  mutate(
    across(
      where(is.list),
      ~ sapply(.x, paste, collapse = ";")
    )
  )

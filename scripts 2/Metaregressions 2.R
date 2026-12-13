## FERREIRA, Vitor

## METAREGRESSIONS ##

## PACKAGES ##
library(readxl)
library(dplyr)
library(tibble)
library(writexl)
library(metafor)
library(broom)
library(clubSandwich)

## CALCULATION OF lnRR AND SAMPLING VARIANCES ##

data <- read_excel("Extraction dataset.xlsx", na = c("", "NA", "NaN", "N/A", "#N/A"))

original_cols <- names(data)

metric_info <- tibble(
  Metric = c("Taxonomic", "Functional", "Phylogenetic"),
  mean_col = c("tax_beta_Mean", "fun_beta_Mean", "phy_beta_Mean"),
  sd_col = c("tax_beta_SD", "fun_beta_SD", "phy_beta_SD"),
  n_col = c("tax_beta_N", "fun_beta_N", "phy_beta_N")
)

cols_to_numeric <- unique(c(metric_info$mean_col, metric_info$sd_col, metric_info$n_col))

data <- data %>%
  mutate(
    Row_ID = row_number(),
    lnRR_Group = trimws(as.character(lnRR_Group)),
    across(
      all_of(cols_to_numeric),
      ~ suppressWarnings(as.numeric(gsub(",", ".", as.character(.x))))
    )
  )

make_meta_pairs <- function(metric_name, mean_col, sd_col, n_col) {
  
  treatments <- data %>%
    filter(
      lnRR_Group == "Treatment",
      !is.na(.data[[mean_col]]),
      !is.na(.data[[sd_col]]),
      !is.na(.data[[n_col]]),
      .data[[mean_col]] > 0,
      .data[[sd_col]] >= 0,
      .data[[n_col]] > 0
    ) %>%
    mutate(
      Metric = metric_name,
      Treatment_Row_ID = Row_ID,
      Treatment_Impact_degree = Impact_degree,
      Treatment_Beta = .data[[mean_col]],
      Treatment_SD = .data[[sd_col]],
      Treatment_N = .data[[n_col]]
    )
  
  controls <- data %>%
    filter(
      lnRR_Group == "Control",
      !is.na(.data[[mean_col]]),
      !is.na(.data[[sd_col]]),
      !is.na(.data[[n_col]]),
      .data[[mean_col]] > 0,
      .data[[sd_col]] >= 0,
      .data[[n_col]] > 0
    ) %>%
    transmute(
      `Study case_ID`,
      Metric = metric_name,
      Control_Row_ID = Row_ID,
      Control_Impact_degree = Impact_degree,
      Control_Beta = .data[[mean_col]],
      Control_SD = .data[[sd_col]],
      Control_N = .data[[n_col]]
    )
  
  treatments %>%
    inner_join(
      controls,
      by = c("Study case_ID", "Metric"),
      relationship = "many-to-many"
    ) %>%
    mutate(
      lnRR = log(Treatment_Beta / Control_Beta),
      vi = (Treatment_SD^2 / (Treatment_N * Treatment_Beta^2)) +
        (Control_SD^2 / (Control_N * Control_Beta^2)),
      sei = sqrt(vi)
    )
}

meta_pairs <- lapply(seq_len(nrow(metric_info)), function(i) {
  make_meta_pairs(
    metric_name = metric_info$Metric[i],
    mean_col = metric_info$mean_col[i],
    sd_col = metric_info$sd_col[i],
    n_col = metric_info$n_col[i]
  )
}) %>%
  bind_rows() %>%
  filter(
    !is.na(lnRR),
    !is.na(vi),
    vi > 0
  ) %>%
  mutate(
    Study_case = `Study case_ID`
  )

## 1. PREPARE MODERATOR DATA ##

moderators <- c("Metric", "Impact", "Design", "Group")

filter_meta <- function(mod) {
  
  d <- meta_pairs %>%
    filter(
      !is.na(.data[[mod]]),
      !is.na(Article_ID),
      !is.na(Study_case),
      is.finite(lnRR),
      is.finite(vi),
      vi > 0
    )
  
  d[[mod]] <- droplevels(factor(d[[mod]]))
  d
}

meta_data <- setNames(
  lapply(moderators, filter_meta),
  moderators
)

# Taxonomic as the reference level for Metric
meta_data$Metric$Metric <- relevel(
  meta_data$Metric$Metric,
  ref = "Taxonomic"
)

## 2. MODEL FITTING FUNCTION ##

fit_meta <- function(data, mod, comparison = FALSE) {
  
  if (nlevels(data[[mod]]) < if (comparison) 2 else 1) {
    return(NULL)
  }
  
  rma.mv(
    yi = lnRR,
    V = vi,
    mods = reformulate(mod, intercept = comparison),
    random = ~ 1 | Article_ID/Study_case,
    data = data,
    method = "REML"
  )
}

## 3. GLOBAL MODEL — INTERCEPT-ONLY ##

overall_meta_model <- rma.mv(
  yi = lnRR,
  V = vi,
  random = ~ 1 | Article_ID/Study_case,
  data = meta_pairs,
  method = "REML"
)

## 4. MODELS WITHOUT INTERCEPT — MODERATOR-SPECIFIC ##

meta_models <- setNames(
  lapply(moderators, function(m) {
    fit_meta(meta_data[[m]], m)
  }),
  moderators
)

## 5. MODELS WITH INTERCEPT — MODERATOR COMPARISONS ##

meta_comparisons <- setNames(
  lapply(moderators, function(m) {
    fit_meta(meta_data[[m]], m, comparison = TRUE)
  }),
  moderators
)

## 6. CALCULATE I² FOR MULTILEVEL MODELS ##

calcular_I2 <- function(model) {
  
  if (is.null(model)) return(NULL)
  
  # Sampling variance matrix
  V <- as.matrix(model$V)
  
  # Fixed-effects design matrix
  X <- as.matrix(model$X)
  
  # Weight matrix
  W <- solve(V)
  
  # Projection matrix
  P <- W -
    W %*% X %*%
    solve(t(X) %*% W %*% X) %*%
    t(X) %*% W
  
  # Typical sampling variance
  v_tilde <- (model$k - model$p) / sum(diag(P))
  
  # Variance components
  sigma2 <- model$sigma2
  
  # I² for each hierarchical level
  I2 <- 100 * sigma2 / (sum(sigma2) + v_tilde)
  
  # Results
  tibble(
    I2_Article = I2[1],
    I2_SC = I2[2],
    I2_Total = sum(I2)
  )
}

## 7. EXTRACT MODEL RESULTS ##

extract_meta <- function(model, moderator, comparison = FALSE) {
  
  if (is.null(model)) return(tibble())
  
  term <- rownames(model$b)
  
  if (!comparison) {
    term <- if (moderator == "Overall") {
      "Overall"
    } else {
      substring(term, nchar(moderator) + 1)
    }
  }
  
  # Calculate I²
  I2 <- calcular_I2(model)
  
  tibble(
    Moderator = moderator,
    Level = term,
    Estimate = as.numeric(model$b),
    SE = as.numeric(model$se),
    z = as.numeric(model$zval),
    p = as.numeric(model$pval),
    CI_low = as.numeric(model$ci.lb),
    CI_high = as.numeric(model$ci.ub),
    k = model$k,
    QE = model$QE,
    QE_p = model$QEp,
    QM = model$QM,
    QM_p = model$QMp,
    Sigma2_Article = model$sigma2[1],
    Sigma2_SC = model$sigma2[2],
    I2_Article = I2$I2_Article,
    I2_SC = I2$I2_SC,
    I2_Total = I2$I2_Total
  )
}

## 8. RESULTS — GLOBAL AND MODERATOR-SPECIFIC MODELS ##

meta_summary <- bind_rows(
  extract_meta(overall_meta_model, "Overall"),
  lapply(moderators, function(m) {
    extract_meta(meta_models[[m]], m)
  })
) %>%
  rename(Mean_lnRR = Estimate)

print(meta_summary, n = Inf, width = Inf)

## 9. RESULTS — MODERATOR COMPARISONS ##

meta_comparison_summary <- bind_rows(
  lapply(moderators, function(m) {
    extract_meta(
      meta_comparisons[[m]],
      m,
      comparison = TRUE
    )
  })
)

print(meta_comparison_summary, n = Inf, width = Inf)

## 10. HETEROGENEITY SUMMARY BY MODEL ##

heterogeneity_summary <- bind_rows(
  
  tibble(
    Moderator = "Overall",
    Sigma2_Article = overall_meta_model$sigma2[1],
    Sigma2_SC = overall_meta_model$sigma2[2],
    calcular_I2(overall_meta_model)
  ),
  
  bind_rows(
    lapply(moderators, function(m) {
      
      model <- meta_models[[m]]
      
      if (is.null(model)) return(tibble())
      
      tibble(
        Moderator = m,
        Sigma2_Article = model$sigma2[1],
        Sigma2_SC = model$sigma2[2],
        calcular_I2(model)
      )
    })
  )
)

print(heterogeneity_summary, n = Inf, width = Inf)

## 11. FULL MODEL OUTPUT ##

# Global model
summary(overall_meta_model)

# Moderator-specific models and moderator comparisons
for (m in moderators) {
  
  cat("\n\nMODERATOR:", m, "— WITHOUT INTERCEPT\n")
  
  if (!is.null(meta_models[[m]])) {
    print(summary(meta_models[[m]]))
  }
  
  cat("\nMODERATOR:", m, "— WITH INTERCEPT\n")
  
  if (!is.null(meta_comparisons[[m]])) {
    print(summary(meta_comparisons[[m]]))
  }
}

## 12. EGGER'S REGRESSION TEST FOR FUNNEL-PLOT ASYMMETRY ##

## 12.1. PREPARE DATA ##

egger_data <- meta_pairs %>%
  filter(
    !is.na(Article_ID),
    !is.na(Study_case),
    is.finite(lnRR),
    is.finite(vi),
    vi > 0
  ) %>%
  mutate(
    sei = sqrt(vi)
  )

## 12.2. EGGER'S REGRESSION MODEL ##

egger_meta_model <- rma.mv(
  yi = lnRR,
  V = vi,
  mods = ~ sei,
  random = ~ 1 | Article_ID/Study_case,
  data = egger_data,
  method = "REML"
)

summary(egger_meta_model)

## 12.3. ROBUST INFERENCE — ARTICLE_ID ##

egger_meta_robust <- robust(
  egger_meta_model,
  cluster = egger_data$Article_ID,
  clubSandwich = TRUE
)

print(egger_meta_robust)

## SAMPLE SIZE ##

meta_pairs %>%
  summarise(
    Articles = n_distinct(Article_ID),
    Study_cases = n_distinct(Study_case),
    lnRR = n()
  )

## END ##

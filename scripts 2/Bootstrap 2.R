## FERREIRA, Vitor

## BOOTSTRAP RESAMPLING PROCEDURE ##

## PACKAGES ##
library(readxl)
library(dplyr)
library(purrr)
library(writexl)
library(ragg)
library(ggplot2)

## CALCULATION LNRR FOR EVERY POSSIBLE PAIR WITHIN STUDY CASES ##

data <- read_excel("Extraction dataset.xlsx", na = c("", "NA", "NaN", "N/A", "#N/A"))

original_cols <- names(data)
metrics <- c(tax_beta_Mean = "Taxonomic", fun_beta_Mean = "Functional", phy_beta_Mean = "Phylogenetic")

data <- data %>%
  mutate(Row_ID = row_number(),
         lnRR_Group = trimws(as.character(lnRR_Group)),
         across(all_of(names(metrics)), ~ suppressWarnings(as.numeric(gsub(",", ".", .x)))))

calculate_lnRR <- function(metric_col, metric_name) {
  treatments <- data %>%
    filter(lnRR_Group == "Treatment", !is.na(.data[[metric_col]])) %>%
    mutate(Metric = metric_name,
           Treatment_Row_ID = Row_ID,
           Treatment_Impact_degree = Impact_degree,
           Treatment_Beta = .data[[metric_col]])
  
  controls <- data %>%
    filter(lnRR_Group == "Control", !is.na(.data[[metric_col]])) %>%
    transmute(`Study case_ID`,
              Control_Row_ID = Row_ID,
              Control_Impact_degree = Impact_degree,
              Control_Beta = .data[[metric_col]])
  
  treatments %>%
    inner_join(controls, by = "Study case_ID", relationship = "many-to-many") %>%
    mutate(lnRR = log(Treatment_Beta / Control_Beta))
}

lnRR_pairs <- map2_dfr(names(metrics), metrics, calculate_lnRR) %>%
  select(all_of(original_cols), Metric,
         Treatment_Row_ID, Treatment_Impact_degree, Treatment_Beta,
         Control_Row_ID, Control_Impact_degree, Control_Beta, lnRR) %>%
  arrange(`Study case_ID`, Metric, Treatment_Row_ID, Control_Row_ID)

glimpse(lnRR_pairs)

## HIERARCHICAL BOOTSTRAP RESAMPLING PROCEDURE ##
## THREE-LEVEL HIERARCHICAL BOOTSTRAP FUNCTION ##
## Resample articles > study cases within articles > lnRR within study cases ##
## Calculate means within study cases > within articles > across articles ##

bootstrap_lnRR <- function(data, moderator = NULL, n_iter = 10000, seed = 123,
                           id_col = "Study case_ID", article_col = "Article_ID",
                           effect_col = "lnRR") {
  set.seed(seed)
  
  moderator_name <- if (is.null(moderator)) "Overall" else moderator
  
  bootstrap_data <- data %>%
    transmute(
      Study_case = as.character(.data[[id_col]]),
      Article_ID = as.character(.data[[article_col]]),
      Effect_size = as.numeric(as.character(.data[[effect_col]])),
      Moderator = if (is.null(moderator)) {
        "Overall"
      } else {
        as.character(.data[[moderator]])
      }
    ) %>%
    filter(
      !is.na(Article_ID),
      !is.na(Study_case),
      is.finite(Effect_size),
      !is.na(Moderator)
    )
  
  results <- lapply(unique(bootstrap_data$Moderator), function(level_name) {
    
    level_data <- bootstrap_data %>%
      filter(Moderator == level_name)
    
    articles <- split(level_data, level_data$Article_ID)
    
    effects_by_article <- lapply(articles, function(article_data) {
      split(article_data$Effect_size, article_data$Study_case)
    })
    
    n_articles <- length(effects_by_article)
    
    bootstrap_means <- replicate(n_iter, {
      
      # Resample articles with replacement
      sampled_articles <- sample.int(
        n = n_articles,
        size = n_articles,
        replace = TRUE
      )
      
      article_means <- vapply(sampled_articles, function(i) {
        study_cases <- effects_by_article[[i]]
        
        # Resample study cases with replacement within each sampled article
        sampled_scs <- sample.int(
          n = length(study_cases),
          size = length(study_cases),
          replace = TRUE
        )
        
        sc_means <- vapply(sampled_scs, function(j) {
          effects <- study_cases[[j]]
          
          # Resample lnRR estimates with replacement within each sampled study case
          mean(effects[sample.int(
            n = length(effects),
            size = length(effects),
            replace = TRUE
          )])
        }, numeric(1))
        
        mean(sc_means)
      }, numeric(1))
      
      # Calculate the equally weighted mean across sampled articles
      mean(article_means)
    })
    
    summary <- tibble(
      Moderator = moderator_name,
      Level = level_name,
      Mean_lnRR = mean(bootstrap_means),
      Median_lnRR = median(bootstrap_means),
      CI_low = as.numeric(quantile(bootstrap_means, 0.025)),
      CI_high = as.numeric(quantile(bootstrap_means, 0.975)),
      n_iter = n_iter,
      n_Articles = n_articles,
      n_Study_cases = nrow(
        distinct(level_data, Article_ID, Study_case)
      ),
      n_lnRR_total = nrow(level_data)
    )
    
    iterations <- tibble(
      Moderator = moderator_name,
      Level = level_name,
      Iteration = seq_len(n_iter),
      Mean_lnRR = bootstrap_means
    )
    
    list(summary = summary, iterations = iterations)
  })
  
  list(
    summary = bind_rows(lapply(results, `[[`, "summary")),
    iterations = bind_rows(lapply(results, `[[`, "iterations"))
  )
}

## RUNNING BOOTSTRAPS ##

overall_boot <- bootstrap_lnRR(
  data = lnRR_pairs, moderator = NULL, n_iter = 10000
)

metric_boot <- bootstrap_lnRR(
  data = lnRR_pairs, moderator = "Metric", n_iter = 10000
)

impact_boot <- bootstrap_lnRR(
  data = lnRR_pairs, moderator = "Impact", n_iter = 10000
)

design_boot <- bootstrap_lnRR(
  data = lnRR_pairs, moderator = "Design", n_iter = 10000
)

group_boot <- bootstrap_lnRR(
  data = lnRR_pairs, moderator = "Group", n_iter = 10000
)

## COMBINE MAIN BOOTSTRAP RESULTS ##
bootstrap_full_summary <- bind_rows(
  overall_boot$summary,
  metric_boot$summary,
  impact_boot$summary,
  design_boot$summary,
  group_boot$summary
)

all_boot_summary_com <- bootstrap_full_summary
print(all_boot_summary_com, n = Inf, width = Inf)

## PLOTTING MAIN RESULTS ##
## PREPARE PLOT DATA ##

plot_data_com <- all_boot_summary_com %>%
  filter(n_Articles >= 10) %>%
  mutate(
    Moderator = recode(
      Moderator,
      "Overall" = "Global",
      "Metric" = "Facet"
    ),
    Level = recode(
      Level,
      "Overall" = "Global",
      "Segregated" = "Spatially segregated",
      "Interspersed" = "Spatially interspersed"
    ),
    Direction = case_when(
      CI_low > 0 ~ "Differentiation",
      CI_high < 0 ~ "Homogenization",
      TRUE ~ "No clear direction"
    )
  )

section_order <- c(
  "Global",
  "Facet",
  "Impact",
  "Design",
  "Group"
)

level_order <- c(
  "Global",
  "Taxonomic", "Functional",
  "Hydrological alteration", "Pollution/nutrients",
  "Land use", "Multiple", "Invasion",
  "Spatially segregated", "Spatially interspersed", "Spatiotemporal",
  "Fish", "Invertebrates", "Zooplankton"
)

moderator_colors <- c(
  "Global" = "#9E9E9E",
  "Facet" = "#3B6EA8",
  "Impact" = "#B65A3A",
  "Design" = "#4E8F74",
  "Group" = "#8E6AAE"
)

plot_data_com <- plot_data_com %>%
  mutate(
    Moderator = factor(Moderator, levels = section_order),
    order_level = match(Level, level_order),
    order_level = if_else(is.na(order_level), 999L, order_level),
    
    Level_label = if_else(
      Level == "Global",
      paste0(
        Level, "  (",
        n_Articles, " A; ",
        n_Study_cases, " SC; ",
        n_lnRR_total, " lnRR)"
      ),
      paste0(
        Level, "  (",
        n_Articles, "; ",
        n_Study_cases, "; ",
        n_lnRR_total, ")"
      )
    ),
    
    Plot_ID = paste(Moderator, Level_label, sep = "___")
  ) %>%
  arrange(Moderator, order_level, Level) %>%
  mutate(
    Plot_ID = factor(Plot_ID, levels = rev(unique(Plot_ID)))
  )

## PLOT ##

all_boot_plot_com <- ggplot(
  plot_data_com,
  aes(x = Mean_lnRR, y = Plot_ID)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_errorbarh(
    aes(
      xmin = CI_low,
      xmax = CI_high,
      color = Moderator
    ),
    height = 0.3,
    linewidth = 1.2
  ) +
  geom_point(
    aes(fill = Moderator),
    shape = 21,
    color = "white",
    stroke = 1,
    size = 4
  ) +
  facet_grid(
    Moderator ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(
      Moderator = function(x) ifelse(x == "Global", "", x)
    )
  ) +
  scale_y_discrete(
    labels = function(x) sub("^.*___", "", x)
  ) +
  scale_color_manual(values = moderator_colors) +
  scale_fill_manual(values = moderator_colors) +
  guides(
    color = "none",
    fill = "none"
  ) +
  labs(
    x = "Effect size (lnRR)",
    y = NULL
  ) +
  theme_bw(base_size = 20) +
  theme(
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.right = element_text(
      angle = 90,
      hjust = 0.5,
      vjust = 0.5
    ),
    axis.text.y = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    legend.position = "none",
    panel.spacing.y = grid::unit(0.8, "lines")
  )

all_boot_plot_com

ggsave(
  filename = "Results NEW.tiff",
  plot = all_boot_plot_com,
  width = 9,
  height = 6,
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw"
)

## MODERATOR LEVELS REPRESENTED BY FEWER THAN 10 ARTICLES ##
## PLOTTING LOW-SAMPLE RESULTS ##

low_sample_boot_summary <- bind_rows(
  overall_boot$summary,
  metric_boot$summary,
  impact_boot$summary,
  design_boot$summary,
  group_boot$summary
) %>%
  filter(n_Articles < 10) %>%
  mutate(
    Moderator = recode(
      Moderator,
      "Overall" = "Global",
      "Metric" = "Facet",
      "Impact" = "Impact",
      "Design" = "Design",
      "Group" = "Group"
    ),
    Level = recode(
      Level,
      "Overall" = "Global",
      "Segregated" = "Spatially segregated",
      "Interspersed" = "Spatially interspersed",
      "Spatiotemporal" = "Spatiotemporal"
    ),
    Direction = case_when(
      CI_low > 0 ~ "Differentiation",
      CI_high < 0 ~ "Homogenization",
      TRUE ~ "No clear direction"
    )
  )

low_sample_level_order <- c(
  "Global",
  "Taxonomic", "Functional", "Phylogenetic",
  "Hydrological alteration", "Pollution/nutrients", "Land use", "Multiple", "Invasion",
  "Spatially segregated", "Spatially interspersed", "Spatiotemporal",
  "Fish", "Invertebrates", "Zooplankton", "Algae", "Phytoplankton", "Macrophyte"
)

low_sample_plot_data <- low_sample_boot_summary %>%
  mutate(
    Moderator = factor(Moderator, levels = section_order),
    order_level = match(Level, low_sample_level_order),
    order_level = if_else(is.na(order_level), 999L, order_level)
  ) %>%
  arrange(Moderator, order_level, Level) %>%
  mutate(
    Level_label = if_else(
      row_number() == 1,
      paste0(
        Level, "  (",
        n_Articles, " A; ",
        n_Study_cases, " SC; ",
        n_lnRR_total, " lnRR)"
      ),
      paste0(
        Level, "  (",
        n_Articles, "; ",
        n_Study_cases, "; ",
        n_lnRR_total, ")"
      )
    ),
    Plot_ID = paste(Moderator, Level_label, sep = "___"),
    Plot_ID = factor(Plot_ID, levels = rev(unique(Plot_ID)))
  )

low_sample_boot_plot <- ggplot(low_sample_plot_data, aes(x = Mean_lnRR, y = Plot_ID)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_errorbarh(
    aes(
      xmin = CI_low,
      xmax = CI_high,
      color = Moderator
    ),
    height = 0.3,
    linewidth = 1.2
  ) +
  geom_point(
    aes(fill = Moderator),
    shape = 21,
    color = "white",
    stroke = 1,
    size = 4
  ) +
  facet_grid(
    Moderator ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(
      Moderator = function(x) ifelse(x == "Global", "", x)
    )
  ) +
  scale_y_discrete(
    labels = function(x) sub("^.*___", "", x)
  ) +
  scale_color_manual(values = moderator_colors) +
  scale_fill_manual(values = moderator_colors) +
  guides(
    color = "none",
    fill = "none"
  ) +
  labs(
    x = "Effect size (lnRR)",
    y = NULL
  ) +
  theme_bw(base_size = 20) +
  theme(
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.right = element_text(
      angle = 90,
      hjust = 0.5,
      vjust = 0.5
    ),
    axis.text.y = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    legend.position = "none",
    panel.spacing.y = grid::unit(0.8, "lines")
  )

low_sample_boot_plot

ggsave(
  filename = "Low sample results NEW.tiff",
  plot = low_sample_boot_plot,
  width = 9,
  height = 7,
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw"
)

## GLOBAL BOOTSTRAP — WITHOUT FISH AND INVERTEBRATES ##

other_groups_data <- lnRR_pairs %>%
  filter(!Group %in% c("Fish", "Invertebrates"))

global_without_fish_inv_boot <- bootstrap_lnRR(
  data = other_groups_data,
  moderator = NULL,
  n_iter = 10000
)

print(global_without_fish_inv_boot$summary, width = Inf)

## LEAVE-ONE-ARTICLE-OUT BOOTSTRAP ##

leave_one_out_bootstrap_lnRR <- function(data,
                                         n_iter = 10000,
                                         seed = 123,
                                         id_col = "Study case_ID",
                                         article_col = "Article_ID",
                                         effect_col = "lnRR") {
  
  if (!effect_col %in% names(data) && "lnrr" %in% names(data)) {
    data <- data %>% rename(lnRR = lnrr)
    effect_col <- "lnRR"
  }
  
  if (!id_col %in% names(data)) {
    stop(paste0("Column '", id_col, "' not found in data."))
  }
  
  if (!article_col %in% names(data)) {
    stop(paste0("Column '", article_col, "' not found in data."))
  }
  
  if (!effect_col %in% names(data)) {
    stop(paste0("Column '", effect_col, "' not found in data."))
  }
  
  # Same cleaning used by the main bootstrap
  valid_data <- data %>%
    mutate(
      Study_case = as.character(.data[[id_col]]),
      Article_ID_clean = as.character(.data[[article_col]]),
      Effect_size = as.numeric(as.character(.data[[effect_col]]))
    ) %>%
    filter(
      !is.na(Study_case),
      !is.na(Article_ID_clean),
      is.finite(Effect_size)
    )
  
  articles <- sort(unique(valid_data$Article_ID_clean))
  
  if (length(articles) < 2) {
    stop("At least two independent articles are required.")
  }
  
  # Full-data bootstrap
  full_boot <- bootstrap_lnRR(
    data = valid_data,
    moderator = NULL,
    n_iter = n_iter,
    seed = seed,
    id_col = id_col,
    article_col = article_col,
    effect_col = effect_col
  )
  
  full_summary <- full_boot$summary %>%
    mutate(Analysis = "Full data")
  
  full_mean <- full_summary$Mean_lnRR[1]
  full_ci_low <- full_summary$CI_low[1]
  full_ci_high <- full_summary$CI_high[1]
  
  # Information on what is removed each time
  removed_info <- valid_data %>%
    group_by(Article_ID_clean) %>%
    summarise(
      Removed_n_Study_cases = n_distinct(Study_case),
      Removed_n_lnRR = n(),
      .groups = "drop"
    )
  
  # Leave-one-article-out bootstrap
  loo_summary <- purrr::map_dfr(seq_along(articles), function(i) {
    
    article <- articles[i]
    
    # Remove the entire article, including all its SCs and lnRR
    data_loo <- valid_data %>%
      filter(Article_ID_clean != article)
    
    boot_loo <- bootstrap_lnRR(
      data = data_loo,
      moderator = NULL,
      n_iter = n_iter,
      seed = seed + i,
      id_col = id_col,
      article_col = article_col,
      effect_col = effect_col
    )
    
    boot_loo$summary %>%
      mutate(
        Removed_Article = article,
        Analysis = "Leave-one-out"
      )
    
  }) %>%
    left_join(
      removed_info,
      by = c("Removed_Article" = "Article_ID_clean")
    ) %>%
    mutate(
      Full_Mean_lnRR = full_mean,
      Full_CI_low = full_ci_low,
      Full_CI_high = full_ci_high,
      Delta_Mean_lnRR = Mean_lnRR - full_mean,
      Abs_Delta_Mean_lnRR = abs(Delta_Mean_lnRR),
      Change_pct = if (full_mean != 0) {
        100 * Delta_Mean_lnRR / abs(full_mean)
      } else {
        NA_real_
      },
      CI_overlaps_zero = CI_low <= 0 & CI_high >= 0,
      Inference = case_when(
        CI_low > 0 ~ "Differentiation",
        CI_high < 0 ~ "Homogenization",
        TRUE ~ "Overlaps zero"
      )
    ) %>%
    arrange(desc(Abs_Delta_Mean_lnRR))
  
  list(
    full = full_summary,
    leave_one_out = loo_summary
  )
}

## RUN LEAVE-ONE-ARTICLE-OUT ##

loo_global <- leave_one_out_bootstrap_lnRR(
  data = lnRR_pairs,
  n_iter = 10000,
  seed = 123,
  id_col = "Study case_ID",
  article_col = "Article_ID",
  effect_col = "lnRR"
)

# Full-data results
loo_global$full

# Leave-one-out results
loo_global$leave_one_out %>%
  select(
    Removed_Article,
    Mean_lnRR,
    CI_low,
    CI_high,
    Delta_Mean_lnRR,
    Abs_Delta_Mean_lnRR,
    Change_pct,
    Removed_n_Study_cases,
    Removed_n_lnRR,
    n_Articles,
    n_Study_cases,
    Inference
  ) %>%
  arrange(desc(Abs_Delta_Mean_lnRR)) %>%
  print(n = Inf)

## PLOT 1 — LEAVE-ONE-OUT MEAN AND 95% CI ##

loo_plot_data <- loo_global$leave_one_out %>%
  mutate(
    Removed_Article = reorder(Removed_Article, Mean_lnRR)
  )

loo <- ggplot(
  loo_plot_data,
  aes(x = Removed_Article, y = Mean_lnRR)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "black"
  ) +
  geom_hline(
    yintercept = loo_global$full$Mean_lnRR[1],
    linetype = "dashed",
    color = "red"
  ) +
  geom_pointrange(
    aes(ymin = CI_low, ymax = CI_high)
  ) +
  coord_flip() +
  labs(
    x = "Removed article",
    y = "Mean lnRR after removing one article (95% CI)"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 12),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_text(size = 18),
    axis.title.x = element_text(size = 18)
  )

loo

ggsave(
  filename = "Leave-one-out NEW.tiff",
  plot = loo,
  width = 8,
  height = 10,
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw"
)

## PLOT 2 — CHANGE IN MEAN lnRR ##

loo_delta <- loo_global$leave_one_out %>%
  mutate(
    Removed_Article = reorder(
      Removed_Article,
      Delta_Mean_lnRR
    )
  ) %>%
  ggplot(
    aes(x = Removed_Article, y = Delta_Mean_lnRR)
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  geom_point() +
  coord_flip() +
  labs(
    x = "Removed article",
    y = "Change in mean lnRR after removal"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 12),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_text(size = 18),
    axis.title.x = element_text(size = 18)
  )

loo_delta

ggsave(
  filename = "Leave-one-out DELTA NEW.tiff",
  plot = loo_delta,
  width = 8,
  height = 10,
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw"
)

## SUMMARY OF ARTICLE EXCLUSIONS ##
## Counts and percentages are calculated from the bootstrap results ##

loo_inference_summary <- loo_global$leave_one_out %>%
  count(Inference, name = "n_Articles") %>%
  mutate(
    Percent = round(100 * n_Articles / sum(n_Articles), 1)
  )

print(loo_inference_summary, n = Inf)

# Summarize exclusions with 95% confidence intervals that exclude zero
loo_robustness_summary <- loo_global$leave_one_out %>%
  summarise(
    n_Articles_removed = n(),
    n_CI_excludes_zero = sum(CI_low > 0 | CI_high < 0),
    pct_CI_excludes_zero = 100 * n_CI_excludes_zero / n_Articles_removed,
    n_Differentiation = sum(CI_low > 0),
    pct_Differentiation = 100 * n_Differentiation / n_Articles_removed,
    n_Homogenization = sum(CI_high < 0),
    pct_Homogenization = 100 * n_Homogenization / n_Articles_removed,
    n_CI_Overlaps_Zero = sum(CI_low <= 0 & CI_high >= 0),
    pct_CI_Overlaps_Zero = 100 * n_CI_Overlaps_Zero / n_Articles_removed,
    n_Direction_Reversed = sum(sign(Mean_lnRR) != sign(Full_Mean_lnRR)),
    Min_Mean_lnRR = min(Mean_lnRR),
    Max_Mean_lnRR = max(Mean_lnRR),
    Max_Abs_Delta_lnRR = max(Abs_Delta_Mean_lnRR),
    Max_Abs_Change_pct = max(abs(Change_pct), na.rm = TRUE)
  )

print(loo_robustness_summary, width = Inf)

# Articles with the largest influence on the mean (including percentage change)
loo_top5 <- loo_global$leave_one_out %>%
  arrange(desc(Abs_Delta_Mean_lnRR)) %>%
  select(
    Removed_Article,
    Mean_lnRR,
    CI_low,
    CI_high,
    Delta_Mean_lnRR,
    Change_pct,
    Removed_n_Study_cases,
    Removed_n_lnRR,
    Inference
  ) %>%
  slice_head(n = 5)

print(loo_top5, n = Inf, width = Inf)

## END ##

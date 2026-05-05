library(readxl)
library(dplyr)
library(tidyr)
library(lmerTest)
library(emmeans)
library(effectsize)
library(BayesFactor)
library(rstudioapi)

# Paths
script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
result_dir <- file.path(script_dir, "..", "Experiment_1_data", "results_e1")

input_files <- list(
  Accuracy = "raw_peak_fre_acc_long_e1.xlsx",
  RT = "raw_peak_fre_RT_long_e1.xlsx"
)

options(contrasts = c("contr.sum", "contr.poly"))

# Run analyses
for (measure_name in names(input_files)) {
  data <- read_excel(file.path(result_dir, input_files[[measure_name]])) %>%
    mutate(
      sub_id = factor(sub_id),
      hemi = factor(hemi, levels = c("L", "R")),
      hand = factor(hand, levels = c("L", "R")),
      difficulty = factor(ifelse(hemi == hand, "Easy", "Difficult"), levels = c("Easy", "Difficult"))
    )
  
  model_2x2 <- lmer(peak_raw ~ hemi * hand + (1 | sub_id), data = data)
  model_difficulty <- lmer(peak_raw ~ difficulty + (1 | sub_id), data = data)
  model_list <- list("2 x 2 LMM" = model_2x2, "Easy-vs-Difficult LMM" = model_difficulty)
  
  print(measure_name)
  
  for (model_name in names(model_list)) {
    model <- model_list[[model_name]]
    print(model_name)
    print(summary(model))
    
    model_anova <- as.data.frame(anova(model, type = 3))
    print(model_anova)
    
    model_anova_for_eta <- model_anova
    model_anova_for_eta$Effect <- rownames(model_anova_for_eta)
    rownames(model_anova_for_eta) <- NULL
    model_anova_for_eta <- model_anova_for_eta %>% filter(Effect != "(Intercept)")
    
    eta_table <- effectsize::F_to_eta2(
      f = model_anova_for_eta$`F value`,
      df = model_anova_for_eta$NumDF,
      df_error = model_anova_for_eta$DenDF,
      ci = .95,
      alternative = "two.sided"
    )
    
    eta_print <- bind_cols(model_anova_for_eta["Effect"], eta_table)
    print(eta_print)
    
    if (model_name == "Easy-vs-Difficult LMM") print(emmeans(model, pairwise ~ difficulty))
  }
  
  # Bayesian analyses for the 2 x 2 effect and Easy-Difficult comparison
  bf_2x2 <- anovaBF(peak_raw ~ hemi * hand + sub_id, data = data, whichRandom = "sub_id")
  print(paste(measure_name, "Bayesian repeated-measures ANOVA: hemi x hand"))
  print(bf_2x2)
  
  bf_2x2_df <- as.data.frame(bf_2x2)
  bf_2x2_df$Model <- rownames(bf_2x2_df)
  rownames(bf_2x2_df) <- NULL
  full_idx <- grep("hemi:hand|hand:hemi", bf_2x2_df$Model)
  additive_idx <- which(grepl("hemi", bf_2x2_df$Model) & grepl("hand", bf_2x2_df$Model) & !grepl("hemi:hand|hand:hemi", bf_2x2_df$Model))
  bf_interaction_value <- bf_2x2_df$bf[full_idx[1]] / bf_2x2_df$bf[additive_idx[1]]
  bf_interaction_print <- tibble(
    Comparison = "hemi x hand interaction",
    BF10 = bf_interaction_value,
    BF01 = 1 / bf_interaction_value
  )
  print(bf_interaction_print)
  
  wide_data <- data %>%
    group_by(sub_id, difficulty) %>%
    summarise(peak = mean(peak_raw, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = difficulty, values_from = peak) %>%
    filter(!is.na(Easy), !is.na(Difficult))
  
  bf_difficulty <- ttestBF(x = wide_data$Easy, y = wide_data$Difficult, paired = TRUE)
  print(paste(measure_name, "Bayesian paired t-test: Easy vs Difficult"))
  print(bf_difficulty)
  bf_difficulty_value <- as.data.frame(bf_difficulty)$bf[1]
  bf_difficulty_print <- tibble(
    Comparison = "Easy - Difficult",
    BF10 = bf_difficulty_value,
    BF01 = 1 / bf_difficulty_value
  )
  print(bf_difficulty_print)
  
  diff_values <- wide_data$Easy - wide_data$Difficult
  n_sub <- length(diff_values)
  df <- n_sub - 1
  t_res <- t.test(wide_data$Easy, wide_data$Difficult, paired = TRUE)
  dz <- mean(diff_values) / sd(diff_values)
  dz_se <- sqrt((1 / n_sub) + (dz^2 / (2 * df)))
  dz_ci <- dz + c(-1, 1) * qt(.975, df) * dz_se
  
  dz_print <- tibble(
    Comparison = "Easy - Difficult",
    n = n_sub,
    t = unname(t_res$statistic),
    df = df,
    p = t_res$p.value,
    cohens_dz = dz,
    dz_ci_low = dz_ci[1],
    dz_ci_high = dz_ci[2]
  )
  print(dz_print)
}

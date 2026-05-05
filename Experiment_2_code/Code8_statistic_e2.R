library(readxl)
library(readr)
library(dplyr)
library(tidyr)
library(lmerTest)
library(emmeans)
library(effectsize)
library(glmmTMB)
library(BayesFactor)
library(rstudioapi)

# Paths
script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
result_dir <- file.path(script_dir, "..", "Experiment_2_data", "beh_data", "results_e2")

cond_long <- c("same-sym", "same-side-dif-sym", "dif-sides")
cond_map <- c("same_symbols" = "same-sym", "same_side_diff_symbols" = "same-side-dif-sym", "different_sides" = "dif-sides")
options(contrasts = c("contr.sum", "contr.poly"))

# Raw peak LMMs, Bayes factors, and peak-prediction GLMMs
raw_peak_files <- list(
  Accuracy = list(file = "raw_peak_fre_acc_long_e2.xlsx", outcome = "acc_mean"),
  RT = list(file = "raw_peak_fre_RT_long_e2.xlsx", outcome = "RT_mean")
)

for (measure_name in names(raw_peak_files)) {
  info <- raw_peak_files[[measure_name]]
  dat <- read_xlsx(file.path(result_dir, info$file), sheet = "raw_peak_long") %>%
    mutate(subject = factor(subject), sub_id = factor(sub_id), condition = factor(condition, levels = cond_long))
  
  print(paste(measure_name, "raw peak: condition LMM"))
  model_peak <- lmer(peak_raw ~ condition + (1 | subject), data = dat, REML = FALSE)
  print(summary(model_peak))
  anova_peak <- anova(model_peak, type = 3)
  print(anova_peak)
  emm_peak <- emmeans(model_peak, ~ condition)
  print(emm_peak)
  print(pairs(emm_peak, adjust = "tukey"))
  
  anova_df <- as.data.frame(anova_peak)
  anova_df$Effect <- rownames(anova_df)
  rownames(anova_df) <- NULL
  anova_df <- anova_df %>% filter(Effect != "(Intercept)")
  eta_df <- effectsize::F_to_eta2(anova_df$`F value`, anova_df$NumDF, anova_df$DenDF, ci = .95, alternative = "two.sided")
  eta_out <- bind_cols(anova_df, eta_df) %>% mutate(Analysis = "Raw peak condition LMM", Measure = measure_name, .before = 1)
  print(eta_out)
  
  print(paste(measure_name, "Bayesian repeated-measures ANOVA: condition effect"))
  bf_condition <- anovaBF(peak_raw ~ condition + subject, data = dat, whichRandom = "subject")
  print(bf_condition)
  bf_condition_value <- as.data.frame(bf_condition)$bf[1]
  print(tibble(Comparison = "condition effect", BF10 = bf_condition_value, BF01 = 1 / bf_condition_value))
  
  wide_bf <- dat %>% select(subject, condition, peak_raw) %>% pivot_wider(names_from = condition, values_from = peak_raw)
  for (i in 1:(length(cond_long) - 1)) {
    for (j in (i + 1):length(cond_long)) {
      cond_a <- cond_long[i]
      cond_b <- cond_long[j]
      bf_pair <- ttestBF(x = wide_bf[[cond_a]], y = wide_bf[[cond_b]], paired = TRUE)
      bf_pair_value <- as.data.frame(bf_pair)$bf[1]
      print(paste(measure_name, "Bayesian paired t-test:", cond_a, "vs", cond_b))
      print(bf_pair)
      print(tibble(Comparison = paste(cond_a, "-", cond_b), BF10 = bf_pair_value, BF01 = 1 / bf_pair_value))
    }
  }
  
  print(paste(measure_name, "GLMM: performance predicted by peak"))
  dat_glmm <- dat %>% mutate(beta_outcome = .data[[info$outcome]])
  model_glmm <- glmmTMB(beta_outcome ~ peak_raw + (1 + peak_raw | sub_id), family = beta_family(link = "logit"), data = dat_glmm)
  print(summary(model_glmm))
  
  coef_glmm <- as.data.frame(summary(model_glmm)$coefficients$cond)
  coef_glmm$Term <- rownames(coef_glmm)
  rownames(coef_glmm) <- NULL
  coef_glmm <- coef_glmm %>% rename(beta = Estimate, SE = `Std. Error`, z = `z value`, p_value = `Pr(>|z|)`)
  
  ci_glmm <- suppressMessages(confint(model_glmm, parm = "beta_", method = "wald"))
  ci_glmm <- as.data.frame(ci_glmm)
  ci_glmm$Term <- rownames(ci_glmm)
  rownames(ci_glmm) <- NULL
  ci_glmm <- ci_glmm %>% transmute(Term, CI_low = `2.5 %`, CI_high = `97.5 %`)
  print(left_join(coef_glmm, ci_glmm, by = "Term"))
}

# Subgroup LMMs for peak, accuracy, and RT
subgroup_file <- file.path(result_dir, "merged_peak_acc_rt_long_e2.csv")
subgroup_dat <- read_csv(subgroup_file, show_col_types = FALSE) %>%
  mutate(subject = factor(subject), subgroup = factor(subgroup, levels = c("low", "high")), condition = factor(condition, levels = cond_long))

subgroup_measures <- list("Raw peak" = "peak_raw", Accuracy = "acc_mean", RT = "RT_mean")

for (measure_name in names(subgroup_measures)) {
  dv <- subgroup_measures[[measure_name]]
  dat <- subgroup_dat %>% filter(!is.na(.data[[dv]]))
  
  print(paste("Subgroup LMM:", measure_name))
  model <- lmer(as.formula(paste0(dv, " ~ subgroup * condition + (1 | subject)")), data = dat, REML = FALSE)
  print(summary(model))
  anova_model <- anova(model, type = 3)
  print(anova_model)
  emm_model <- emmeans(model, ~ subgroup * condition)
  print(emm_model)
  print(pairs(emmeans(model, ~ condition | subgroup), adjust = "bonferroni"))
  
  anova_df <- as.data.frame(anova_model)
  anova_df$Effect <- rownames(anova_df)
  rownames(anova_df) <- NULL
  anova_df <- anova_df %>% filter(Effect != "(Intercept)")
  eta_df <- effectsize::F_to_eta2(anova_df$`F value`, anova_df$NumDF, anova_df$DenDF, ci = .95, alternative = "two.sided")
  eta_out <- bind_cols(anova_df, eta_df) %>% mutate(Analysis = "Subgroup LMM", Measure = measure_name, .before = 1)
  print(eta_out)
  
  print(paste("Welch subgroup tests within condition:", measure_name))
  welch_out <- dat %>%
    group_by(condition) %>%
    group_modify(~{
      tt <- t.test(as.formula(paste0(dv, " ~ subgroup")), data = .x)
      dd <- effectsize::cohens_d(as.formula(paste0(dv, " ~ subgroup")), data = .x, pooled_sd = FALSE, ci = .95)
      tibble(
        Analysis = "Welch subgroup test within condition",
        Measure = measure_name,
        Comparison = "low - high",
        t = unname(tt$statistic),
        df = unname(tt$parameter),
        p = tt$p.value,
        cohens_d = dd$Cohens_d[1],
        d_ci_low = dd$CI_low[1],
        d_ci_high = dd$CI_high[1]
      )
    }) %>%
    ungroup()
  print(welch_out)
}

# DDM subgroup LMMs
ddm_file <- file.path(result_dir, "ez_ddm_for_lmm_e2.csv")
ddm_dat <- read_csv(ddm_file, show_col_types = FALSE) %>%
  mutate(subject = factor(subject), subgroup = factor(subgroup, levels = c("low", "high")), condition = recode(condition, !!!cond_map), condition = factor(condition, levels = cond_long))

ddm_measures <- list("Boundary separation" = "a", "Drift rate" = "v", "Non-decision time" = "t")

for (measure_name in names(ddm_measures)) {
  dv <- ddm_measures[[measure_name]]
  dat <- ddm_dat %>% filter(!is.na(.data[[dv]]))
  
  print(paste("DDM subgroup LMM:", measure_name))
  model <- lmer(as.formula(paste0(dv, " ~ subgroup * condition + (1 | subject)")), data = dat, REML = FALSE)
  print(summary(model))
  anova_model <- anova(model, type = 3)
  print(anova_model)
  emm_model <- emmeans(model, ~ subgroup * condition)
  print(emm_model)
  print(pairs(emmeans(model, ~ condition | subgroup), adjust = "bonferroni"))
  
  anova_df <- as.data.frame(anova_model)
  anova_df$Effect <- rownames(anova_df)
  rownames(anova_df) <- NULL
  anova_df <- anova_df %>% filter(Effect != "(Intercept)")
  eta_df <- effectsize::F_to_eta2(anova_df$`F value`, anova_df$NumDF, anova_df$DenDF, ci = .95, alternative = "two.sided")
  eta_out <- bind_cols(anova_df, eta_df) %>% mutate(Analysis = "DDM subgroup LMM", Measure = measure_name, .before = 1)
  print(eta_out)
  
  print(paste("Welch subgroup tests within condition:", measure_name))
  welch_out <- dat %>%
    group_by(condition) %>%
    group_modify(~{
      tt <- t.test(as.formula(paste0(dv, " ~ subgroup")), data = .x)
      dd <- effectsize::cohens_d(as.formula(paste0(dv, " ~ subgroup")), data = .x, pooled_sd = FALSE, ci = .95)
      tibble(
        Analysis = "Welch subgroup test within condition",
        Measure = measure_name,
        Comparison = "low - high",
        t = unname(tt$statistic),
        df = unname(tt$parameter),
        p = tt$p.value,
        cohens_d = dd$Cohens_d[1],
        d_ci_low = dd$CI_low[1],
        d_ci_high = dd$CI_high[1]
      )
    }) %>%
    ungroup()
  print(welch_out)
}
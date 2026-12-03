# =============================================================================
# Factors associated with drug shortage DURATION in Canada, 2021-2025
#
# Data   : Drug Shortages Canada export WITH full dates (YYYY-MM-DD)
# Unit   : one shortage report with onset 2021-01-01 to 2025-12-31
# Outcome: duration_days = actual end date - actual start date
#
# Main analysis (per project proposal)
#   - Descriptive: frequency and median duration by reason, year, class, company
#   - Multiple linear regression of log(duration + 1) on ATC class, reason,
#     company and year of onset (dummy-coded); product-clustered SEs
#   - Chronological validation: develop on 2021-2024 onsets, test on 2025
#     (R2, adjusted R2, MAE, RMSE)
# Supplementary analysis
#   - Survival analysis of time to resolution: Kaplan-Meier curves and a Cox
#     proportional-hazards model with the same predictors
#
# Outputs (./figures):
#   figD1_duration_descriptive.png - distribution + duration by year of onset
#   figD2a-d_duration_*.png        - duration ratios from the linear model, one
#                                    figure each for class, reason, company, year
#   figD3_duration_validation.png  - 2025 hold-out: observed vs predicted, errors
#   figS2_km_curves.png            - Kaplan-Meier time to resolution
#   figS3_cox_hr.png               - Cox hazard ratios for resolution
#   tableD1_descriptive.csv        - frequency & duration by class / company
#   duration_summary.txt           - all model statistics
# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
pkgs <- c("readr", "dplyr", "tidyr", "stringr", "forcats", "ggplot2",
          "patchwork", "sandwich", "survival")
new <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new)
suppressMessages(invisible(lapply(pkgs, library, character.only = TRUE)))

# ---- 1. Settings -------------------------------------------------------------
csv_path <- "shortage_report_export_withdate.csv"
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) csv_path <- args[1]

onset_from    <- as.Date("2021-01-01")
onset_to      <- as.Date("2025-12-31")
dev_years     <- 2021:2024   # model development
test_years    <- 2025        # chronological test set
min_class_n   <- 100         # ATC classes with < 100 reports -> "Other classes"
min_company_n <- 150         # companies with < 150 reports -> "Other companies"
dir.create("figures", showWarnings = FALSE)

# Colours taken from the presentation slides
col_title <- "#0B4F5C"; col_main <- "#0D8C86"; col_alt <- "#0B4F5C"
col_warm  <- "#D98E32"; col_text <- "#1F2933"; col_ref <- "#A5AAAB"
col_grid  <- "#D9EEEC"; col_bg   <- "#F4F8F8"
pal6      <- c("#0D8C86", "#0B4F5C", "#D98E32", "#6C8EBF", "#B5546B", "#8A9A3B")
pal_years <- colorRampPalette(c("#9ED8D2", "#0B4F5C"))(5)

theme_set(theme_minimal(base_size = 12) +
            theme(text = element_text(colour = col_text),
                  axis.text = element_text(colour = col_text),
                  panel.grid.major = element_line(colour = col_grid),
                  panel.grid.minor = element_blank(),
                  plot.background = element_rect(fill = col_bg, colour = NA),
                  plot.title = element_text(face = "bold", colour = col_title),
                  plot.title.position = "plot"))
annot_theme <- theme(plot.title = element_text(face = "bold", colour = col_title),
                     plot.background = element_rect(fill = col_bg, colour = NA))

# ---- 2. Read & clean ---------------------------------------------------------
raw <- read_csv(csv_path, show_col_types = FALSE,
                col_types = cols(.default = col_character()))
names(raw) <- c("brand", "company", "ingredient", "atc", "start", "end", "reason")

d0 <- raw %>%
  filter(!is.na(brand), !is.na(start)) %>%            # ~half the rows are blank
  mutate(
    across(c(brand, company, atc), ~ str_squish(toupper(.x))),
    start_date = as.Date(start), end_date = as.Date(end),
    duration_days = as.numeric(end_date - start_date),
    onset_year = as.integer(format(start_date, "%Y")),
    product = paste(brand, company, sep = " | ")
  ) %>%
  filter(start_date >= onset_from, start_date <= onset_to)

if (all(is.na(d0$start_date)))
  stop("Start dates could not be parsed: this analysis needs the export with full dates.")

data_cutoff <- max(c(d0$start_date, d0$end_date), na.rm = TRUE)
n_screen <- c(onset_2021_2025 = nrow(d0),
              missing_end     = sum(is.na(d0$end_date)),
              negative        = sum(d0$duration_days < 0, na.rm = TRUE),
              zero_day        = sum(d0$duration_days == 0, na.rm = TRUE),
              companies       = n_distinct(d0$company),
              atc_classes     = n_distinct(na.omit(d0$atc)),
              atc_missing     = sum(is.na(d0$atc)),
              reason_missing  = sum(is.na(d0$reason)),
              # identical on all 7 columns: mostly different strengths (DINs) of the
              # same brand, which the export does not distinguish -> kept, SEs
              # clustered by product; removed in a sensitivity analysis below
              exact_duplicates = sum(duplicated(d0[, c("brand", "company", "ingredient",
                                                       "atc", "start", "end", "reason")])))

d <- d0 %>%
  filter(!is.na(duration_days), duration_days >= 0) %>%   # exclude negative durations
  mutate(
    log_dur = log1p(duration_days),                       # log(days + 1): keeps 0-day reports
    reason_grp = case_when(
      str_detect(reason, "manufacture")          ~ "Manufacturing disruption",
      str_detect(reason, "Demand")               ~ "Demand increase",
      str_detect(reason, "shipping")             ~ "Shipping delay",
      str_detect(reason, "good manufacturing")   ~ "GMP compliance",
      str_detect(reason, "ingredient|component") ~ "Ingredient shortage",
      TRUE                                       ~ "Other"),
    reason_grp = relevel(factor(reason_grp), ref = "Manufacturing disruption"),
    atc_class = case_when(
      is.na(atc) ~ "ATC missing",
      TRUE       ~ str_to_sentence(atc) %>%
        str_replace_all(c("\\bii\\b" = "II", "^Ace " = "ACE ",
                          "^I\\.v\\." = "IV", "\\(gerd\\)" = "(GERD)"))),
    atc_class   = fct_lump_min(atc_class, min_class_n, other_level = "Other classes"),
    atc_class   = relevel(atc_class, ref = "Other classes"),
    company_grp = fct_lump_min(str_to_title(company), min_company_n,
                               other_level = "Other companies"),
    company_grp = relevel(company_grp, ref = "Other companies"),
    year_f = factor(onset_year)
  )

cat("Reports analysed:", nrow(d), "| median duration:", median(d$duration_days),
    "days | data cut-off:", format(data_cutoff), "\n")

# ---- 3. Descriptive analysis -------------------------------------------------
describe_by <- function(var) {
  d %>% group_by(level = .data[[var]]) %>%
    summarise(reports = n(), products = n_distinct(product),
              median_days = median(duration_days),
              q1 = quantile(duration_days, .25), q3 = quantile(duration_days, .75),
              .groups = "drop") %>%
    mutate(variable = var, level = as.character(level))
}
desc_tab <- bind_rows(lapply(c("reason_grp", "year_f", "atc_class", "company_grp"), describe_by))
write_csv(desc_tab %>% arrange(variable, desc(reports)), "figures/tableD1_descriptive.csv")

figD1a <- ggplot(d, aes(duration_days + 1)) +
  geom_histogram(bins = 45, fill = col_main, colour = col_bg) +
  geom_vline(xintercept = median(d$duration_days) + 1, linetype = "dashed", colour = col_title) +
  annotate("text", x = median(d$duration_days) + 1, y = Inf, vjust = 1.5, hjust = -0.1,
           label = sprintf("Median %d days", round(median(d$duration_days))),
           colour = col_title, size = 3.5) +
  scale_x_log10(breaks = c(1, 8, 31, 91, 366, 1001), labels = c("0", "1 wk", "1 mo", "3 mo", "1 yr", "~3 yr")) +
  labs(title = "A. Distribution (log scale)", x = "Shortage duration", y = "Reports")

box_panel <- function(var, title) {
  ggplot(d, aes(x = duration_days + 1, y = fct_reorder(.data[[var]], duration_days, median))) +
    geom_boxplot(fill = col_grid, colour = col_alt, outlier.shape = NA, width = .6) +
    stat_summary(fun = median, geom = "point", colour = col_main, size = 2) +
    scale_x_log10(breaks = c(1, 8, 31, 91, 366, 1001), labels = c("0", "1 wk", "1 mo", "3 mo", "1 yr", "~3 yr")) +
    labs(title = title, x = "Duration (box = IQR, whiskers = 1.5 IQR)", y = NULL)
}
# Duration by reported reason is shown in Part 1 (Figure 3), so it is not
# repeated here; this figure covers the overall distribution and year of onset.
figD1 <- (figD1a / box_panel("year_f", "B. By year of onset")) +
  plot_layout(heights = c(1.1, 1)) +
  plot_annotation(title = "Figure D1. Duration of reported drug shortages, 2021-2025",
                  subtitle = sprintf("n = %s reports; %d reports with end date before start date excluded",
                                     format(nrow(d), big.mark = ","), n_screen["negative"]),
                  theme = annot_theme)
ggsave("figures/figD1_duration_descriptive.png", figD1, width = 10, height = 8.5, dpi = 300, bg = col_bg)

# ---- 4. Multiple linear regression (full 2021-2025 data) ---------------------
f_lm <- log_dur ~ atc_class + reason_grp + company_grp + year_f
m_lm <- lm(f_lm, data = d)
m_lm_noclass <- update(m_lm, . ~ . - atc_class)
f_class_test <- anova(m_lm_noclass, m_lm)            # partial F-test for ATC class

# Sensitivity: drop exact duplicate records (one row per brand/company/dates/reason)
d_dedup <- d %>% distinct(brand, company, ingredient, atc, start, end, reason, .keep_all = TRUE)
m_lm_dedup <- lm(f_lm, data = d_dedup)
f_class_dedup <- anova(update(m_lm_dedup, . ~ . - atc_class), m_lm_dedup)
V_lm <- sandwich::vcovCL(m_lm, cluster = d$product)

lm_tab <- tibble(term = names(coef(m_lm)), est = coef(m_lm), se = sqrt(diag(V_lm))) %>%
  filter(term != "(Intercept)") %>%
  mutate(ratio = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
         sig = lo > 1 | hi < 1,
         group = case_when(str_starts(term, "atc_class")   ~ "Therapeutic class (vs. other classes)",
                           str_starts(term, "company_grp") ~ "Company (vs. other companies)",
                           str_starts(term, "reason_grp")  ~ "Reason (vs. manufacturing disruption)",
                           TRUE                            ~ "Year of onset (vs. 2021)"),
         label = str_remove(term, "^(atc_class|company_grp|reason_grp|year_f)"))

fmt_p <- function(p) ifelse(p < 1e-4, "p < 0.0001", sprintf("p = %.2g", p))
forest <- function(tab, xlab, title, subtitle) {
  tab %>% group_by(group) %>% mutate(label = fct_reorder(label, ratio)) %>% ungroup() %>%
    ggplot(aes(ratio, label, colour = sig)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = col_ref) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) +
    geom_point(size = 2) +
    scale_x_log10() +
    scale_colour_manual(values = c(`TRUE` = col_main, `FALSE` = col_ref),
                        labels = c(`TRUE` = "95% CI excludes 1", `FALSE` = "95% CI includes 1"),
                        name = NULL) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    labs(title = title, subtitle = subtitle, x = xlab, y = NULL) +
    theme(legend.position = "bottom",
          strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"),
          plot.subtitle = element_text(size = 9))
}
s_lm <- summary(m_lm)
# One figure per predictor group instead of one tall figure
d2_specs <- list(
  list(group = "Therapeutic class (vs. other classes)", file = "figD2a_duration_class",
       title = "Figure D2a. Therapeutic class and shortage duration",
       ref = "Reference: other (pooled small) classes",
       extra = sprintf("F-test for class: F(%d, %d) = %.2f, %s", f_class_test$Df[2],
                       f_class_test$Res.Df[2], f_class_test$F[2], fmt_p(f_class_test$`Pr(>F)`[2]))),
  list(group = "Reason (vs. manufacturing disruption)", file = "figD2b_duration_reason",
       title = "Figure D2b. Reported reason and shortage duration",
       ref = "Reference: manufacturing disruption", extra = NULL),
  list(group = "Company (vs. other companies)", file = "figD2c_duration_company",
       title = "Figure D2c. Pharmaceutical company and shortage duration",
       ref = "Reference: other (smaller) companies", extra = NULL),
  list(group = "Year of onset (vs. 2021)", file = "figD2d_duration_year",
       title = "Figure D2d. Year of onset and shortage duration",
       ref = "Reference: 2021", extra = NULL)
)
for (sp in d2_specs) {
  tab_g <- filter(lm_tab, group == sp$group)
  fig <- forest(tab_g,
    xlab = "Duration ratio = exp(beta) (log scale, 95% CI); > 1 = longer shortage",
    title = sp$title,
    subtitle = str_wrap(paste0(sp$ref, ". Adjusted for the other predictors in log(days + 1) ~ class + reason + company + year",
                      sprintf(" (n = %s; R2 = %.3f, adj. R2 = %.3f). ", format(nrow(d), big.mark = ","),
                              s_lm$r.squared, s_lm$adj.r.squared),
                      if (!is.null(sp$extra)) paste0(sp$extra, ". ") else "",
                      "Product-clustered 95% CIs."), width = 150)) +
    geom_text(aes(x = hi, label = sprintf("%.2f", ratio)), hjust = -0.25, size = 3, show.legend = FALSE) +
    scale_x_log10(expand = expansion(mult = c(0.05, 0.12))) +
    theme(strip.text.y = element_blank(),
          plot.subtitle = element_text(size = 9, lineheight = 1.1))
  ggsave(sprintf("figures/%s.png", sp$file), fig, width = 10,
         height = 2.5 + 0.32 * nrow(tab_g), dpi = 300, bg = col_bg)
}

# ---- 5. Chronological validation: develop 2021-2024, test 2025 ---------------
dev  <- filter(d, onset_year %in% dev_years)
test <- filter(d, onset_year %in% test_years)

# Year dummies cannot be used for an unseen year, so validation models omit year.
val_models <- list("Baseline (development mean)" = log_dur ~ 1,
                   "Class only"                  = log_dur ~ atc_class,
                   "Reason + company"            = log_dur ~ reason_grp + company_grp,
                   "Class + reason + company"    = log_dur ~ atc_class + reason_grp + company_grp)
val_cols <- setNames(c(col_ref, col_warm, col_alt, col_main), names(val_models))

val <- lapply(names(val_models), function(k) {
  m <- lm(val_models[[k]], data = dev)
  p_log  <- predict(m, newdata = test)
  p_days <- expm1(p_log)                           # back-transform: predicted median duration
  y_log <- test$log_dur; y_days <- test$duration_days
  sm <- summary(m)
  list(pred = tibble(model = k, pred_log = p_log, obs_log = y_log),
       metrics = tibble(model = k,
                        dev_R2 = sm$r.squared, dev_adjR2 = sm$adj.r.squared,
                        test_R2 = 1 - sum((y_log - p_log)^2) / sum((y_log - mean(dev$log_dur))^2),
                        MAE_log = mean(abs(y_log - p_log)), RMSE_log = sqrt(mean((y_log - p_log)^2)),
                        MAE_days = mean(abs(y_days - p_days)), RMSE_days = sqrt(mean((y_days - p_days)^2)),
                        MedAE_days = median(abs(y_days - p_days))))
})
val_metrics <- bind_rows(lapply(val, `[[`, "metrics"))
val_pred    <- bind_rows(lapply(val, `[[`, "pred"))

full_k <- "Class + reason + company"
figD3a <- val_pred %>% filter(model == full_k) %>%
  ggplot(aes(expm1(pred_log) + 1, expm1(obs_log) + 1)) +
  geom_point(alpha = .25, colour = col_main, size = 1.2) +
  geom_abline(linetype = "dashed", colour = col_ref) +
  scale_x_log10(breaks = c(8, 31, 91, 366), labels = c("1 wk", "1 mo", "3 mo", "1 yr")) +
  scale_y_log10(breaks = c(1, 8, 31, 91, 366, 1001), labels = c("0", "1 wk", "1 mo", "3 mo", "1 yr", "~3 yr")) +
  labs(title = "A. Observed vs predicted (full model)",
       x = "Predicted duration", y = "Observed duration")

figD3b <- val_metrics %>%
  select(model, `Test R2` = test_R2, `MAE (days)` = MAE_days, `RMSE (days)` = RMSE_days) %>%
  pivot_longer(-model, names_to = "metric") %>%
  mutate(model = factor(model, names(val_models)),
         metric = factor(metric, c("Test R2", "MAE (days)", "RMSE (days)"))) %>%
  ggplot(aes(value, fct_rev(model), fill = model)) +
  geom_col(width = .65, show.legend = FALSE) +
  geom_text(aes(label = ifelse(metric == "Test R2", sprintf("%.3f", value), sprintf("%.0f", value))),
            hjust = -0.1, size = 3.2, colour = col_text) +
  scale_fill_manual(values = val_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, .3))) +
  facet_wrap(~ metric, scales = "free_x") +
  labs(title = "B. Performance on 2025 onsets", x = NULL, y = NULL)

figD3 <- (figD3a | figD3b) + plot_layout(widths = c(1, 1.6)) +
  plot_annotation(
    title = "Figure D3. Chronological validation: developed on 2021-2024, tested on 2025",
    subtitle = sprintf("Development n = %s, test n = %s. Test R2 uses the development mean as baseline; days back-transformed as exp(prediction) - 1.",
                       format(nrow(dev), big.mark = ","), format(nrow(test), big.mark = ",")),
    theme = annot_theme)
ggsave("figures/figD3_duration_validation.png", figD3, width = 14, height = 6.5, dpi = 300, bg = col_bg)

# ---- 6. Supplementary: survival analysis -------------------------------------
# Time to resolution. Every report in this export has an end date (only
# resolved shortages are included), so all observations are events; the
# survival view adds Kaplan-Meier curves and a model that does not assume
# log-normal errors. Zero-day shortages are set to 0.5 days.
d <- d %>% mutate(surv_time = pmax(duration_days, 0.5), event = 1L)

km_df <- function(var) {
  fit <- survfit(as.formula(paste("Surv(surv_time, event) ~", var)), data = d)
  s <- summary(fit, times = c(0, seq(1, 730, by = 3)), extend = TRUE)
  tibble(time = s$time, surv = s$surv, lo = s$lower, hi = s$upper,
         group = str_remove(as.character(s$strata), paste0(var, "=")))
}
km_med <- function(var) {
  fit <- survfit(as.formula(paste("Surv(surv_time, event) ~", var)), data = d)
  tibble(group = str_remove(names(fit$strata), paste0(var, "=")),
         median = summary(fit)$table[, "median"])
}
km_plot <- function(var, pal, title) {
  med <- km_med(var)
  df  <- km_df(var) %>% left_join(med, by = "group") %>%
    mutate(group = sprintf("%s (median %d d)", group, round(median)))
  ggplot(df, aes(time, 1 - surv, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = 1 - hi, ymax = 1 - lo), alpha = .12, colour = NA) +
    geom_step(linewidth = .8) +
    scale_colour_manual(values = pal, name = NULL) +
    scale_fill_manual(values = pal, name = NULL) +
    scale_x_continuous(breaks = c(0, 90, 180, 365, 545, 730)) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = title, x = "Days since shortage onset", y = "Cumulative % resolved") +
    theme(legend.position = "right")
}
figS2 <- (km_plot("reason_grp", pal6, "A. By reported reason") /
            km_plot("year_f", pal_years, "B. By year of onset")) +
  plot_annotation(title = "Figure S2. Kaplan-Meier time to shortage resolution",
                  subtitle = "Shaded bands = 95% CI; log-rank tests in duration_summary.txt",
                  theme = annot_theme)
ggsave("figures/figS2_km_curves.png", figS2, width = 11, height = 9, dpi = 300, bg = col_bg)

logrank_reason <- survdiff(Surv(surv_time, event) ~ reason_grp, data = d)
logrank_year   <- survdiff(Surv(surv_time, event) ~ year_f, data = d)

# Cox model: HR > 1 = faster resolution (SHORTER shortage); robust SEs by product
m_cox <- coxph(Surv(surv_time, event) ~ atc_class + reason_grp + company_grp + year_f,
               data = d, cluster = product)
m_cox_noclass <- coxph(Surv(surv_time, event) ~ reason_grp + company_grp + year_f, data = d)
m_cox_naive   <- coxph(Surv(surv_time, event) ~ atc_class + reason_grp + company_grp + year_f, data = d)
lrt_cox <- anova(m_cox_noclass, m_cox_naive)          # LR test for class (model-based)
ph_test <- cox.zph(m_cox)                              # proportional-hazards check

cox_tab <- tibble(term = names(coef(m_cox)), est = coef(m_cox), se = sqrt(diag(vcov(m_cox)))) %>%
  mutate(ratio = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
         sig = lo > 1 | hi < 1,
         group = case_when(str_starts(term, "atc_class")   ~ "Therapeutic class (vs. other classes)",
                           str_starts(term, "company_grp") ~ "Company (vs. other companies)",
                           str_starts(term, "reason_grp")  ~ "Reason (vs. manufacturing disruption)",
                           TRUE                            ~ "Year of onset (vs. 2021)"),
         label = str_remove(term, "^(atc_class|company_grp|reason_grp|year_f)"))

# Out-of-sample concordance on 2025 onsets (develop 2021-2024, no year term)
cox_dev <- coxph(Surv(surv_time, event) ~ atc_class + reason_grp + company_grp, data = filter(d, onset_year %in% dev_years))
test_s  <- filter(d, onset_year %in% test_years)
cindex_test <- concordance(Surv(surv_time, event) ~ predict(cox_dev, newdata = test_s),
                           data = test_s, reverse = TRUE)

figS3 <- forest(cox_tab,
  xlab = "Hazard ratio for resolution (log scale, 95% CI); > 1 = resolved faster (shorter)",
  title = "Figure S3. Cox model: factors associated with time to resolution",
  subtitle = sprintf("Same predictors as Figure D2; product-clustered 95%% CIs. LR test for class: chi-square(%d) = %.1f, %s. Global PH test %s. Test-set (2025) C-index = %.3f",
                     lrt_cox$Df[2], lrt_cox$Chisq[2], fmt_p(lrt_cox$`Pr(>|Chi|)`[2]),
                     fmt_p(ph_test$table["GLOBAL", "p"]), cindex_test$concordance))
ggsave("figures/figS3_cox_hr.png", figS3, width = 10, height = 14, dpi = 300, bg = col_bg)

# ---- 7. Summary --------------------------------------------------------------
sink("figures/duration_summary.txt")
cat("Data cut-off (latest date in export):", format(data_cutoff), "\n")
cat("\nScreening (onsets 2021-2025):\n"); print(n_screen)
cat("Reports analysed:", nrow(d), " | products:", n_distinct(d$product), "\n")
cat("\nDuration (days):\n"); print(summary(d$duration_days))
cat("\nDescriptive by reason and year:\n")
print(desc_tab %>% filter(variable %in% c("reason_grp", "year_f")), n = Inf)
cat("\n=== Multiple linear regression: log(days + 1) ===\n")
cat(sprintf("R2 = %.3f, adjusted R2 = %.3f, residual SE = %.3f\n",
            s_lm$r.squared, s_lm$adj.r.squared, s_lm$sigma))
cat("\nPartial F-test for therapeutic class:\n"); print(f_class_test)
cat(sprintf("\nSensitivity, exact duplicates removed (n = %d): R2 = %.3f, adj. R2 = %.3f, class F = %.2f, p = %.2g\n",
            nrow(d_dedup), summary(m_lm_dedup)$r.squared, summary(m_lm_dedup)$adj.r.squared,
            f_class_dedup$F[2], f_class_dedup$`Pr(>F)`[2]))
cat("Max change in exp(beta) vs main model:",
    round(max(abs(exp(coef(m_lm_dedup)[-1]) - exp(coef(m_lm)[names(coef(m_lm_dedup))[-1]])), na.rm = TRUE), 3), "\n")
cat("\nDuration ratios exp(beta) with product-clustered 95% CI:\n")
print(lm_tab %>% select(group, label, ratio, lo, hi) %>% arrange(group, desc(ratio)), n = Inf)
cat("\n=== Chronological validation (develop 2021-2024, test 2025) ===\n")
print(as.data.frame(val_metrics), digits = 3)
cat("\n=== Supplementary survival analysis ===\n")
cat("\nKaplan-Meier median days by reason:\n"); print(km_med("reason_grp"))
cat("\nKaplan-Meier median days by year:\n"); print(km_med("year_f"))
cat("\nLog-rank test, reason:\n"); print(logrank_reason)
cat("\nLog-rank test, year:\n"); print(logrank_year)
cat("\nCox LR test for therapeutic class:\n"); print(lrt_cox)
cat("\nProportional-hazards test (cox.zph):\n"); print(ph_test)
cat("\nTest-set C-index (2025 onsets):", round(cindex_test$concordance, 3), "\n")
cat("\nCox hazard ratios (HR > 1 = faster resolution):\n")
print(cox_tab %>% select(group, label, ratio, lo, hi) %>% arrange(group, desc(ratio)), n = Inf)
sink()
cat("Done. Figures written to ./figures\n")

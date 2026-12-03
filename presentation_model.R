library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)
library(forcats)
library(stringr)
library(patchwork)
library(sandwich)
library(survival)

onset_from    <- as.Date("2021-01-01")
onset_to      <- as.Date("2025-12-31")
dev_years     <- 2021:2024   
test_years    <- 2025        
min_class_n   <- 100         
min_company_n <- 150         

# Colours matched to the Part 1 figures (blue scheme, white background)
col_main  <- "#4477AA"   # main blue (bars, points, significant estimates)
col_light <- "#A8C4DE"   # light blue (box fill, secondary)
col_alt   <- "#228833"   # green  - second series
col_warm  <- "#EE6677"   # red    - contrast series
col_title <- "#333333"   # titles
col_text  <- "#333333"   # body text
col_ref   <- "#999999"   # grey   - reference lines, non-significant
col_grid  <- "#D9D9D9"   # light grey grid / axis lines
col_bg    <- "#FFFFFF"   # white background
pal6      <- c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377")
pal_years <- colorRampPalette(c("#A8C4DE", "#1F3F66"))(5)

theme_set(theme_minimal(base_size = 12) +
            theme(text = element_text(colour = col_text),
                  axis.text = element_text(colour = col_text),
                  axis.line = element_line(colour = col_grid),
                  panel.grid.major = element_line(colour = col_grid, linewidth = 0.4),
                  panel.grid.minor = element_blank(),
                  plot.background = element_rect(fill = col_bg, colour = NA),
                  plot.title = element_text(face = "bold", colour = col_title),
                  plot.title.position = "plot"))
annot_theme <- theme(plot.title = element_text(face = "bold", colour = col_title),
                     plot.background = element_rect(fill = col_bg, colour = NA))


raw <- read_csv("Downloads/shortage_report_export_withdate.csv", show_col_types = FALSE,
                col_types = cols(.default = col_character()))
names(raw) <- c("brand", "company", "ingredient", "atc", "start", "end", "reason")

d0 <- raw %>%
  filter(!is.na(brand), !is.na(start)) %>%            
  mutate(
    across(c(brand, company, atc), ~ str_squish(toupper(.x))),
    start_date = as.Date(start), end_date = as.Date(end),
    duration_days = as.numeric(end_date - start_date),
    onset_year = as.integer(format(start_date, "%Y")),
    product = paste(brand, company, sep = " | ")
  ) %>%
  filter(start_date >= onset_from, start_date <= onset_to)

data_cutoff <- max(c(d0$start_date, d0$end_date), na.rm = TRUE)
n_screen <- c(onset_2021_2025 = nrow(d0),
              missing_end     = sum(is.na(d0$end_date)),
              negative        = sum(d0$duration_days < 0, na.rm = TRUE),
              zero_day        = sum(d0$duration_days == 0, na.rm = TRUE),
              companies       = n_distinct(d0$company),
              atc_classes     = n_distinct(na.omit(d0$atc)),
              atc_missing     = sum(is.na(d0$atc)),
              reason_missing  = sum(is.na(d0$reason)),
              exact_duplicates = sum(duplicated(d0[, c("brand", "company", "ingredient",
                                                       "atc", "start", "end", "reason")])))

d <- d0 %>%
  filter(!is.na(duration_days), duration_days >= 0) %>%   
  mutate(
    log_dur = log1p(duration_days),                       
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

describe_by <- function(var) {
  d %>% group_by(level = .data[[var]]) %>%
    summarise(reports = n(), products = n_distinct(product),
              median_days = median(duration_days),
              q1 = quantile(duration_days, .25), q3 = quantile(duration_days, .75),
              .groups = "drop") %>%
    mutate(variable = var, level = as.character(level))
}
desc_tab <- bind_rows(lapply(c("reason_grp", "year_f", "atc_class", "company_grp"), describe_by))
write_csv(desc_tab %>% arrange(variable, desc(reports)), "tableD1_descriptive.csv")

#distribution
#figD1a <- ggplot(d, aes(duration_days + 1)) +
#  geom_histogram(bins = 45, fill = col_main, colour = col_bg) +
#  geom_vline(xintercept = median(d$duration_days) + 1, linetype = "dashed", colour = col_title) +
#  annotate("text", x = median(d$duration_days) + 1, y = Inf, vjust = 1.5, hjust = -0.1,
#           label = sprintf("Median %d days", round(median(d$duration_days))),
#           colour = col_title, size = 3.5) +
#  scale_x_log10(breaks = c(1, 8, 31, 91, 366, 1001), labels = c("0", "1 wk", "1 mo", "3 mo", "1 yr", "~3 yr")) +
#  labs(title = "A. Distribution (log scale)", x = "Shortage duration", y = "Reports")
# duration years
#ggplot(d, aes(x = duration_days + 1, y = fct_reorder(.data[['year_f']], duration_days, median))) +
#  geom_boxplot(fill = col_grid, colour = col_alt, outlier.shape = NA, width = .6) +
#  stat_summary(fun = median, geom = "point", colour = col_main, size = 2) +
#  scale_x_log10(breaks = c(1, 8, 31, 91, 366, 1001), labels = c("0", "1 wk", "1 mo", "3 mo", "1 yr", "~3 yr")) +
#  labs(x = "Duration (box = IQR, whiskers = 1.5 IQR)", y = NULL)



f_lm <- log_dur ~ atc_class + reason_grp + company_grp + year_f
m_lm <- lm(f_lm, data = d)
m_lm_noclass <- update(m_lm, . ~ . - atc_class)
f_class_test <- anova(m_lm_noclass, m_lm)            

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
  list(group = "Therapeutic class (vs. other classes)", file = "duration_class",
       title = "Figure D2a. Therapeutic class and shortage duration",
       ref = "Reference: other (pooled small) classes",
       extra = sprintf("F-test for class: F(%d, %d) = %.2f, %s", f_class_test$Df[2],
                       f_class_test$Res.Df[2], f_class_test$F[2], fmt_p(f_class_test$`Pr(>F)`[2]))),
  list(group = "Reason (vs. manufacturing disruption)", file = "duration_reason",
       title = "Figure D2b. Reported reason and shortage duration",
       ref = "Reference: manufacturing disruption", extra = NULL),
  list(group = "Company (vs. other companies)", file = "duration_company",
       title = "Figure D2c. Pharmaceutical company and shortage duration",
       ref = "Reference: other (smaller) companies", extra = NULL),
  list(group = "Year of onset (vs. 2021)", file = "duration_year",
       title = "Figure D2d. Year of onset and shortage duration",
       ref = "Reference: 2021", extra = NULL)
)
for (sp in d2_specs) {
  tab_g <- filter(lm_tab, group == sp$group)
  fig <- forest(tab_g,
                xlab = "Duration ratio (95% CI)",
                title = "",
                subtitle = "") +
    geom_text(aes(x = hi, label = sprintf("%.2f", ratio)), hjust = -0.25, size = 3, show.legend = FALSE) +
    scale_x_log10(expand = expansion(mult = c(0.05, 0.12))) +
    scale_colour_manual(values = c(`TRUE` = col_main, `FALSE` = col_ref),
                        labels = c(`TRUE` = "Significant", `FALSE` = "Not significant"),
                        name = NULL) +
    theme(strip.text.y = element_blank(),
          plot.subtitle = element_text(size = 9, lineheight = 1.1))
  ggsave(sprintf("./%s.png", sp$file), fig, width = 10,
         height = 2.5 + 0.32 * nrow(tab_g), dpi = 300, bg = col_bg)
}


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
fp      <- filter(val_pred, model == full_k)
r2_full <- val_metrics$test_R2[val_metrics$model == full_k]
ct      <- cor.test(fp$pred_log, fp$obs_log)
fit_lab <- sprintf("italic(R)^2 == %.3f*\",\"~~italic(p) %s", r2_full,
                   ifelse(ct$p.value < 0.001, "< 0.001", sprintf("== %.3f", ct$p.value)))
figD3a <- val_pred %>% filter(model == full_k) %>%
  ggplot(aes(expm1(pred_log) + 1, expm1(obs_log) + 1)) +
  geom_point(alpha = .25, colour = col_main, size = 1.2) +
  geom_abline(linetype = "dashed", colour = col_ref) +
  annotate("label", x = min(expm1(fp$pred_log) + 1), y = max(expm1(fp$obs_log) + 1),
           label = fit_lab, parse = TRUE, hjust = 0, vjust = 1,
           size = 3.5, colour = col_text, fill = "white")+
  scale_x_log10(breaks = c(8, 31, 91, 366), labels = c("1 wk", "1 mo", "3 mo", "1 yr")) +
  scale_y_log10(breaks = c(1, 8, 31, 91, 366, 1001), labels = c("0", "1 wk", "1 mo", "3 mo", "1 yr", "~3 yr")) +
  labs(title = "",
       x = "Predicted duration", y = "Observed duration")
ggsave("fig_obs_pre.png",figD3a)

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
  labs(title = "", x = NULL, y = NULL)
ggsave("proformance.png",figD3b)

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
reason_survival <- km_plot("reason_grp", pal6, "A. By reported reason")
ggsave("survival.png",reason_survival, width = 9,height = 5)
#figS2 <- (km_plot("reason_grp", pal6, "A. By reported reason") /
#            km_plot("year_f", pal_years, "B. By year of onset")) +
#  plot_annotation(title = "Figure S2. Kaplan-Meier time to shortage resolution",
#                  subtitle = "Shaded bands = 95% CI; log-rank tests in duration_summary.txt",
#                  theme = annot_theme)
#ggsave("figures/figS2_km_curves.png", figS2, width = 11, height = 9, dpi = 300, bg = col_bg)

#logrank_reason <- survdiff(Surv(surv_time, event) ~ reason_grp, data = d)
#logrank_year   <- survdiff(Surv(surv_time, event) ~ year_f, data = d)

# Cox model: HR > 1 = faster resolution (SHORTER shortage); robust SEs by product
#m_cox <- coxph(Surv(surv_time, event) ~ atc_class + reason_grp + company_grp + year_f,
#               data = d, cluster = product)
#m_cox_noclass <- coxph(Surv(surv_time, event) ~ reason_grp + company_grp + year_f, data = d)
#m_cox_naive   <- coxph(Surv(surv_time, event) ~ atc_class + reason_grp + company_grp + year_f, data = d)
#lrt_cox <- anova(m_cox_noclass, m_cox_naive)          # LR test for class (model-based)
#ph_test <- cox.zph(m_cox)                              # proportional-hazards check

#cox_tab <- tibble(term = names(coef(m_cox)), est = coef(m_cox), se = sqrt(diag(vcov(m_cox)))) %>%
#  mutate(ratio = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
#         sig = lo > 1 | hi < 1,
#         group = case_when(str_starts(term, "atc_class")   ~ "Therapeutic class (vs. other classes)",
#                           str_starts(term, "company_grp") ~ "Company (vs. other companies)",
#                           str_starts(term, "reason_grp")  ~ "Reason (vs. manufacturing disruption)",
#                           TRUE                            ~ "Year of onset (vs. 2021)"),
#         label = str_remove(term, "^(atc_class|company_grp|reason_grp|year_f)"))

# Out-of-sample concordance on 2025 onsets (develop 2021-2024, no year term)
#cox_dev <- coxph(Surv(surv_time, event) ~ atc_class + reason_grp + company_grp, data = filter(d, onset_year %in% dev_years))
#test_s  <- filter(d, onset_year %in% test_years)
#cindex_test <- concordance(Surv(surv_time, event) ~ predict(cox_dev, newdata = test_s),
#                           data = test_s, reverse = TRUE)

#figS3 <- forest(cox_tab,
#                xlab = "Hazard ratio for resolution (log scale, 95% CI); > 1 = resolved faster (shorter)",
#                title = "Figure S3. Cox model: factors associated with time to resolution",
#                subtitle = sprintf("Same predictors as Figure D2; product-clustered 95%% CIs. LR test for class: chi-square(%d) = %.1f, %s. Global PH test %s. Test-set (2025) C-index = %.3f",
#                                   lrt_cox$Df[2], lrt_cox$Chisq[2], fmt_p(lrt_cox$`Pr(>|Chi|)`[2]),
#                                   fmt_p(ph_test$table["GLOBAL", "p"]), cindex_test$concordance))
#ggsave("figures/figS3_cox_hr.png", figS3, width = 10, height = 14, dpi = 300, bg = col_bg)
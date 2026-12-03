# =============================================================================
# Shortage duration WITHOUT day-level dates
#
# The export only gives the YEAR a shortage started and ended, so duration in
# days cannot be computed. Instead we use a coarse duration outcome:
#
#   long_shortage = 1 if the shortage ended in a LATER calendar year than it
#                   started (end year > start year), else 0
#
# Unit   : one shortage report (2021-2025 starts), SEs clustered by product.
# Model  : logistic regression ~ ATC class + reason + company + start year.
# Checks : ordinal model (0 / 1 / 2+ years) on 2021-2023 starts as sensitivity.
# Valid. : train on 2021-2024 starts, test on 2025 starts (AUC, Brier).
#
# Outputs (./figures):
#   figD1_long_by_year_reason.png - descriptive share of long shortages
#   figD2_duration_or.png         - adjusted odds ratios
#   figD3_duration_roc.png        - hold-out ROC (2025 starts)
#   duration_summary.txt
# =============================================================================

pkgs <- c("readr", "dplyr", "stringr", "forcats", "ggplot2", "pROC", "MASS", "sandwich")
new <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new)
suppressMessages({
  library(readr); library(dplyr); library(stringr); library(forcats)
  library(ggplot2); library(pROC)
})

# ---- Settings ----------------------------------------------------------------
csv_path <- "Canada_Shortage_Data_-_shortage_report_export.csv"
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) csv_path <- args[1]
min_class_n   <- 100   # ATC classes with < 100 reports -> "Other classes"
min_company_n <- 150   # companies with < 150 reports  -> "Other companies"
dir.create("figures", showWarnings = FALSE)

# Slide colours
col_title <- "#0B4F5C"; col_main <- "#0D8C86"; col_alt <- "#0B4F5C"
col_warm  <- "#D98E32"; col_text <- "#1F2933"; col_ref <- "#A5AAAB"
col_grid  <- "#D9EEEC"; col_bg   <- "#F4F8F8"
theme_set(theme_minimal(base_size = 12) +
            theme(text = element_text(colour = col_text),
                  axis.text = element_text(colour = col_text),
                  panel.grid.major = element_line(colour = col_grid),
                  panel.grid.minor = element_blank(),
                  plot.background = element_rect(fill = col_bg, colour = NA),
                  plot.title = element_text(face = "bold", colour = col_title),
                  plot.title.position = "plot"))

# ---- Read & clean ------------------------------------------------------------
raw <- read_csv(csv_path, show_col_types = FALSE)
names(raw) <- c("brand", "company", "ingredient", "atc", "start", "end", "reason")

d <- raw %>%
  filter(!is.na(brand), !is.na(start), start >= 2021, start <= 2025) %>%
  mutate(
    across(c(brand, company, atc), ~ str_squish(toupper(.x))),
    start = as.integer(start), end = as.integer(end),
    product = paste(brand, company, sep = " | "),
    years_spanned = end - start
  ) %>%
  filter(years_spanned >= 0) %>%                 # drop end year < start year
  mutate(
    long_shortage = as.integer(years_spanned >= 1),
    span_cat = factor(pmin(years_spanned, 2), 0:2, c("Same year", "1 year later", "2+ years later")),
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
    atc_class = fct_lump_min(atc_class, min_class_n, other_level = "Other classes"),
    atc_class = relevel(atc_class, ref = "Other classes"),
    company_grp = fct_lump_min(str_to_title(company), min_company_n,
                               other_level = "Other companies"),
    company_grp = relevel(company_grp, ref = "Other companies"),
    year_f = factor(start)
  )

cat("Reports:", nrow(d), "| long shortages:", round(mean(d$long_shortage), 3), "\n")

# ---- Figure D1: descriptive --------------------------------------------------
desc <- bind_rows(
  d %>% group_by(level = as.character(start)) %>%
    summarise(p = mean(long_shortage), n = n(), .groups = "drop") %>%
    mutate(panel = "By start year"),
  d %>% group_by(level = as.character(reason_grp)) %>%
    summarise(p = mean(long_shortage), n = n(), .groups = "drop") %>%
    mutate(panel = "By reported reason")
) %>% mutate(level = fct_reorder(level, p))

figD1 <- ggplot(desc, aes(p, level)) +
  geom_col(fill = col_main, width = .65) +
  geom_text(aes(label = sprintf("%.0f%%  (n=%s)", 100 * p, n)),
            hjust = -0.05, size = 3.2, colour = col_text) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, .35))) +
  facet_wrap(~ panel, scales = "free_y", ncol = 1) +
  labs(title = "Share of shortages that continued into a later calendar year",
       x = "Share of reports with end year > start year", y = NULL)
ggsave("figures/figD1_long_by_year_reason.png", figD1, width = 9, height = 7,
       dpi = 300, bg = col_bg)

# ---- Main model: logistic regression -----------------------------------------
f_base <- long_shortage ~ reason_grp + company_grp + year_f
f_full <- long_shortage ~ reason_grp + company_grp + year_f + atc_class
m_base <- glm(f_base, family = binomial, data = d)
m_full <- glm(f_full, family = binomial, data = d)
lrt <- anova(m_base, m_full, test = "LRT")       # does ATC class add information?

V <- sandwich::vcovCL(m_full, cluster = d$product)  # product-clustered SEs
or_tab <- tibble(term = names(coef(m_full)), est = coef(m_full), se = sqrt(diag(V))) %>%
  filter(term != "(Intercept)", !str_starts(term, "year_f")) %>%
  mutate(OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
         sig = lo > 1 | hi < 1,
         group = case_when(str_starts(term, "atc_class")   ~ "Therapeutic class (vs. other classes)",
                           str_starts(term, "company_grp") ~ "Company (vs. other companies)",
                           TRUE                            ~ "Reason (vs. manufacturing disruption)"),
         label = str_remove(term, "^(atc_class|company_grp|reason_grp)"))

figD2 <- or_tab %>%
  group_by(group) %>% mutate(label = fct_reorder(label, OR)) %>% ungroup() %>%
  ggplot(aes(OR, label, colour = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = col_ref) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) +
  geom_point(size = 2) +
  scale_x_log10() +
  scale_colour_manual(values = c(`TRUE` = col_main, `FALSE` = col_ref),
                      labels = c(`TRUE` = "95% CI excludes 1", `FALSE` = "95% CI includes 1"),
                      name = NULL) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Adjusted odds of a shortage continuing into a later calendar year",
       subtitle = sprintf("Logistic regression, n = %s reports, adjusted for start year. LR test for class: chi-square(%d) = %.1f, p %s",
                          format(nrow(d), big.mark = ","), lrt$Df[2], lrt$Deviance[2],
                          ifelse(lrt$`Pr(>Chi)`[2] < 1e-4, "< 0.0001",
                                 paste("=", signif(lrt$`Pr(>Chi)`[2], 2)))),
       x = "Odds ratio (log scale, 95% CI); > 1 = more likely to be long", y = NULL) +
  theme(legend.position = "bottom",
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"),
        plot.subtitle = element_text(size = 9))
ggsave("figures/figD2_duration_or.png", figD2, width = 10, height = 12, dpi = 300, bg = col_bg)

# ---- Sensitivity: ordinal model on 2021-2023 starts --------------------------
# These starts all have >= 3 years of follow-up in the export, so 0 / 1 / 2+
# years is observable for every one of them.
d_ord <- d %>% filter(start <= 2023) %>% droplevels()
m_ord <- MASS::polr(span_cat ~ reason_grp + company_grp + year_f + atc_class,
                    data = d_ord, Hess = TRUE)
ord_or <- exp(cbind(OR = coef(m_ord), confint.default(m_ord)[names(coef(m_ord)), ]))

# ---- Chronological validation: train 2021-2024, test 2025 --------------------
train <- filter(d, start <= 2024); test <- filter(d, start == 2025)
pred_models <- list("Class only"        = long_shortage ~ atc_class,
                    "Reason + company"  = long_shortage ~ reason_grp + company_grp,
                    "Reason + company + class" = long_shortage ~ reason_grp + company_grp + atc_class)
model_cols <- setNames(c(col_warm, col_alt, col_main), names(pred_models))

preds <- lapply(pred_models, function(f) {
  m <- glm(f, family = binomial, data = train)
  predict(m, newdata = test, type = "response")
})
rocs <- lapply(preds, function(p) roc(test$long_shortage, p, quiet = TRUE, ci = TRUE))
perf <- tibble(model = names(rocs),
               auc = sapply(rocs, function(r) as.numeric(auc(r))),
               lo  = sapply(rocs, function(r) ci(r)[1]),
               hi  = sapply(rocs, function(r) ci(r)[3]),
               brier = sapply(preds, function(p) mean((p - test$long_shortage)^2)),
               brier_null = mean((mean(train$long_shortage) - test$long_shortage)^2))
labs_auc <- with(perf, setNames(sprintf("%s (AUC %.3f, %.3f-%.3f)", model, auc, lo, hi), model))

roc_df <- bind_rows(lapply(names(rocs), function(k)
  tibble(model = k, fpr = 1 - rocs[[k]]$specificities, tpr = rocs[[k]]$sensitivities))) %>%
  arrange(model, fpr, tpr)
figD3 <- ggplot(roc_df, aes(fpr, tpr, colour = model)) +
  geom_abline(linetype = "dashed", colour = col_ref) +
  geom_path(linewidth = 1) +
  scale_colour_manual(values = model_cols, labels = labs_auc[names(model_cols)], name = NULL) +
  coord_equal() +
  labs(title = "Predicting long shortages: train 2021-2024, test 2025 starts",
       x = "1 - Specificity", y = "Sensitivity") +
  theme(legend.position = "bottom", legend.direction = "vertical")
ggsave("figures/figD3_duration_roc.png", figD3, width = 7, height = 7.5, dpi = 300, bg = col_bg)

# ---- Summary -----------------------------------------------------------------
sink("figures/duration_summary.txt")
cat("Reports:", nrow(d), "\nShare continuing into a later year:", round(mean(d$long_shortage), 3), "\n\n")
print(d %>% count(start, span_cat) %>% group_by(start) %>% mutate(share = n / sum(n)), n = Inf)
cat("\nLR test for therapeutic class:\n"); print(lrt)
cat("\nAdjusted ORs (product-clustered SEs):\n")
print(or_tab %>% select(group, label, OR, lo, hi) %>% arrange(group, desc(OR)), n = Inf)
cat("\nOrdinal sensitivity model (2021-2023 starts), ORs for a longer span:\n")
print(round(ord_or, 2))
cat("\nHold-out performance (2025 starts):\n"); print(perf)
sink()
cat("Done.\n")

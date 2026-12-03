# =============================================================================
# Can therapeutic class predict next-year shortage recurrence among drug
# products with a recent shortage in Canada?
#
# Data : Drug Shortages Canada export (7 columns: brand, company, ingredient,
#        ATC description, actual start date, actual end date, reason).
#        Works with full dates (YYYY-MM-DD) or with year-only exports.
# Unit : product-year. A "product" = brand name + company.
#        Index year t = a year in which the product had a shortage START.
# Outcome: recur = 1 if the same product has a new shortage START in year t+1.
# Index years 2021-2025 (outcomes observed 2022-2026).
#
# Outputs (./figures):
#   fig4_coefficients.png       - adjusted odds ratios (class + covariates)
#   fig5_predicted_by_class.png - adjusted predicted probability by class,
#                                 and by prior shortage history
#   fig6_predictive.png         - ROC on hold-out years + rolling backtest AUC
#   figS1_validation_2025_2026.png - supplementary temporal validation
#                                 (train 2021-2024, test 2025 -> 2026)
#   tableS1_2026_by_class.csv   - observed vs predicted 2026 recurrence by class
#   model_summary.txt           - LR test, AUCs, DeLong test
# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
pkgs <- c("readr", "dplyr", "tidyr", "stringr", "forcats",
          "ggplot2", "pROC", "patchwork")
new <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new)
invisible(lapply(pkgs, library, character.only = TRUE))

# ---- 1. Settings -------------------------------------------------------------
# Change this path to where your CSV lives
csv_path <- "shortage_report_export_withdate.csv"
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) csv_path <- args[1]

min_class_n  <- 60     # classes with < 60 index product-years -> "Other classes"
first_index  <- 2021
last_index   <- 2025   # needs t+1 = 2026 observed
train_years  <- 2021:2023   # hold-out split for ROC (Figure 6A)
test_years   <- 2024:2025
dir.create("figures", showWarnings = FALSE)
set.seed(2026)

# Colours taken from the presentation slides
col_title <- "#0B4F5C"   # dark teal  - slide titles
col_main  <- "#0D8C86"   # teal       - slide accent / bars
col_alt   <- "#0B4F5C"   # dark teal  - second series
col_warm  <- "#D98E32"   # amber      - contrast series (class-only model)
col_text  <- "#1F2933"   # body text
col_ref   <- "#A5AAAB"   # grey       - reference lines, non-significant
col_grid  <- "#D9EEEC"   # light teal - card borders -> grid lines
col_bg    <- "#F4F8F8"   # slide background

theme_set(theme_minimal(base_size = 12) +
            theme(text = element_text(colour = col_text),
                  axis.text = element_text(colour = col_text),
                  panel.grid.major = element_line(colour = col_grid),
                  panel.grid.minor = element_blank(),
                  plot.background = element_rect(fill = col_bg, colour = NA),
                  plot.title = element_text(face = "bold", colour = col_title),
                  plot.title.position = "plot"))

# ---- 2. Read & clean ---------------------------------------------------------
raw <- read_csv(csv_path, show_col_types = FALSE,
                col_types = cols(.default = col_character()))
names(raw) <- c("brand", "company", "ingredient", "atc", "start", "end", "reason")

# Dates may be full (YYYY-MM-DD) or year only (YYYY). Year-only values become
# 1 January / 31 December so that the year-based analysis is unchanged.
parse_date_or_year <- function(x, year_only_day) {
  x <- str_squish(x)
  as.Date(ifelse(str_detect(x, "^\\d{4}$"), paste0(x, year_only_day), x))
}

d <- raw %>%
  filter(!is.na(brand), !is.na(start)) %>%           # ~half the rows are blank
  mutate(
    brand      = str_squish(toupper(brand)),
    company    = str_squish(toupper(company)),
    ingredient = str_squish(toupper(ingredient)),
    atc        = str_squish(toupper(atc)),
    start_date = parse_date_or_year(start, "-01-01"),
    end_date   = parse_date_or_year(end,   "-12-31"),
    start      = as.integer(format(start_date, "%Y")),   # year of onset
    end        = as.integer(format(end_date,   "%Y")),   # year of resolution
    duration_days = as.numeric(end_date - start_date),
    product    = paste(brand, company, sep = " | "),
    reason_grp = case_when(
      str_detect(reason, "manufacture")              ~ "Manufacturing disruption",
      str_detect(reason, "Demand")                   ~ "Demand increase",
      str_detect(reason, "shipping")                 ~ "Shipping delay",
      str_detect(reason, "good manufacturing")       ~ "GMP compliance",
      str_detect(reason, "ingredient|component")     ~ "Ingredient shortage",
      TRUE                                           ~ "Other"
    )
  )

data_cutoff <- max(c(d$start_date, d$end_date), na.rm = TRUE)
cat("Latest date in export:", format(data_cutoff), "\n")

# One ATC class per product (most frequent non-missing value)
prod_atc <- d %>%
  filter(!is.na(atc)) %>%
  count(product, atc) %>%
  group_by(product) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(product, atc_prod = atc)

# ---- 3. Build product-year analysis table -----------------------------------
# All years in which each product had a shortage start
starts <- d %>% distinct(product, start)

# Concurrent shortages of the same ingredient across companies in year t
# (proxy for how many alternative manufacturers were ALSO short - not supplier count)
ing_year <- d %>%
  filter(!is.na(ingredient)) %>%
  group_by(ingredient, start) %>%
  summarise(ing_companies_short = n_distinct(company), .groups = "drop")

# Company shortage volume in year t (how many of its products went short)
comp_year <- d %>%
  group_by(company, start) %>%
  summarise(company_products_short = n_distinct(product), .groups = "drop")

py <- d %>%
  filter(start >= first_index, start <= last_index) %>%
  group_by(product, year = start) %>%
  summarise(
    company    = first(company),
    ingredient = first(na.omit(ingredient)),
    n_reports  = n(),
    reason_main = names(sort(table(reason_grp), decreasing = TRUE))[1],
    spills_over = as.integer(any(end > year, na.rm = TRUE)),  # still short after Dec 31
    .groups = "drop"
  ) %>%
  left_join(prod_atc, by = "product") %>%
  left_join(ing_year,  by = c("ingredient", "year" = "start")) %>%
  left_join(comp_year, by = c("company", "year" = "start")) %>%
  rowwise() %>%
  mutate(
    prior_years = sum(starts$start[starts$product == product] < year),
    recur       = as.integer(any(starts$product == product & starts$start == year + 1))
  ) %>%
  ungroup()

# Lump ATC classes; missing ATC kept as its own level
class_counts <- py %>% count(atc_prod)
keep_classes <- class_counts %>%
  filter(!is.na(atc_prod), n >= min_class_n) %>% pull(atc_prod)

py <- py %>%
  mutate(
    atc_class = case_when(
      is.na(atc_prod)             ~ "ATC missing",
      atc_prod %in% keep_classes  ~ str_to_sentence(atc_prod) %>%
        str_replace_all(c("\\bii\\b" = "II", "^Ace " = "ACE ",
                          "^I\\.v\\." = "IV", "\\(gerd\\)" = "(GERD)")),
      TRUE                        ~ "Other classes"
    ),
    # reference = "Other classes" (pooled small classes, ~average risk)
    atc_class  = relevel(factor(atc_class), ref = "Other classes"),
    prior_cat  = factor(pmin(prior_years, 3), 0:3, c("0", "1", "2", "3+")),
    reports_cat = factor(pmin(n_reports, 3), 1:3, c("1", "2", "3+")),
    ing_cat    = factor(pmin(coalesce(ing_companies_short, 1L), 4), 1:4,
                        c("1", "2", "3", "4+")),
    log_comp   = log(company_products_short),
    reason_main = relevel(factor(reason_main), ref = "Manufacturing disruption"),
    year_f     = factor(year)
  )

cat("Index product-years:", nrow(py), " | products:", n_distinct(py$product),
    " | recurrence rate:", round(mean(py$recur), 3), "\n")
cat("Therapeutic class levels in model:", nlevels(py$atc_class), "\n")

# ---- 4. Explanatory models ---------------------------------------------------
# Cluster-robust SEs would be ideal (products repeat across years); we use
# product-clustered sandwich SEs if 'sandwich' is installed, otherwise model SEs.
f_base  <- recur ~ prior_cat + reports_cat + spills_over + reason_main +
                   ing_cat + log_comp + year_f
f_full  <- update(f_base, . ~ . + atc_class)
f_class <- recur ~ atc_class

m_base  <- glm(f_base,  family = binomial, data = py)
m_full  <- glm(f_full,  family = binomial, data = py)
m_class <- glm(f_class, family = binomial, data = py)

lrt <- anova(m_base, m_full, test = "LRT")   # does class add information?
print(lrt)

get_vcov <- function(m) {
  if (requireNamespace("sandwich", quietly = TRUE))
    sandwich::vcovCL(m, cluster = py$product) else vcov(m)
}
V_full <- get_vcov(m_full)

coef_tab <- tibble(
  term = names(coef(m_full)),
  est  = coef(m_full),
  se   = sqrt(diag(V_full))
) %>%
  filter(term != "(Intercept)", !str_starts(term, "year_f")) %>%
  mutate(
    OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
    group = case_when(
      str_starts(term, "atc_class") ~ "Therapeutic class (vs. other classes)",
      TRUE                           ~ "Product & shortage characteristics"
    ),
    label = term %>%
      str_remove("^atc_class") %>%
      str_replace("^prior_cat", "Prior shortage years: ") %>%
      str_replace("^reports_cat", "Reports in index year: ") %>%
      str_replace("^spills_over", "Shortage continued past year-end") %>%
      str_replace("^reason_main", "Reason: ") %>%
      str_replace("^ing_cat", "Companies short on same ingredient: ") %>%
      str_replace("^log_comp", "Company shortage volume (log)"),
    sig = lo > 1 | hi < 1
  )

# ---- 5. Figure 4: coefficient (odds ratio) plot ------------------------------
fig4 <- coef_tab %>%
  group_by(group) %>%
  mutate(label = fct_reorder(label, OR)) %>%
  ungroup() %>%
  ggplot(aes(OR, label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = col_ref) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = sig), height = 0) +
  geom_point(aes(colour = sig), size = 2) +
  scale_x_log10() +
  scale_colour_manual(values = c(`TRUE` = col_main, `FALSE` = col_ref),
                      labels = c(`TRUE` = "95% CI excludes 1",
                                 `FALSE` = "95% CI includes 1"),
                      name = NULL) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Figure 4. Adjusted odds ratios for next-year shortage recurrence",
       subtitle = sprintf(
         "Logistic regression, n = %s product-years; adjusted for index year. LR test for therapeutic class: chi-square(%d) = %.1f, p = %s",
         format(nrow(py), big.mark = ","), lrt$Df[2], lrt$Deviance[2],
         format.pval(lrt$`Pr(>Chi)`[2], digits = 2, eps = 1e-4)),
       x = "Odds ratio (log scale, 95% CI)", y = NULL) +
  theme(legend.position = "bottom",
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"),
        plot.subtitle = element_text(size = 9))
ggsave("figures/fig4_coefficients.png", fig4, width = 10, height = 11, dpi = 300, bg = col_bg)

# ---- 6. Figure 5: predicted recurrence probability ---------------------------
# No supplier count in these 7 columns, so instead of "risk by supplier count"
# we show (A) adjusted risk by therapeutic class - the direct answer to the
# research question - and (B) a dose-response for shortage history.
# Predictions: average marginal prediction (g-computation): set every row to a
# class, predict, average. CIs by parametric simulation from the coefficients.
sim_beta <- MASS::mvrnorm(1000, coef(m_full), V_full)
X_of <- function(newdata) model.matrix(delete.response(terms(m_full)), newdata,
                                       xlev = m_full$xlevels)
marg_pred <- function(var, values) {
  lapply(values, function(v) {
    nd <- py; nd[[var]] <- factor(v, levels = levels(py[[var]]))
    X  <- X_of(nd)
    p_hat <- mean(plogis(X %*% coef(m_full)))
    p_sim <- colMeans(plogis(X %*% t(sim_beta)))
    tibble(level = v, p = p_hat,
           lo = quantile(p_sim, .025), hi = quantile(p_sim, .975))
  }) %>% bind_rows()
}

class_n <- py %>% count(atc_class, name = "n")
pred_class <- marg_pred("atc_class", levels(py$atc_class)) %>%
  left_join(class_n, by = c("level" = "atc_class")) %>%
  mutate(level = fct_reorder(level, p))
overall <- mean(py$recur)

fig5a <- ggplot(pred_class, aes(p, level)) +
  geom_vline(xintercept = overall, linetype = "dashed", colour = col_ref) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, colour = col_main, alpha = .6) +
  geom_point(aes(size = n), colour = col_main) +
  scale_x_continuous(labels = scales::percent) +
  scale_size_area(max_size = 4, name = "Product-years") +
  annotate("text", x = overall, y = Inf, label = "Overall rate",
           hjust = -0.05, vjust = 1.2, size = 3, colour = "grey40") +
  labs(title = "A. By therapeutic class",
       x = "Adjusted predicted probability of recurrence next year (95% CI)", y = NULL) +
  theme(legend.position = "bottom")

pred_prior <- marg_pred("prior_cat", levels(py$prior_cat)) %>%
  left_join(py %>% count(prior_cat, name = "n"), by = c("level" = "prior_cat")) %>%
  mutate(level = factor(level, levels(py$prior_cat)))

fig5b <- ggplot(pred_prior, aes(level, p, group = 1)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_main, alpha = .15) +
  geom_line(colour = col_main, linewidth = 1) +
  geom_point(colour = col_main, size = 2) +
  geom_text(aes(label = paste0("n=", n)), nudge_x = 0.25, hjust = 0, size = 3, colour = "grey40") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "B. By prior shortage history",
       x = "Years with a shortage before the index year", y = "Adjusted predicted probability")

fig5 <- fig5a + fig5b + plot_layout(widths = c(1.6, 1)) +
  plot_annotation(
    title = "Figure 5. Predicted probability of next-year shortage recurrence",
    subtitle = "Average marginal predictions from the full logistic model (other covariates held at observed values)",
    theme = theme(plot.title = element_text(face = "bold", colour = col_title),
                  plot.background = element_rect(fill = col_bg, colour = NA)))
ggsave("figures/fig5_predicted_by_class.png", fig5, width = 14, height = 10, dpi = 300, bg = col_bg)

# ---- 7. Figure 6: predictive performance -------------------------------------
# Predictive models exclude index-year dummies (future years are unseen).
f_pred_base  <- recur ~ prior_cat + reports_cat + spills_over + reason_main +
                        ing_cat + log_comp
f_pred_full  <- update(f_pred_base, . ~ . + atc_class)
f_pred_class <- recur ~ atc_class
pred_models  <- list("Class only" = f_pred_class,
                     "History & shortage features" = f_pred_base,
                     "Features + therapeutic class" = f_pred_full)
model_cols <- c("Class only" = col_warm,
                "History & shortage features" = col_alt,
                "Features + therapeutic class" = col_main)

fit_predict <- function(f, train, test) {
  m <- glm(f, family = binomial, data = train)
  # guard against factor levels absent from training data
  for (v in intersect(names(m$xlevels), names(test))) {
    test[[v]] <- factor(ifelse(test[[v]] %in% m$xlevels[[v]],
                               as.character(test[[v]]), m$xlevels[[v]][1]),
                        levels = m$xlevels[[v]])
  }
  predict(m, newdata = test, type = "response")
}

# 6A: train 2021-2023, test 2024-2025
train <- filter(py, year %in% train_years)
test  <- filter(py, year %in% test_years)
rocs <- lapply(pred_models, function(f) roc(test$recur, fit_predict(f, train, test),
                                            quiet = TRUE, ci = TRUE))
auc_lab <- sapply(names(rocs), function(k)
  sprintf("%s (AUC %.3f, %.3f-%.3f)", k, auc(rocs[[k]]),
          ci(rocs[[k]])[1], ci(rocs[[k]])[3]))
delong <- roc.test(rocs[["Features + therapeutic class"]],
                   rocs[["History & shortage features"]], method = "delong")

roc_df <- bind_rows(lapply(names(rocs), function(k)
  tibble(model = k, fpr = 1 - rocs[[k]]$specificities, tpr = rocs[[k]]$sensitivities))) %>%
  arrange(model, fpr, tpr)

fig6a <- ggplot(roc_df, aes(fpr, tpr, colour = model)) +
  geom_abline(linetype = "dashed", colour = col_ref) +
  geom_path(linewidth = 1) +
  scale_colour_manual(values = model_cols, labels = auc_lab[names(model_cols)],
                      name = NULL) +
  coord_equal() +
  labs(title = sprintf("A. Hold-out ROC (train %d-%d, test %d-%d)",
                       min(train_years), max(train_years),
                       min(test_years), max(test_years)),
       subtitle = sprintf("DeLong test, + class vs features only: p = %s",
                          format.pval(delong$p.value, digits = 2, eps = 1e-4)),
       x = "1 - Specificity", y = "Sensitivity") +
  theme(legend.position = "bottom", legend.direction = "vertical")

# 6B: rolling-origin backtest - train on all years < T, test on year T
bt <- expand_grid(test_year = 2023:last_index, model = names(pred_models)) %>%
  rowwise() %>%
  mutate(res = list({
    tr <- filter(py, year < test_year); te <- filter(py, year == test_year)
    r  <- roc(te$recur, fit_predict(pred_models[[model]], tr, te), quiet = TRUE, ci = TRUE)
    tibble(auc = as.numeric(auc(r)), lo = ci(r)[1], hi = ci(r)[3], n = nrow(te))
  })) %>% unnest(res) %>% ungroup()

fig6b <- ggplot(bt, aes(factor(test_year), auc, colour = model, group = model)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = col_ref) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = .4)) +
  geom_line(position = position_dodge(width = .4), alpha = .5) +
  scale_colour_manual(values = model_cols, name = NULL) +
  labs(title = "B. Rolling-origin backtest",
       subtitle = "Each year predicted from a model trained on all earlier years",
       x = "Test (index) year; outcome = shortage in the following year", y = "AUC (95% CI)") +
  theme(legend.position = "bottom", legend.direction = "vertical")

fig6 <- fig6a + fig6b +
  plot_annotation(title = "Figure 6. Predictive performance of recurrence models",
                  theme = theme(plot.title = element_text(face = "bold", colour = col_title),
                  plot.background = element_rect(fill = col_bg, colour = NA)))
ggsave("figures/fig6_predictive.png", fig6, width = 13, height = 7, dpi = 300, bg = col_bg)

# ---- 7b. Supplementary validation: 2025 -> 2026 ------------------------------
# Train on index years 2021-2024 (outcomes 2022-2025), then predict which
# products short in 2025 recur in 2026. This mimics using the model in
# early 2026: every training outcome was already observed.
# Note: if the export was pulled before 31 Dec 2026, 2026 is not yet complete
# and recurrence in the test set will be slightly undercounted.
sv_train <- filter(py, year <= 2024)
sv_test  <- filter(py, year == 2025)

sv_pred <- lapply(pred_models, function(f) fit_predict(f, sv_train, sv_test))
sv_roc  <- lapply(sv_pred, function(p) roc(sv_test$recur, p, quiet = TRUE, ci = TRUE))
sv_delong <- roc.test(sv_roc[["Features + therapeutic class"]],
                      sv_roc[["History & shortage features"]], method = "delong")

# Discrimination + calibration metrics for each model
sv_metrics <- bind_rows(lapply(names(pred_models), function(k) {
  p  <- sv_pred[[k]]; y <- sv_test$recur; lp <- qlogis(p)
  cal_slope <- coef(glm(y ~ lp, family = binomial))[2]
  cal_itl   <- coef(glm(y ~ offset(lp), family = binomial))[1]  # calibration-in-the-large
  tibble(model = k,
         auc = as.numeric(auc(sv_roc[[k]])),
         auc_lo = ci(sv_roc[[k]])[1], auc_hi = ci(sv_roc[[k]])[3],
         brier = mean((p - y)^2),
         brier_null = mean((mean(sv_train$recur) - y)^2),   # predict training rate for everyone
         mean_pred = mean(p), observed = mean(y),
         cal_intercept = unname(cal_itl), cal_slope = unname(cal_slope))
}))

sv_lab <- with(sv_metrics, setNames(
  sprintf("%s (AUC %.3f, %.3f-%.3f)", model, auc, auc_lo, auc_hi), model))

sv_roc_df <- bind_rows(lapply(names(sv_roc), function(k)
  tibble(model = k, fpr = 1 - sv_roc[[k]]$specificities,
         tpr = sv_roc[[k]]$sensitivities))) %>% arrange(model, fpr, tpr)

figS1a <- ggplot(sv_roc_df, aes(fpr, tpr, colour = model)) +
  geom_abline(linetype = "dashed", colour = col_ref) +
  geom_path(linewidth = 1) +
  scale_colour_manual(values = model_cols, labels = sv_lab[names(model_cols)], name = NULL) +
  coord_equal() +
  labs(title = "A. Discrimination",
       subtitle = sprintf("DeLong test, + class vs features only: p = %s",
                          format.pval(sv_delong$p.value, digits = 2, eps = 1e-4)),
       x = "1 - Specificity", y = "Sensitivity") +
  theme(legend.position = "bottom", legend.direction = "vertical")

# Calibration: observed vs predicted by decile of predicted risk
sv_cal <- bind_rows(lapply(names(sv_pred), function(k) {
  tibble(model = k, p = sv_pred[[k]], y = sv_test$recur) %>%
    mutate(bin = ntile(p, 10)) %>%
    group_by(model, bin) %>%
    summarise(pred = mean(p), obs = mean(y), n = n(), .groups = "drop") %>%
    mutate(se = sqrt(obs * (1 - obs) / n))
}))

figS1b <- ggplot(sv_cal, aes(pred, obs, colour = model)) +
  geom_abline(linetype = "dashed", colour = col_ref) +
  geom_errorbar(aes(ymin = pmax(obs - 1.96 * se, 0), ymax = pmin(obs + 1.96 * se, 1)),
                width = 0, alpha = .5) +
  geom_line(alpha = .6) + geom_point(size = 2) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = model_cols, name = NULL) +
  coord_equal() +
  labs(title = "B. Calibration (deciles of predicted risk)",
       subtitle = sprintf("Observed 2026 recurrence %.1f%%; mean predicted (full model) %.1f%%",
                          100 * mean(sv_test$recur),
                          100 * sv_metrics$mean_pred[sv_metrics$model == "Features + therapeutic class"]),
       x = "Predicted probability", y = "Observed recurrence in 2026") +
  theme(legend.position = "bottom", legend.direction = "vertical")

figS1 <- figS1a + figS1b +
  plot_annotation(
    title = "Supplementary Figure S1. Temporal validation: 2025 shortages -> 2026 recurrence",
    subtitle = sprintf("Models trained on index years 2021-2024 (n = %s); tested on index year 2025 (n = %s)",
                       format(nrow(sv_train), big.mark = ","), format(nrow(sv_test), big.mark = ",")),
    theme = theme(plot.title = element_text(face = "bold", colour = col_title),
                  plot.background = element_rect(fill = col_bg, colour = NA)))
ggsave("figures/figS1_validation_2025_2026.png", figS1, width = 13, height = 7.5,
       dpi = 300, bg = col_bg)

# Recurrence by class in 2026 vs. what the full model predicted (table for slides)
sv_class_tab <- sv_test %>%
  mutate(pred = sv_pred[["Features + therapeutic class"]]) %>%
  group_by(atc_class) %>%
  summarise(n = n(), observed = mean(recur), predicted = mean(pred), .groups = "drop") %>%
  arrange(desc(observed))
write_csv(sv_class_tab, "figures/tableS1_2026_by_class.csv")

# ---- 8. Text summary ---------------------------------------------------------
sink("figures/model_summary.txt")
cat("Index product-years:", nrow(py), "\nProducts:", n_distinct(py$product),
    "\nRecurrence rate:", round(mean(py$recur), 3), "\n\n")
cat("Recurrence by index year:\n"); print(py %>% group_by(year) %>%
                                            summarise(n = n(), rate = mean(recur)))
cat("\nLikelihood-ratio test: does therapeutic class add to the base model?\n")
print(lrt)
cat("\nHold-out AUCs:\n"); print(auc_lab)
cat("\nDeLong test (features + class vs features only):\n"); print(delong)
cat("\nRolling backtest AUCs:\n"); print(bt, n = Inf)
cat("\nAdjusted ORs (cluster-robust if 'sandwich' installed):\n")
print(coef_tab %>% select(label, OR, lo, hi) %>% arrange(desc(OR)), n = Inf)
cat("\nAdjusted predicted probability by class:\n")
print(pred_class %>% arrange(desc(p)), n = Inf)
cat("\n=== Supplementary validation: train 2021-2024, test 2025 -> 2026 ===\n")
print(as.data.frame(sv_metrics), digits = 3)
cat("\nDeLong test (features + class vs features only):\n"); print(sv_delong)
cat("\nObserved vs predicted 2026 recurrence by class:\n"); print(sv_class_tab, n = Inf)
sink()
cat("Done. Figures written to ./figures\n")

## Canonical reproducible analysis for:
## PRBM-532429-mapping-severe-child-nomophobia-with-hierarchical-clustering.pdf
##
## Scope:
## - Reads the final SPSS dataset used for the paper from data/source/.
## - Reproduces the final analytical sample after age filtering and outlier removal.
## - Recalculates STAIC State Anxiety from item-level data.
## - Reproduces the hierarchical clustering, ROC-derived cutoff, corrected Tables 1-4,
##   the ROC curve, and a compact summary of the main reported values.
##
## Notes:
## - This script is intended to define the canonical quantitative results.
## - It reproduces the empirical core of the publication.
##
## How to run:
## - From the repository root, execute: Rscript .\PRBM_532429_final_reproducible.R
##
## Main outputs:
## - results/tables/
## - results/figures/
## - results/reproducible_results_summary.txt

# ---- Package checks ----
required_packages <- c("foreign", "cluster")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    sprintf(
      "Missing required package(s): %s",
      paste(missing_packages, collapse = ", ")
    )
  )
}

library(foreign)
library(cluster)

input_path <- "./data/source/Nomofobia N1233 Preparada.sav"
output_dir <- "./results"
tables_dir <- file.path(output_dir, "tables")
figures_dir <- file.path(output_dir, "figures")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(input_path)) {
  stop(sprintf("Input dataset not found: %s", input_path))
}

# ---- Small formatting helpers ----
numify <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

fmt_num <- function(x, digits = 2) {
  format(round(x, digits), nsmall = digits, trim = TRUE)
}

fmt_p <- function(p) {
  if (is.na(p)) {
    return(NA_character_)
  }
  if (p < 0.001) {
    return("<0.001")
  }
  format(round(p, 3), nsmall = 3, trim = TRUE)
}

fmt_mean_sd <- function(x) {
  sprintf("%s (%s)", fmt_num(mean(x, na.rm = TRUE), 2), fmt_num(sd(x, na.rm = TRUE), 2))
}

cohen_d_abs <- function(x0, x1) {
  pooled_sd <- sqrt(
    ((length(x0) - 1) * var(x0) + (length(x1) - 1) * var(x1)) /
      (length(x0) + length(x1) - 2)
  )
  abs((mean(x0) - mean(x1)) / pooled_sd)
}

cronbach_alpha <- function(items) {
  items <- as.data.frame(items)
  items <- items[complete.cases(items), , drop = FALSE]
  k <- ncol(items)
  item_variances <- vapply(items, var, numeric(1), na.rm = TRUE)
  total_scores <- rowSums(items)
  k / (k - 1) * (1 - sum(item_variances) / var(total_scores))
}

# ---- Statistical helpers ----
# AUC confidence interval via a lightweight DeLong-style implementation.
auc_delong_ci <- function(labels, scores) {
  positives <- scores[labels == 1]
  negatives <- scores[labels == 0]

  psi <- outer(
    positives,
    negatives,
    function(x, y) ifelse(x > y, 1, ifelse(x < y, 0, 0.5))
  )

  auc <- mean(psi)
  v10 <- rowMeans(psi)
  v01 <- colMeans(psi)
  variance_auc <- var(v10) / length(v10) + var(v01) / length(v01)
  se_auc <- sqrt(variance_auc)
  ci <- auc + qnorm(c(0.025, 0.975)) * se_auc

  list(auc = auc, ci_lower = ci[1], ci_upper = ci[2], se = se_auc)
}

# Weighted closest-to-top-left rule used in the final analysis logic.
best_threshold_closest_topleft <- function(labels, scores) {
  unique_scores <- sort(unique(scores))
  thresholds <- c(
    unique_scores[1] - 0.5,
    head(unique_scores, -1) + diff(unique_scores) / 2,
    unique_scores[length(unique_scores)] + 0.5
  )

  prevalence <- mean(labels == 1)
  r_weight <- (1 - prevalence) / prevalence

  out <- data.frame(
    threshold = thresholds,
    sensitivity = NA_real_,
    specificity = NA_real_,
    tp = NA_integer_,
    fp = NA_integer_,
    fn = NA_integer_,
    tn = NA_integer_,
    score = NA_real_
  )

  for (i in seq_along(thresholds)) {
    predicted <- ifelse(scores >= thresholds[i], 1, 0)
    tp <- sum(predicted == 1 & labels == 1)
    fp <- sum(predicted == 1 & labels == 0)
    fn <- sum(predicted == 0 & labels == 1)
    tn <- sum(predicted == 0 & labels == 0)

    sensitivity <- tp / (tp + fn)
    specificity <- tn / (tn + fp)

    out$sensitivity[i] <- sensitivity
    out$specificity[i] <- specificity
    out$tp[i] <- tp
    out$fp[i] <- fp
    out$fn[i] <- fn
    out$tn[i] <- tn
    out$score[i] <- (1 - sensitivity)^2 + r_weight * (1 - specificity)^2
  }

  out[which.min(out$score), , drop = FALSE]
}

# Full ROC coordinates are exported so reviewers can inspect the curve if needed.
roc_points_table <- function(labels, scores) {
  unique_scores <- sort(unique(scores))
  thresholds <- c(
    unique_scores[1] - 0.5,
    head(unique_scores, -1) + diff(unique_scores) / 2,
    unique_scores[length(unique_scores)] + 0.5
  )

  out <- data.frame(
    threshold = thresholds,
    sensitivity = NA_real_,
    specificity = NA_real_,
    fpr = NA_real_,
    tpr = NA_real_
  )

  for (i in seq_along(thresholds)) {
    predicted <- ifelse(scores >= thresholds[i], 1, 0)
    tp <- sum(predicted == 1 & labels == 1)
    fp <- sum(predicted == 1 & labels == 0)
    fn <- sum(predicted == 0 & labels == 1)
    tn <- sum(predicted == 0 & labels == 0)

    sensitivity <- tp / (tp + fn)
    specificity <- tn / (tn + fp)

    out$sensitivity[i] <- sensitivity
    out$specificity[i] <- specificity
    out$fpr[i] <- 1 - specificity
    out$tpr[i] <- sensitivity
  }

  out[order(out$fpr, out$tpr), , drop = FALSE]
}

# ---- Table builders ----
build_continuous_row <- function(label, values, groups) {
  low_values <- values[groups == 0 & !is.na(values)]
  high_values <- values[groups == 1 & !is.na(values)]
  test_result <- t.test(low_values, high_values)

  data.frame(
    Factor = label,
    Category = "Mean (SD)",
    Low_to_Moderate = fmt_mean_sd(low_values),
    Severe = fmt_mean_sd(high_values),
    P_Value = fmt_p(test_result$p.value),
    Effect_Size = sprintf("Cohen's d = %s", fmt_num(cohen_d_abs(low_values, high_values), 2)),
    stringsAsFactors = FALSE
  )
}

build_categorical_rows <- function(label, values, groups, labels_map) {
  value_labels <- unname(labels_map[as.character(values)])
  tab <- table(value_labels, groups)
  chi <- suppressWarnings(chisq.test(tab))
  cramer_v <- sqrt(unname(chi$statistic) / sum(tab) / min(dim(tab) - 1))

  rows <- vector("list", nrow(tab))
  for (i in seq_len(nrow(tab))) {
    level_name <- rownames(tab)[i]
    level_total <- sum(tab[i, ])
    low_n <- tab[i, "0"]
    high_n <- tab[i, "1"]

    rows[[i]] <- data.frame(
      Factor = label,
      Category = level_name,
      Low_to_Moderate = sprintf("%s%% (n=%d)", fmt_num(100 * low_n / level_total, 2), low_n),
      Severe = sprintf("%s%% (n=%d)", fmt_num(100 * high_n / level_total, 2), high_n),
      P_Value = fmt_p(chi$p.value),
      Effect_Size = sprintf("Cramer's V = %s", fmt_num(cramer_v, 2)),
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}

# ---- Figure builders ----
plot_dendrogram <- function(hc, output_file) {
  jpeg(output_file, width = 3000, height = 1800, res = 300)
  plot(
    as.hclust(hc),
    labels = FALSE,
    hang = -1,
    main = "",
    sub = "",
    xlab = "",
    ylab = ""
  )
  rect.hclust(as.hclust(hc), k = 2, border = c("dodgerblue3", "darkorange2"))
  dev.off()
}

plot_histogram <- function(scores, groups, cutoff, output_file) {
  breaks <- pretty(range(scores, na.rm = TRUE), n = 25)
  blue_fill <- rgb(86 / 255, 180 / 255, 233 / 255, alpha = 0.65)
  orange_fill <- rgb(213 / 255, 94 / 255, 0 / 255, alpha = 0.65)

  hist_low <- hist(scores[groups == 0], breaks = breaks, plot = FALSE)
  hist_high <- hist(scores[groups == 1], breaks = breaks, plot = FALSE)
  ymax <- max(c(hist_low$counts, hist_high$counts))

  jpeg(output_file, width = 3000, height = 1800, res = 300)
  plot(
    hist_low,
    col = blue_fill,
    border = "white",
    xlab = "NQC total score",
    ylab = "Frequency",
    main = ""
  )
  plot(hist_high, col = orange_fill, border = "white", add = TRUE)
  abline(v = cutoff, lty = 2, lwd = 2)
  legend(
    "topright",
    fill = c(blue_fill, orange_fill),
    legend = c("Low-to-Moderate", "Severe"),
    bty = "n"
  )
  dev.off()
}

plot_roc_curve <- function(roc_points, auc_info, best_row, output_file) {
  if (grepl("\\.png$", output_file, ignore.case = TRUE)) {
    png(output_file, width = 2400, height = 1800, res = 300)
  } else if (grepl("\\.jpe?g$", output_file, ignore.case = TRUE)) {
    jpeg(output_file, width = 2400, height = 1800, res = 300)
  } else {
    stop("Unsupported ROC figure format. Use .png or .jpg/.jpeg")
  }
  par(mar = c(5, 5, 4, 2) + 0.1)
  plot(
    roc_points$fpr,
    roc_points$tpr,
    type = "s",
    lwd = 3,
    col = "firebrick3",
    xlim = c(0, 1),
    ylim = c(0, 1),
    xlab = "1 - Specificity",
    ylab = "Sensitivity",
    main = "Corrected ROC Curve for Severe Nomophobia Classification"
  )
  abline(0, 1, lty = 2, lwd = 2, col = "gray60")
  points(
    1 - best_row$specificity,
    best_row$sensitivity,
    pch = 19,
    cex = 1.4,
    col = "navy"
  )
  text(
    1 - best_row$specificity,
    best_row$sensitivity,
    labels = sprintf(
      " Cutoff = %s\n Sens = %s\n Spec = %s",
      fmt_num(best_row$threshold, 1),
      fmt_num(best_row$sensitivity, 3),
      fmt_num(best_row$specificity, 3)
    ),
    pos = 4,
    cex = 0.9,
    col = "navy"
  )
  legend(
    "bottomright",
    legend = c(
      sprintf("AUC = %s", fmt_num(auc_info$auc, 3)),
      sprintf(
        "95%% CI = %s-%s",
        fmt_num(auc_info$ci_lower, 4),
        fmt_num(auc_info$ci_upper, 4)
      )
    ),
    bty = "n",
    cex = 0.95
  )
  dev.off()
}

# ---- Data loading and column mapping ----
# Column positions come from the final SPSS file used for the publication.
raw_data <- read.spss(input_path, to.data.frame = TRUE, use.value.labels = FALSE)
numeric_data <- raw_data
numeric_data[] <- lapply(numeric_data, numify)

age <- numeric_data[[3]]
gender <- numeric_data[[4]]
uses_phone <- numeric_data[[5]]
own_phone <- numeric_data[[6]]
age_first_phone <- numeric_data[[7]]
nqc_items <- numeric_data[13:44]
staic_items <- numeric_data[45:64]

nomophobia_psychological <- numeric_data[["NomofobiaPsico"]]
nomophobia_social <- numeric_data[["NomofobiaSocial"]]
nomophobia_physiological <- numeric_data[["NomofobiaBio"]]
nomophobia_total <- numeric_data[["NomofobiaTotal"]]

# ---- Final analytical sample ----
# The paper uses only children aged 9-13 and excludes one clearly invalid all-4 response.
keep_age <- age %in% 9:13
initial_n <- nrow(numeric_data)
age_filter_n <- sum(keep_age)
outside_age_n <- initial_n - age_filter_n

age <- age[keep_age]
gender <- gender[keep_age]
uses_phone <- uses_phone[keep_age]
own_phone <- own_phone[keep_age]
age_first_phone <- age_first_phone[keep_age]
nqc_items <- nqc_items[keep_age, , drop = FALSE]
staic_items <- staic_items[keep_age, , drop = FALSE]
nomophobia_psychological <- nomophobia_psychological[keep_age]
nomophobia_social <- nomophobia_social[keep_age]
nomophobia_physiological <- nomophobia_physiological[keep_age]
nomophobia_total <- nomophobia_total[keep_age]

outlier_mask <- rowSums(nqc_items == 4, na.rm = TRUE) == 32
outlier_n <- sum(outlier_mask)

age <- age[!outlier_mask]
gender <- gender[!outlier_mask]
uses_phone <- uses_phone[!outlier_mask]
own_phone <- own_phone[!outlier_mask]
age_first_phone <- age_first_phone[!outlier_mask]
nqc_items <- nqc_items[!outlier_mask, , drop = FALSE]
staic_items <- staic_items[!outlier_mask, , drop = FALSE]
nomophobia_psychological <- nomophobia_psychological[!outlier_mask]
nomophobia_social <- nomophobia_social[!outlier_mask]
nomophobia_physiological <- nomophobia_physiological[!outlier_mask]
nomophobia_total <- nomophobia_total[!outlier_mask]

# ---- Derived measures ----
# STAIC state score is reconstructed from the 20 items using the scoring key used in the paper.
positive_staic_idx <- c(1, 4, 6, 8, 9, 10, 11, 13, 16, 18)
negative_staic_idx <- c(2, 3, 5, 7, 12, 14, 15, 17, 19, 20)

staic_state_anxiety <- rowSums(4 - staic_items[, positive_staic_idx, drop = FALSE], na.rm = TRUE) +
  rowSums(staic_items[, negative_staic_idx, drop = FALSE], na.rm = TRUE)

staic_scored_items <- staic_items
staic_scored_items[, positive_staic_idx] <- 4 - staic_scored_items[, positive_staic_idx]

time_since_phone <- ifelse(
  !is.na(age_first_phone) & age >= age_first_phone,
  age - age_first_phone,
  NA
)

gender_labels <- c("1" = "Girls", "2" = "Boys")
yes_no_labels <- c("1" = "Yes", "2" = "No")
# The SPSS file encodes 1 = Girls and 2 = Boys.
# Keeping the labels explicit here prevents the inversion that appeared in the published Table 4.

# ---- Table 1: sample description ----
table1 <- data.frame(
  Characteristic = c(
    "Age, years",
    "9 years",
    "10 years",
    "11 years",
    "12 years",
    "13 years",
    "Girls",
    "Boys",
    "Uses mobile phone (Yes)",
    "Uses mobile phone (No)",
    "Own phone (Yes)",
    "Own phone (No)",
    "Years with phone"
  ),
  Value = c(
    fmt_mean_sd(age),
    sprintf("%d (%.1f%%)", sum(age == 9), 100 * mean(age == 9)),
    sprintf("%d (%.1f%%)", sum(age == 10), 100 * mean(age == 10)),
    sprintf("%d (%.1f%%)", sum(age == 11), 100 * mean(age == 11)),
    sprintf("%d (%.1f%%)", sum(age == 12), 100 * mean(age == 12)),
    sprintf("%d (%.1f%%)", sum(age == 13), 100 * mean(age == 13)),
    sprintf("%d (%.1f%%)", sum(gender == 1), 100 * mean(gender == 1)),
    sprintf("%d (%.1f%%)", sum(gender == 2), 100 * mean(gender == 2)),
    sprintf("%d (%.1f%%)", sum(uses_phone == 1), 100 * mean(uses_phone == 1)),
    sprintf("%d (%.1f%%)", sum(uses_phone == 2), 100 * mean(uses_phone == 2)),
    sprintf("%d (%.1f%%)", sum(own_phone == 1), 100 * mean(own_phone == 1)),
    sprintf("%d (%.1f%%)", sum(own_phone == 2), 100 * mean(own_phone == 2)),
    fmt_mean_sd(time_since_phone[!is.na(time_since_phone)])
  ),
  stringsAsFactors = FALSE
)

# ---- Clustering ----
# The canonical analysis clusters the 32 NQC items, not the total NQC score.
hc <- agnes(nqc_items, diss = FALSE, metric = "euclidean", method = "complete")
raw_clusters <- cutree(as.hclust(hc), k = 2)
cluster_means <- tapply(nomophobia_total, raw_clusters, mean, na.rm = TRUE)
severe_cluster_code <- as.integer(names(which.max(cluster_means)))
cluster_is_severe <- ifelse(raw_clusters == severe_cluster_code, 1, 0)
cluster_label <- ifelse(cluster_is_severe == 1, "Severe Nomophobia", "Low-to-Moderate Nomophobia")

table2 <- data.frame(
  Cluster = c("Low-to-Moderate Nomophobia", "Severe Nomophobia"),
  N = c(sum(cluster_is_severe == 0), sum(cluster_is_severe == 1)),
  Mean_NQC = c(
    round(mean(nomophobia_total[cluster_is_severe == 0]), 2),
    round(mean(nomophobia_total[cluster_is_severe == 1]), 2)
  ),
  SD_NQC = c(
    round(sd(nomophobia_total[cluster_is_severe == 0]), 2),
    round(sd(nomophobia_total[cluster_is_severe == 1]), 2)
  ),
  Range = c(
    sprintf("%d-%d", min(nomophobia_total[cluster_is_severe == 0]), max(nomophobia_total[cluster_is_severe == 0])),
    sprintf("%d-%d", min(nomophobia_total[cluster_is_severe == 1]), max(nomophobia_total[cluster_is_severe == 1]))
  ),
  Percent_of_Sample = c(
    round(100 * mean(cluster_is_severe == 0), 2),
    round(100 * mean(cluster_is_severe == 1), 2)
  ),
  stringsAsFactors = FALSE
)

cluster_ttest <- t.test(nomophobia_total ~ cluster_label)
cluster_effect_size <- cohen_d_abs(
  nomophobia_total[cluster_is_severe == 0],
  nomophobia_total[cluster_is_severe == 1]
)

# Silhouette width is retained because it is reported as supporting evidence for k = 2.
silhouette_value <- mean(silhouette(ifelse(cluster_is_severe == 1, 2, 1), dist(nqc_items))[, 3])

# ---- ROC cutoff against the cluster-defined severe group ----
roc_best <- best_threshold_closest_topleft(cluster_is_severe, nomophobia_total)
roc_auc <- auc_delong_ci(cluster_is_severe, nomophobia_total)
roc_points <- roc_points_table(cluster_is_severe, nomophobia_total)
predicted_severe <- ifelse(nomophobia_total >= roc_best$threshold, 1, 0)

table3 <- data.frame(
  Cutoff = roc_best$threshold,
  TP = roc_best$tp,
  FP = roc_best$fp,
  FN = roc_best$fn,
  TN = roc_best$tn,
  Sensitivity = round(roc_best$sensitivity, 3),
  Specificity = round(roc_best$specificity, 3),
  Youden_J = round(roc_best$sensitivity + roc_best$specificity - 1, 3),
  AUC = round(roc_auc$auc, 3),
  AUC_CI_Lower = round(roc_auc$ci_lower, 4),
  AUC_CI_Upper = round(roc_auc$ci_upper, 4),
  Prevalence_N = sum(predicted_severe == 1),
  Prevalence_Pct = round(100 * mean(predicted_severe == 1), 2),
  stringsAsFactors = FALSE
)

# ---- Table 4: validation of the ROC-derived cutoff ----
table4_published <- rbind(
  build_continuous_row("Nomophobia - Total", nomophobia_total, predicted_severe),
  build_continuous_row("Nomophobia - Psychological Dimension", nomophobia_psychological, predicted_severe),
  build_continuous_row("Nomophobia - Social Dimension", nomophobia_social, predicted_severe),
  build_continuous_row("Nomophobia - Physiological Dimension", nomophobia_physiological, predicted_severe),
  build_continuous_row("STAIC State Anxiety", staic_state_anxiety, predicted_severe),
  build_categorical_rows("Gender", gender, predicted_severe, gender_labels)
)

gender_cutoff_table <- table(gender, predicted_severe)
gender_cutoff_test <- suppressWarnings(chisq.test(gender_cutoff_table))
gender_total_ttest <- t.test(nomophobia_total ~ factor(gender))
gender_cluster_table <- table(gender, cluster_is_severe)
gender_cluster_test <- suppressWarnings(chisq.test(gender_cluster_table))
staic_cutoff_ttest <- t.test(
  staic_state_anxiety[predicted_severe == 0],
  staic_state_anxiety[predicted_severe == 1]
)
time_with_phone_ttest <- t.test(
  time_since_phone[predicted_severe == 0],
  time_since_phone[predicted_severe == 1]
)

anxiety_correlation <- cor.test(nomophobia_total, staic_state_anxiety)

# ---- Compact machine-readable summary ----
main_results <- data.frame(
  Metric = c(
    "Analytical sample size",
    "Initial SPSS records",
    "Records outside age 9-13",
    "Records after age filter",
    "Invalid all-4 NQC response records",
    "NQC Cronbach alpha",
    "STAIC alpha raw item coding",
    "STAIC alpha scored item coding",
    "Age mean",
    "Age SD",
    "Silhouette width at k=2",
    "Low-to-Moderate cluster n",
    "Severe cluster n",
    "Low-to-Moderate cluster mean NQC",
    "Severe cluster mean NQC",
    "Cluster Welch t",
    "Cluster Welch df",
    "Cluster Cohen d",
    "Optimal ROC cutoff",
    "ROC AUC",
    "ROC AUC 95% CI lower",
    "ROC AUC 95% CI upper",
    "ROC sensitivity",
    "ROC specificity",
    "ROC Youden J",
    "Predicted severe n at cutoff",
    "Predicted severe percent at cutoff",
    "False negative percent among true severe",
    "False positive percent among true low-to-moderate",
    "Nomophobia total at cutoff, low-to-moderate mean",
    "Nomophobia total at cutoff, severe mean",
    "STAIC State Anxiety at cutoff, low-to-moderate mean",
    "STAIC State Anxiety at cutoff, severe mean",
    "STAIC cutoff Welch t",
    "STAIC cutoff Welch df",
    "STAIC cutoff Welch p",
    "Years with phone at cutoff, low-to-moderate mean",
    "Years with phone at cutoff, severe mean",
    "Years with phone cutoff Welch t",
    "Years with phone cutoff Welch df",
    "Years with phone cutoff Welch p",
    "Gender chi-square p for cutoff groups",
    "Gender chi-square p for cluster groups",
    "Gender Welch t p for total NQC",
    "Pearson r between NQC total and STAIC State Anxiety",
    "Pearson correlation p"
  ),
  Value = c(
    length(nomophobia_total),
    initial_n,
    outside_age_n,
    age_filter_n,
    outlier_n,
    round(cronbach_alpha(nqc_items), 4),
    round(cronbach_alpha(staic_items), 4),
    round(cronbach_alpha(staic_scored_items), 4),
    round(mean(age), 2),
    round(sd(age), 2),
    round(silhouette_value, 3),
    sum(cluster_is_severe == 0),
    sum(cluster_is_severe == 1),
    round(mean(nomophobia_total[cluster_is_severe == 0]), 2),
    round(mean(nomophobia_total[cluster_is_severe == 1]), 2),
    round(unname(cluster_ttest$statistic), 3),
    round(unname(cluster_ttest$parameter), 3),
    round(cluster_effect_size, 3),
    round(roc_best$threshold, 1),
    round(roc_auc$auc, 4),
    round(roc_auc$ci_lower, 4),
    round(roc_auc$ci_upper, 4),
    round(roc_best$sensitivity, 4),
    round(roc_best$specificity, 4),
    round(roc_best$sensitivity + roc_best$specificity - 1, 4),
    sum(predicted_severe == 1),
    round(100 * mean(predicted_severe == 1), 2),
    round(100 * roc_best$fn / (roc_best$tp + roc_best$fn), 2),
    round(100 * roc_best$fp / (roc_best$tn + roc_best$fp), 2),
    round(mean(nomophobia_total[predicted_severe == 0]), 2),
    round(mean(nomophobia_total[predicted_severe == 1]), 2),
    round(mean(staic_state_anxiety[predicted_severe == 0]), 2),
    round(mean(staic_state_anxiety[predicted_severe == 1]), 2),
    round(unname(staic_cutoff_ttest$statistic), 4),
    round(unname(staic_cutoff_ttest$parameter), 4),
    signif(staic_cutoff_ttest$p.value, 6),
    round(mean(time_since_phone[predicted_severe == 0], na.rm = TRUE), 2),
    round(mean(time_since_phone[predicted_severe == 1], na.rm = TRUE), 2),
    round(unname(time_with_phone_ttest$statistic), 4),
    round(unname(time_with_phone_ttest$parameter), 4),
    signif(time_with_phone_ttest$p.value, 6),
    signif(gender_cutoff_test$p.value, 6),
    signif(gender_cluster_test$p.value, 6),
    signif(gender_total_ttest$p.value, 6),
    round(unname(anxiety_correlation$estimate), 4),
    signif(anxiety_correlation$p.value, 6)
  ),
  stringsAsFactors = FALSE
)

# ---- Export corrected tables ----
write.csv(table1, file.path(tables_dir, "table1_demographics.csv"), row.names = FALSE)
write.csv(table2, file.path(tables_dir, "table2_clusters.csv"), row.names = FALSE)
write.csv(table3, file.path(tables_dir, "table3_roc.csv"), row.names = FALSE)
write.csv(table4_published, file.path(tables_dir, "table4_main.csv"), row.names = FALSE)
write.csv(main_results, file.path(tables_dir, "main_results_summary.csv"), row.names = FALSE)
write.csv(roc_points, file.path(tables_dir, "roc_curve_points.csv"), row.names = FALSE)

# ---- Export canonical figures ----
plot_dendrogram(hc, file.path(figures_dir, "figure1_cluster_dendrogram.jpg"))
plot_histogram(
  scores = nomophobia_total,
  groups = cluster_is_severe,
  cutoff = roc_best$threshold,
  output_file = file.path(figures_dir, "figure2_score_distribution.jpg")
)
plot_roc_curve(
  roc_points = roc_points,
  auc_info = roc_auc,
  best_row = roc_best,
  output_file = file.path(figures_dir, "roc_curve.png")
)
plot_roc_curve(
  roc_points = roc_points,
  auc_info = roc_auc,
  best_row = roc_best,
  output_file = file.path(figures_dir, "roc_curve.jpg")
)

# ---- Human-readable summary for quick verification ----
summary_lines <- c(
  "PRBM-532429 final reproducible results",
  sprintf("Analytical sample: %d", length(nomophobia_total)),
  sprintf(
    "Sample flow: initial=%d, outside age 9-13=%d, after age filter=%d, invalid all-4 NQC=%d, final=%d",
    initial_n,
    outside_age_n,
    age_filter_n,
    outlier_n,
    length(nomophobia_total)
  ),
  sprintf(
    "Reliability: NQC alpha=%s; STAIC raw alpha=%s; STAIC scored alpha=%s",
    fmt_num(cronbach_alpha(nqc_items), 3),
    fmt_num(cronbach_alpha(staic_items), 3),
    fmt_num(cronbach_alpha(staic_scored_items), 3)
  ),
  sprintf("Table 1 age mean (SD): %s", fmt_mean_sd(age)),
  sprintf(
    "Table 2 clusters: low-to-moderate n=%d, severe n=%d",
    sum(cluster_is_severe == 0),
    sum(cluster_is_severe == 1)
  ),
  sprintf(
    "Table 2 NQC means: low-to-moderate=%s, severe=%s",
    fmt_mean_sd(nomophobia_total[cluster_is_severe == 0]),
    fmt_mean_sd(nomophobia_total[cluster_is_severe == 1])
  ),
  sprintf(
    "Cluster test: t=%s, df=%s, p=%s, d=%s",
    fmt_num(unname(cluster_ttest$statistic), 3),
    fmt_num(unname(cluster_ttest$parameter), 3),
    fmt_p(cluster_ttest$p.value),
    fmt_num(cluster_effect_size, 3)
  ),
  sprintf("Silhouette width at k=2: %s", fmt_num(silhouette_value, 3)),
  sprintf(
    "Table 3 cutoff: %s, AUC=%s, 95%% CI [%s, %s], sensitivity=%s, specificity=%s",
    fmt_num(roc_best$threshold, 1),
    fmt_num(roc_auc$auc, 3),
    fmt_num(roc_auc$ci_lower, 4),
    fmt_num(roc_auc$ci_upper, 4),
    fmt_num(roc_best$sensitivity, 3),
    fmt_num(roc_best$specificity, 3)
  ),
  sprintf(
    "Confusion matrix: TP=%d, FP=%d, FN=%d, TN=%d",
    roc_best$tp,
    roc_best$fp,
    roc_best$fn,
    roc_best$tn
  ),
  sprintf(
    "Predicted severe at cutoff: %d (%s%%)",
    sum(predicted_severe == 1),
    fmt_num(100 * mean(predicted_severe == 1), 2)
  ),
  sprintf(
    "Table 4 total NQC by cutoff: low-to-moderate=%s, severe=%s",
    fmt_mean_sd(nomophobia_total[predicted_severe == 0]),
    fmt_mean_sd(nomophobia_total[predicted_severe == 1])
  ),
  sprintf(
    "Table 4 STAIC State Anxiety by cutoff: low-to-moderate=%s, severe=%s",
    fmt_mean_sd(staic_state_anxiety[predicted_severe == 0]),
    fmt_mean_sd(staic_state_anxiety[predicted_severe == 1])
  ),
  sprintf(
    "Table 4 STAIC comparison: t=%s, df=%s, p=%s",
    fmt_num(unname(staic_cutoff_ttest$statistic), 3),
    fmt_num(unname(staic_cutoff_ttest$parameter), 3),
    fmt_p(staic_cutoff_ttest$p.value)
  ),
  sprintf(
    "Time with phone by cutoff: low-to-moderate=%s, severe=%s",
    fmt_mean_sd(time_since_phone[predicted_severe == 0 & !is.na(time_since_phone)]),
    fmt_mean_sd(time_since_phone[predicted_severe == 1 & !is.na(time_since_phone)])
  ),
  sprintf(
    "Gender cutoff comparison p=%s; gender total-score Welch t p=%s; gender cluster comparison p=%s",
    fmt_p(gender_cutoff_test$p.value),
    fmt_p(gender_total_ttest$p.value),
    fmt_p(gender_cluster_test$p.value)
  ),
  sprintf(
    "Correlation NQC total vs STAIC State Anxiety: r=%s, p=%s",
    fmt_num(unname(anxiety_correlation$estimate), 3),
    fmt_p(anxiety_correlation$p.value)
  ),
  "Canonical files: results/tables/, results/figures/, docs/PRBM_532429_audit.md",
  "Important note: the published sample flow omits 79 records outside age 9-13 before the final outlier exclusion.",
  "Important note: the published STAIC alpha matches raw item coding; the scored/reverse-coded STAIC alpha is 0.732.",
  "Important note: Table 2 title and Figure 1 caption in the published PDF incorrectly say clustering on total NQC scores.",
  "Important note: Table 3 in the published PDF needs a corrected AUC confidence interval and note.",
  "Important note: published Table 3 reports Youden 0.868, but the canonical exact value is 0.8674 (0.867 after rounding).",
  "Important note: the published Anxiety Associations text reports t=-2.36; the canonical STAIC comparison is t=-2.410, df=59.195, p=0.019.",
  "Important note: Table 4 in the published PDF should be replaced in full, not lightly edited."
)

writeLines(summary_lines, file.path(output_dir, "reproducible_results_summary.txt"))

cat(paste(summary_lines, collapse = "\n"), "\n")

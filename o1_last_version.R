##############################################################################
# Enhanced R Script for Nomophobia Analysis
# Date: 07-Mar-2025
# Description:
#  - Reads prepared data from an SPSS file.
#  - Cleans and manipulates data (e.g., STAI-C scoring, outlier removal, 
#    computing derived variables).
#  - Performs several analyses: hierarchical clustering, ROC analysis, 
#    t-tests, factor analysis, LASSO/Ridge, and causal mediation.
#  - Improves code structure, clarity, and maintainability.
##############################################################################

# 0. Load Required Packages --------------------------------------------------
# Use "requireNamespace()" checks if needed. Below we assume they are installed.
library(haven)       # For reading SPSS files (.sav)
library(cluster)     # For hierarchical clustering (agnes)
library(factoextra)  # For dendrogram visualization
library(pROC)        # For ROC curve analysis
library(dplyr)       # For data manipulation
library(ggplot2)     # For plotting
library(epitools)    # For odds ratios in categorical analysis
library(flextable)   # For publication-ready tables
library(psych)       # For reliability and factor analysis
library(mediation)   # For causal mediation
library(glmnet)      # For Lasso and Ridge

# 1. Clear Environment and Set Seed -----------------------------------------
rm(list = ls())       # Clear everything to ensure reproducibility
set.seed(123)

##############################################################################
# 2. Data Import and Initial Preparation -------------------------------------
##############################################################################
cat("Reading and preparing data...\n")

# Read your SPSS data
datos_preparada <- read_sav("./datos/Nomofobia N1233 Preparada.sav")

# Filter to keep only children within ages 9-13
datos_preparada <- datos_preparada %>%
  filter(`¿Cuántosañostienes` %in% 9:13)

# STAI-C State Anxiety Scoring -----------------------------------------------
# Positive & negative items are reversed/scored differently
positive_items <- c(
  "@1Mesientocalmado", "@4Meencuentrodescansado", "@6Estoyrelajado",
  "@8Meencuentrosatisfecho", "@9Mesientofeliz", "@10Mesientoseguro",
  "@11Meencuentrobien", "@13Mesientoagradable", "@16Mesientoanimoso",
  "@18Meencuentroalegre"
)

negative_items <- c(
  "@2Meencuentroinquieto", "@3Mesientonervioso", "@5Tengomiedo",
  "@7Estoypreocupado", "@12Mesientomolesto", "@14Meencuentroatemorizado",
  "@15Meencuentroconfuso", "@17Mesientoangustiado", "@19Meencuentrocontrariado",
  "@20Mesientotriste"
)

# Sum all reversed positive items & negative items
datos_preparada$AAnsiedad <- rowSums(4 - datos_preparada[, positive_items], na.rm = TRUE)
datos_preparada$BAnsiedad <- rowSums(datos_preparada[, negative_items], na.rm = TRUE)
datos_preparada$Ansiedad  <- datos_preparada$AAnsiedad + datos_preparada$BAnsiedad

# Remove an identified outlier: child who answered all "4"s on the NQC scale
nqc_items <- names(datos_preparada)[grep("^@[0-9]+", names(datos_preparada))][1:32]
datos_preparada <- datos_preparada %>%
  filter(rowSums(across(all_of(nqc_items), ~ . == 4)) != length(nqc_items))

cat("Current sample size after outlier removal:", nrow(datos_preparada), "\n\n")

# Compute Time_Since_Phone based on age minus age at phone acquisition
datos_preparada <- datos_preparada %>%
  mutate(
    Time_Since_Phone = ifelse(
      !is.na(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`) & 
        (`¿Cuántosañostienes` >= `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`),
      `¿Cuántosañostienes` - `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`,
      NA
    )
  )

# Compute Mean_Family_Love grouped by school and course
datos_preparada <- datos_preparada %>%
  group_by(`¿Cuálestucolegiooinstituto`, PorCurso) %>%
  mutate(Mean_Family_Love = mean(`Larelaciónquemantienescontufamilialaconsideras`, na.rm = TRUE)) %>%
  ungroup()

# Isolate Nomophobia items (columns 13 to 44 in your data)
datos_nomofobia <- datos_preparada[, 13:44]

##############################################################################
# 3. Hierarchical Clustering
##############################################################################
cat("Performing hierarchical clustering (complete linkage on NQC items)...\n")

hc <- agnes(x = datos_nomofobia, diss = FALSE, metric = "euclidean", method = "complete")
datos_preparada$hc_cluster <- cutree(hc, k = 2)

# Visualize the dendrogram and save output
p_dendro <- fviz_dend(
  hc, 
  k        = 2,
  k_colors = c("#56B4E9", "#D55E00"),
  show_labels = FALSE,
  rect     = TRUE
) + labs(title = "Hierarchical Clustering Dendrogram")

ggsave("./dendrogram_highres.png", p_dendro, dpi = 600, width = 16, height = 6)

##############################################################################
# 4. Cluster Summaries & T-test
##############################################################################
cat("Analyzing cluster summaries...\n")

cluster_summary <- datos_preparada %>%
  group_by(hc_cluster) %>%
  summarise(
    N              = n(),
    Mean_Nomophobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomophobia   = sd(NomofobiaTotal, na.rm = TRUE),
    Min_Nomophobia  = min(NomofobiaTotal, na.rm = TRUE),
    Max_Nomophobia  = max(NomofobiaTotal, na.rm = TRUE),
    .groups         = "drop"
  ) %>%
  mutate(Percentage = round(N / sum(N) * 100, 2))

print(cluster_summary)
cat("\n")

# T-test and Cohen's d between the 2 clusters on NomofobiaTotal
t_test   <- t.test(NomofobiaTotal ~ hc_cluster, data = datos_preparada)
mean_diff <- diff(t_test$estimate)

# Compute pooled SD for Cohen's d
sd_pooled <- sqrt(
  ((sum(datos_preparada$hc_cluster == 1) - 1) * 
     var(datos_preparada$NomofobiaTotal[datos_preparada$hc_cluster == 1]) +
     (sum(datos_preparada$hc_cluster == 2) - 1) * 
     var(datos_preparada$NomofobiaTotal[datos_preparada$hc_cluster == 2])) /
    (sum(datos_preparada$hc_cluster == 1) + 
       sum(datos_preparada$hc_cluster == 2) - 2)
)
cohen_d <- abs(mean_diff / sd_pooled)

cat("T-test between clusters (NomofobiaTotal):\n")
cat("t =", round(t_test$statistic, 3),
    ", df =", round(t_test$parameter, 3),
    ", p-value =", format.pval(t_test$p.value, digits = 3), "\n")
cat("Cohen's d =", round(cohen_d, 3), "\n\n")

##############################################################################
# 5. ROC Analysis
##############################################################################
cat("Performing ROC analysis...\n")

# Define cluster=2 as "High Nomophobia"
datos_preparada$NomophobiaHigh <- ifelse(datos_preparada$hc_cluster == 2, 1, 0)

roc_result   <- roc(
  response   = datos_preparada$NomophobiaHigh,
  predictor  = datos_preparada$NomofobiaTotal,
  direction  = "<",  
  plot       = FALSE
)

auc_value  <- auc(roc_result)
ci_auc     <- ci.auc(roc_result)

# Determine best threshold
best_coords  <- coords(
  roc_result,
  x             = "best",
  best.method   = "closest.topleft",
  best.weights  = c(1, cluster_summary$Percentage[2] / 100),
  transpose     = FALSE
)

cutoff_optimal <- as.numeric(best_coords["threshold"])
sensitivity    <- as.numeric(best_coords["sensitivity"])
specificity    <- as.numeric(best_coords["specificity"])
n_above_cutoff <- sum(datos_preparada$NomofobiaTotal >= cutoff_optimal, na.rm = TRUE)
pct_above_cutoff <- round(n_above_cutoff / nrow(datos_preparada) * 100, 2)

cat("ROC Analysis Results:\n")
cat("AUC =", round(auc_value, 3),
    ", 95% CI: [", round(ci_auc[1], 4), "-", round(ci_auc[3], 4), "]\n")
cat("Optimal Cutoff =", cutoff_optimal, "\n")
cat("Sensitivity =", round(sensitivity, 3),
    ", Specificity =", round(specificity, 3), "\n")
cat("Youden's Index =", round(sensitivity + specificity - 1, 3), "\n")
cat("Prevalence above cutoff:", n_above_cutoff, "children (", pct_above_cutoff, "%)\n\n")

# Create confusion matrix
datos_preparada$NomophobiaPred <- factor(
  ifelse(datos_preparada$NomofobiaTotal >= cutoff_optimal, 1, 0),
  levels = c("0", "1")
)
conf_matrix <- table(
  Predicted = datos_preparada$NomophobiaPred,
  Actual    = datos_preparada$NomophobiaHigh
)
cat("Confusion Matrix:\n")
print(conf_matrix)
cat("\n")

##############################################################################
# 6. Histogram Visualization
##############################################################################
cat("Visualizing Nomophobia distributions...\n")

p_hist <- ggplot(datos_preparada, aes(x = NomofobiaTotal, fill = as.factor(hc_cluster))) +
  geom_histogram(position = "identity", alpha = 0.7, bins = 25) +
  scale_fill_manual(
    name   = "Cluster",
    values = c("#56B4E9", "#D55E00"),
    labels = c("Low-to-Moderate", "Severe")
  ) +
  geom_vline(xintercept = cutoff_optimal, color = "black", linetype = "dashed", linewidth = 1) +
  labs(
    title = "Distribution of Nomophobia Scores by Cluster",
    x     = "Total Nomophobia Score",
    y     = "Frequency"
  ) +
  theme_minimal()

ggsave("./histogram_highres.png", p_hist, dpi = 600, width = 16, height = 6)

##############################################################################
# 7. Validation Analysis (Continuous & Categorical)
##############################################################################
cat("Validation Analysis: comparing Low vs. High Nomophobia groups...\n")

analyze_continuous <- function(data, var, group_var) {
  group1 <- data[[var]][data[[group_var]] == "0" & !is.na(data[[var]])]
  group2 <- data[[var]][data[[group_var]] == "1" & !is.na(data[[var]])]
  
  if (length(group1) > 1 && length(group2) > 1) {
    t_test <- t.test(group1, group2)
    sd_pool <- sqrt(
      ((length(group1) - 1) * var(group1) +
         (length(group2) - 1) * var(group2)) /
        (length(group1) + length(group2) - 2)
    )
    cohen_d <- (mean(group1) - mean(group2)) / sd_pool
    
    data.frame(
      Variable     = var,
      Category     = "",
      Low_Mean_SD  = paste0(round(mean(group1), 2), " (", round(sd(group1), 2), ")"),
      High_Mean_SD = paste0(round(mean(group2), 2), " (", round(sd(group2), 2), ")"),
      P_Value      = ifelse(t_test$p.value < 0.001, "<0.001", round(t_test$p.value, 3)),
      Effect_Size  = paste("Cohen's d =", round(cohen_d, 2))
    )
  } else {
    data.frame(
      Variable     = var,
      Category     = "",
      Low_Mean_SD  = "Insufficient data",
      High_Mean_SD = "Insufficient data",
      P_Value      = "NA",
      Effect_Size  = "NA"
    )
  }
}

analyze_categorical <- function(data, var, group_var) {
  valid_data <- data[!is.na(data[[var]]), ]
  tab <- table(valid_data[[var]], valid_data[[group_var]])
  
  if (all(dim(tab) >= 2) && all(rowSums(tab) > 0)) {
    chi_test <- chisq.test(tab)
    data.frame(
      Variable     = var,
      Category     = rownames(tab),
      Low_Mean_SD  = paste0(
        round(tab[, 1] / rowSums(tab) * 100, 2), "% (", tab[, 1], ")"
      ),
      High_Mean_SD = paste0(
        round(tab[, 2] / rowSums(tab) * 100, 2), "% (", tab[, 2], ")"
      ),
      P_Value      = ifelse(chi_test$p.value < 0.001, "<0.001", round(chi_test$p.value, 3)),
      Effect_Size  = "Chi-square test"
    )
  } else {
    data.frame(
      Variable     = var,
      Category     = "NA",
      Low_Mean_SD  = "Insufficient data",
      High_Mean_SD = "Insufficient data",
      P_Value      = "NA",
      Effect_Size  = "NA"
    )
  }
}

# Define the variables you'll analyze
continuous_vars  <- c("NomofobiaPsico", "NomofobiaSocial", "NomofobiaBio", "NomofobiaTotal", "Ansiedad")
categorical_vars <- c("Señalaunaopciónsobretusexo")

# Run both analyses
continuous_results  <- do.call(
  rbind,
  lapply(continuous_vars, analyze_continuous, data = datos_preparada, group_var = "NomophobiaPred")
)
categorical_results <- do.call(
  rbind,
  lapply(categorical_vars, analyze_categorical, data = datos_preparada, group_var = "NomophobiaPred")
)

validation_table <- rbind(continuous_results, categorical_results)
print(validation_table)
cat("\n")

# Create a flextable and save to Word
formatted_table <- flextable(validation_table) %>%
  set_header_labels(
    Variable     = "Factor",
    Category     = "Category",
    Low_Mean_SD  = "Low Nomophobia",
    High_Mean_SD = "High Nomophobia",
    P_Value      = "p-value",
    Effect_Size  = "Effect Size"
  ) %>%
  merge_v(j = "Variable") %>%
  align(align = "center", part = "all") %>%
  autofit() %>%
  theme_booktabs()

save_as_docx(formatted_table, path = "validation_table_corrected.docx")

##############################################################################
# 8. Data Exploration and Quality Checks
##############################################################################
cat("Data Quality Exploration:\n")

key_vars <- c(
  "¿Cuántosañostienes", "NomofobiaTotal", "Ansiedad", "¿Usasunteléfo2móvil",
  "Time_Since_Phone", "Larelaciónquemantienescontufamilialaconsideras",
  "¿Hasfumadoalgunavez", "¿Hasbebidoalcoholalgunavez", "Mean_Family_Love"
)

cat("Summary of Key Variables:\n")
print(summary(datos_preparada[, key_vars]))

cat("Missing Values:\n")
print(colSums(is.na(datos_preparada[, key_vars])))

cat("Non-Users with High Nomophobia (> 103.5):\n")
non_users_high <- datos_preparada %>%
  filter(`¿Usasunteléfo2móvil` == 2 & NomofobiaTotal > 103.5)
print(non_users_high[, key_vars])

cat("Cronbach's Alpha (Reliability):\n")
cat("NQC Reliability:", alpha(datos_nomofobia)$total$raw_alpha, "\n")
cat("Anxiety Reliability:", alpha(datos_preparada[, c(positive_items, negative_items)])$total$raw_alpha, "\n\n")

##############################################################################
# 9. Explore Phone Use Patterns
##############################################################################
cat("Exploring Phone Use Patterns...\n")

when_var <- "¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca"
what_var <- "Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla"
available_vars <- c(when_var, what_var)

cat("Phone use variables:", paste(available_vars, collapse = ", "), "\n")

# Analyze phone usage categories vs. Nomophobia
use_pattern_results <- lapply(available_vars, analyze_categorical, data = datos_preparada, group_var = "NomophobiaPred")
use_pattern_table   <- do.call(rbind, use_pattern_results)

cat("Phone Use Patterns vs. Nomophobia:\n")
print(use_pattern_table)
cat("\n")

# Example of creating violin plots for significant phone use variables
sig_vars <- unique(use_pattern_table$Variable[
  use_pattern_table$P_Value < 0.05 | use_pattern_table$P_Value == "<0.001"
])

for (var in sig_vars) {
  p <- ggplot(datos_preparada, aes(x = factor(!!sym(var)), y = NomofobiaTotal)) +
    geom_violin() +
    geom_boxplot(width = 0.1) +
    labs(
      title = paste("Nomophobia by", var),
      x     = var, 
      y     = "NomofobiaTotal"
    ) +
    theme_minimal()
  file_name <- paste0("./nomofobia_by_", gsub("[¿¡]", "", var), ".png")
  ggsave(file_name, p, dpi = 600, width = 10, height = 6)
}

##############################################################################
# 10. Enhanced Exploratory Analysis (Plots)
##############################################################################
cat("Generating additional exploratory plots...\n")

cat("Nomofobia Evolution by Age:\n")
age_nomofobia <- datos_preparada %>%
  group_by(`¿Cuántosañostienes`) %>%
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomofobia   = sd(NomofobiaTotal, na.rm = TRUE),
    N              = n(),
    .groups        = "drop"
  )

p_age <- ggplot(age_nomofobia, aes(x = `¿Cuántosañostienes`, y = Mean_Nomofobia)) +
  geom_line(color = "blue") + 
  geom_point(size = 3, color = "blue") +
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia / sqrt(N),
      ymax = Mean_Nomofobia + SD_Nomofobia / sqrt(N)
    ), 
    width = 0.2
  ) +
  labs(
    title = "Nomophobia Evolution by Age",
    x     = "Age (Years)",
    y     = "Mean Nomophobia Score"
  ) +
  theme_minimal()

ggsave("./nomofobia_by_age.png", p_age, dpi = 600, width = 10, height = 6)

cat("Nomofobia by Time Since Phone Use:\n")
time_nomofobia <- datos_preparada %>%
  filter(!is.na(Time_Since_Phone) & Time_Since_Phone >= 0 & Time_Since_Phone <= 6) %>%
  group_by(Time_Since_Phone) %>%
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomofobia   = sd(NomofobiaTotal, na.rm = TRUE),
    N              = n(),
    .groups        = "drop"
  ) %>%
  filter(N >= 4)

p_time <- ggplot(time_nomofobia, aes(x = Time_Since_Phone, y = Mean_Nomofobia)) +
  geom_line(color = "green") +
  geom_point(size = 3, color = "green") +
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia / sqrt(N),
      ymax = Mean_Nomofobia + SD_Nomofobia / sqrt(N)
    ),
    width = 0.2
  ) +
  labs(
    title = "Nomofobia by Time Since Phone Use",
    x     = "Years Since Phone Acquisition",
    y     = "Mean Nomophobia Score"
  ) +
  theme_minimal()

ggsave("./nomofobia_by_time.png", p_time, dpi = 600, width = 10, height = 6)

cat("Nomofobia by Age of First Phone Use:\n")
age_first_phone_nomofobia <- datos_preparada %>%
  filter(!is.na(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`)) %>%
  group_by(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`) %>%
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomofobia   = sd(NomofobiaTotal, na.rm = TRUE),
    N              = n(),
    .groups        = "drop"
  ) %>%
  filter(N >= 5)

p_first_use <- ggplot(age_first_phone_nomofobia, aes(
  x = `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`,
  y = Mean_Nomofobia
)) +
  geom_line(color = "purple") +
  geom_point(size = 3, color = "purple") +
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia / sqrt(N),
      ymax = Mean_Nomofobia + SD_Nomofobia / sqrt(N)
    ),
    width = 0.2
  ) +
  labs(
    title = "Nomofobia by Age of First Phone Use",
    x     = "Age of First Phone Use (Years)",
    y     = "Mean Nomophobia Score"
  ) +
  theme_minimal()

ggsave("./nomofobia_by_first_use.png", p_first_use, dpi = 600, width = 10, height = 6)

cat("Nomofobia by School:\n")
school_nomofobia <- datos_preparada %>%
  group_by(`¿Cuálestucolegiooinstituto`) %>%
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomofobia   = sd(NomofobiaTotal, na.rm = TRUE),
    N              = n(),
    Severe_Pct     = mean(NomofobiaTotal > cutoff_optimal, na.rm = TRUE) * 100,
    .groups        = "drop"
  ) %>%
  filter(N >= 10)

p_school <- ggplot(school_nomofobia, aes(
  x = reorder(`¿Cuálestucolegiooinstituto`, Mean_Nomofobia),
  y = Mean_Nomofobia
)) +
  geom_bar(stat = "identity", fill = "orange", alpha = 0.7) +
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia / sqrt(N),
      ymax = Mean_Nomofobia + SD_Nomofobia / sqrt(N)
    ),
    width = 0.2
  ) +
  coord_flip() +
  labs(
    title = "Nomofobia by School",
    x     = "School",
    y     = "Mean Nomophobia Score"
  ) +
  theme_minimal()

ggsave("./nomofobia_by_school.png", p_school, dpi = 600, width = 12, height = 8)

##############################################################################
# 11. Exploratory Factor Analysis (7 Dimensions)
##############################################################################
cat("Performing a 7-factor exploratory factor analysis on NQC items...\n")

efa_7 <- fa(datos_nomofobia, nfactors = 7, fm = "ml", rotate = "varimax")

cat("Scree Plot:\n")
scree(datos_nomofobia, factors = TRUE, pc = FALSE)

cat("EFA (7 Factors): Factor Loadings\n")
print(efa_7$loadings, cutoff = 0.3)
cat("Cumulative Variance Explained:",
    efa_7$Vaccounted["Cumulative Var", "ML7"] * 100, "%\n\n")

# Save factor scores in the main data frame
datos_preparada <- cbind(datos_preparada, efa_7$scores)
colnames(datos_preparada)[(ncol(datos_preparada) - 6):ncol(datos_preparada)] <- paste0("Factor_", 1:7)

# Create a 7-Factor total composite
datos_preparada$Nomofobia_7F <- rowSums(datos_preparada[, paste0("Factor_", 1:7)])

# Define a 75th-percentile cutoff
cutoff_7F <- quantile(datos_preparada$Nomofobia_7F, 0.75, na.rm = TRUE)
cat("7-Factor Composite Cutoff (75th Percentile):", cutoff_7F, "\n")
datos_preparada$NomophobiaHigh_7F <- ifelse(datos_preparada$Nomofobia_7F >= cutoff_7F, 1, 0)

##############################################################################
# 12. Regression Models with 7-Factor Composite
##############################################################################
cat("Building regression model on 7-Factor Composite...\n")

# Predictors with backticks for formula usage
predictors <- c(
  "Ansiedad",
  "`¿Cuántosañostienes`",
  "Time_Since_Phone",
  "`Señalaunaopciónsobretusexo`",
  "`¿Cuálestucolegiooinstituto`",
  "`Larelaciónquemantienescontufamilialaconsideras`",
  "`¿Hasfumadoalgunavez`",
  "`¿Hasbebidoalcoholalgunavez`",
  "Mean_Family_Love"
)

# Add significant phone use variables if p < 0.05
sig_use_vars <- unique(
  use_pattern_table$Variable[
    use_pattern_table$P_Value < 0.05 |
      use_pattern_table$P_Value == "<0.001"
  ]
)
if (length(sig_use_vars) > 0) {
  predictors <- c(predictors, paste0("`", sig_use_vars, "`"))
  cat("Added significant phone use variables to predictors:", paste(sig_use_vars, collapse = ", "), "\n")
}

cat("Final predictors for regression:\n")
print(predictors)
cat("\n")

cat("Fitting LM to predict Nomofobia_7F...\n")
formula_7F <- as.formula(
  paste("Nomofobia_7F ~", paste(predictors, collapse = " + "))
)
model_7F <- lm(formula_7F, data = datos_preparada)

cat("Regression Model Summary:\n")
print(summary(model_7F))
cat("\n")

##############################################################################
# 13. Lasso and Ridge Regression
##############################################################################
cat("Performing LASSO and Ridge Regression for feature selection...\n")

# Strip backticks for data reference in dplyr::select()
vars_to_select <- gsub("`", "", predictors)

# Create a no-NA subset
datos_complete <- datos_preparada %>%
  dplyr::select(Nomofobia_7F, all_of(vars_to_select)) %>%
  na.omit()

X <- model.matrix(Nomofobia_7F ~ ., data = datos_complete)[, -1]  # remove intercept column
y <- datos_complete$Nomofobia_7F

# LASSO (alpha=1)
lasso_model <- cv.glmnet(X, y, alpha = 1, nfolds = 10)
cat("Lasso Model (Best Lambda):", lasso_model$lambda.min, "\n")
lasso_coef <- coef(lasso_model, s = "lambda.min")
cat("Lasso Coefficients:\n")
print(lasso_coef)
cat("\n")

# RIDGE (alpha=0)
ridge_model <- cv.glmnet(X, y, alpha = 0, nfolds = 10)
cat("Ridge Model (Best Lambda):", ridge_model$lambda.min, "\n")
ridge_coef <- coef(ridge_model, s = "lambda.min")
cat("Ridge Coefficients:\n")
print(ridge_coef)
cat("\n")

##############################################################################
# 14. Causal Mediation Analysis
##############################################################################
cat("Causal Mediation Analysis: Time_Since_Phone as mediator...\n")

# Ensure columns used in the formula match exactly
med_formula <- as.formula(
  "Time_Since_Phone ~ `¿Cuántosañostienes` + `¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca` + `Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla`"
)

# Mediator model
med_model <- lm(med_formula, data = datos_preparada)
cat("Mediator Model Summary:\n")
print(summary(med_model))
cat("\n")

# Outcome model reusing the 7-Factor formula
out_formula <- formula_7F
out_model   <- lm(out_formula, data = datos_preparada)
cat("Outcome Model Summary:\n")
print(summary(out_model))
cat("\n")

cat("Running mediation via 'mediate()' from the 'mediation' package...\n")
med_analysis <- mediation::mediate(
  model.m   = med_model,
  model.y   = out_model,
  treat     = "¿Cuántosañostienes",      # must match exactly
  mediator  = "Time_Since_Phone",
  boot      = TRUE,
  sims      = 1000
)
cat("Mediation Analysis Results:\n")
print(summary(med_analysis))
cat("\n")

##############################################################################
# End of Script
##############################################################################
cat("All analyses complete.\n")
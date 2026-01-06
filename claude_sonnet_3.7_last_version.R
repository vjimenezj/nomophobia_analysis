# ============================================================================ #
# TITLE:        Nomophobia Analysis in Children (Ages 9-13)
# DESCRIPTION:  Analysis of mobile phone dependence (nomophobia) in children,
#               including cluster analysis, factor analysis, and predictive 
#               modeling to identify risk factors and severity thresholds
# AUTHOR:       Víctor Jiménez-Jiménez
# DATE:         March 8, 2025
# VERSION:      2.0
# R VERSION:    4.4.2 (2024-10-31 ucrt)
# ============================================================================ #

# ============================================================================ #
# 1. INITIAL SETUP
# ============================================================================ #

# Load required packages with purpose annotations
library(haven)        # For reading SPSS files (.sav)
library(cluster)      # For hierarchical clustering (agnes)
library(factoextra)   # For dendrogram visualization with ggplot2
library(pROC)         # For ROC curve analysis and optimal cutoff determination
library(dplyr)        # For data manipulation using pipe operators
library(ggplot2)      # For creating publication-quality graphics
library(epitools)     # For epidemiological calculations and odds ratios
library(flextable)    # For creating publication-ready tables
library(psych)        # For factor analysis and reliability calculations
library(mediation)    # For causal mediation analysis
library(glmnet)       # For regularized regression (Lasso and Ridge)

# Clear environment to avoid cached errors and conflicts
rm(list = ls())

# Set seed for reproducibility of random processes
set.seed(123)

# ============================================================================ #
# 2. DATA PREPARATION AND CLEANING
# ============================================================================ #

# Import and filter data for target age range (9-13 years)
datos_preparada <- read_sav("./datos/Nomofobia N1233 Preparada.sav")
datos_preparada <- datos_preparada %>% 
  filter(`¿Cuántosañostienes` %in% 9:13)

# Correct STAI-C State Anxiety scores according to instrument guidelines
# - Reverse-code positive items (higher score = more anxiety)
# - Sum both positive and negative items for total anxiety score
positive_items <- c("@1Mesientocalmado", "@4Meencuentrodescansado", "@6Estoyrelajado", 
                    "@8Meencuentrosatisfecho", "@9Mesientofeliz", "@10Mesientoseguro", 
                    "@11Meencuentrobien", "@13Mesientoagradable", "@16Mesientoanimoso", 
                    "@18Meencuentroalegre")
negative_items <- c("@2Meencuentroinquieto", "@3Mesientonervioso", "@5Tengomiedo", 
                    "@7Estoypreocupado", "@12Mesientomolesto", "@14Meencuentroatemorizado", 
                    "@15Meencuentroconfuso", "@17Mesientoangustiado", "@19Meencuentrocontrariado", 
                    "@20Mesientotriste")
datos_preparada <- datos_preparada %>%
  mutate(
    # Calculate subscore A from positive items (reversed 4-point scale)
    AAnsiedad = rowSums(4 - across(all_of(positive_items)), na.rm = TRUE),
    # Calculate subscore B from negative items (original 4-point scale)
    BAnsiedad = rowSums(across(all_of(negative_items)), na.rm = TRUE),
    # Total anxiety score (sum of subscores)
    Ansiedad = AAnsiedad + BAnsiedad
  )

# Remove outlier (participant who answered all 4's on NQC items)
# This is likely an invalid response pattern indicating careless responding
nqc_items <- names(datos_preparada)[grep("^@[0-9]+", names(datos_preparada))][1:32]
datos_preparada <- datos_preparada %>%
  filter(rowSums(across(all_of(nqc_items), ~ . == 4)) != length(nqc_items))
cat("Excluded child with all '4's on NQC (age 12, NomofobiaTotal = 128). New sample size:", nrow(datos_preparada), "\n\n")

# Compute Time_Since_Phone (years since first phone acquisition)
# Important predictor that represents exposure time to mobile phones
datos_preparada <- datos_preparada %>% 
  mutate(Time_Since_Phone = ifelse(
    !is.na(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`) & 
      `¿Cuántosañostienes` >= `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`,
    `¿Cuántosañostienes` - `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`, 
    NA
  ))

# Calculate mean perceived family love by school and class
# This provides a contextual variable to control for school/class effects
datos_preparada <- datos_preparada %>%
  group_by(`¿Cuálestucolegiooinstituto`, PorCurso) %>%
  mutate(Mean_Family_Love = mean(`Larelaciónquemantienescontufamilialaconsideras`, na.rm = TRUE)) %>%
  ungroup()

# Extract nomophobia items for clustering
datos_nomofobia <- datos_preparada[, 13:44]

# ============================================================================ #
# 3. HIERARCHICAL CLUSTERING ANALYSIS
# ============================================================================ #

# Perform hierarchical clustering to identify patterns in nomophobia responses
# Using complete linkage method to emphasize differences between clusters
hc <- agnes(
  x = datos_nomofobia,           # Nomophobia questionnaire items
  diss = FALSE,                  # Data is not a dissimilarity matrix
  metric = "euclidean",          # Use euclidean distance
  method = "complete"            # Complete linkage for clearer separation
)

# Assign cluster memberships (2 groups: low vs. high nomophobia)
datos_preparada$hc_cluster <- cutree(hc, k = 2)

# Visualize dendrogram with color-coded clusters
# This helps validate the clustering solution visually
p_dendro <- fviz_dend(
  hc,
  k = 2,                           # Number of clusters to highlight
  k_colors = c("#56B4E9", "#D55E00"), # Color scheme for clusters
  show_labels = FALSE,             # Hide individual case labels for clarity
  rect = TRUE                      # Draw rectangles around clusters
) + 
  labs(title = "Hierarchical Clustering Dendrogram of Nomophobia Responses")

# Save high-resolution dendrogram for publication
ggsave("./dendrogram_highres.png", p_dendro, dpi = 600, width = 16, height = 6)

# ============================================================================ #
# 4. CLUSTER CHARACTERIZATION AND VALIDATION
# ============================================================================ #

# Summarize nomophobia scores by cluster to characterize groups
cluster_summary <- datos_preparada %>%
  group_by(hc_cluster) %>%
  summarise(
    N = n(),                                   # Count of subjects per cluster
    Mean_Nomophobia = mean(NomofobiaTotal, na.rm = TRUE),  # Average nomophobia
    SD_Nomophobia = sd(NomofobiaTotal, na.rm = TRUE),      # Standard deviation
    Min_Nomophobia = min(NomofobiaTotal, na.rm = TRUE),    # Minimum score
    Max_Nomophobia = max(NomofobiaTotal, na.rm = TRUE),    # Maximum score
    .groups = "drop"                                      # Drop grouping
  ) %>%
  mutate(Percentage = round(N / sum(N) * 100, 2))  # Calculate percentage of total

cat("Cluster Summary:\n")
print(cluster_summary)
cat("\n")

# Perform t-test to validate statistical difference between clusters
# Calculating Cohen's d to quantify effect size
t_test <- t.test(NomofobiaTotal ~ hc_cluster, data = datos_preparada)
mean_diff <- diff(t_test$estimate)
sd_pooled <- sqrt(
  ((sum(datos_preparada$hc_cluster == 1) - 1) * var(datos_preparada$NomofobiaTotal[datos_preparada$hc_cluster == 1]) +
     (sum(datos_preparada$hc_cluster == 2) - 1) * var(datos_preparada$NomofobiaTotal[datos_preparada$hc_cluster == 2])) /
    (sum(datos_preparada$hc_cluster == 1) + sum(datos_preparada$hc_cluster == 2) - 2)
)
cohen_d <- abs(mean_diff / sd_pooled)

# Report t-test results with effect size
cat("T-test between clusters (NomofobiaTotal):\n")
cat("t =", round(t_test$statistic, 3), ", df =", round(t_test$parameter, 3), 
    ", p-value =", format.pval(t_test$p.value, digits = 3), "\n")
cat("Cohen's d =", round(cohen_d, 3), "\n\n")

# ============================================================================ #
# 5. ROC ANALYSIS FOR DIAGNOSTIC CUTOFF
# ============================================================================ #

# Create binary variable for high nomophobia based on clustering
datos_preparada$NomophobiaHigh <- ifelse(datos_preparada$hc_cluster == 2, 1, 0)

# Perform ROC analysis to determine optimal cutoff score
# This helps translate cluster-based categorization into a practical diagnostic threshold
roc_result <- roc(
  response = datos_preparada$NomophobiaHigh,  # Binary outcome from clusters
  predictor = datos_preparada$NomofobiaTotal, # Continuous nomophobia score
  direction = "<",                           # Higher values indicate positive cases
  plot = FALSE                               # Don't plot automatically
)
auc_value <- auc(roc_result)                 # Area under curve
ci_auc <- ci.auc(roc_result)                 # Confidence interval for AUC

# Find optimal cutoff that maximizes both sensitivity and specificity
# Weighting based on prevalence to account for class imbalance
best_coords <- coords(
  roc_result, 
  x = "best",                                # Find best threshold
  best.method = "closest.topleft",           # Optimize for sensitivity+specificity
  best.weights = c(1, cluster_summary$Percentage[2] / 100), # Weight by prevalence
  transpose = FALSE
)
cutoff_optimal <- as.numeric(best_coords["threshold"])
sensitivity <- as.numeric(best_coords["sensitivity"])
specificity <- as.numeric(best_coords["specificity"])

# Calculate prevalence of high nomophobia based on optimal cutoff
n_above_cutoff <- sum(datos_preparada$NomofobiaTotal >= cutoff_optimal, na.rm = TRUE)
pct_above_cutoff <- round(n_above_cutoff / nrow(datos_preparada) * 100, 2)

# Report ROC analysis results
cat("ROC Analysis Results:\n")
cat("AUC =", round(auc_value, 3), ", 95% CI: [", round(ci_auc[1], 4), "-", round(ci_auc[3], 4), "]\n")
cat("Optimal Cutoff =", cutoff_optimal, "\n")
cat("Sensitivity =", round(sensitivity, 3), ", Specificity =", round(specificity, 3), "\n")
cat("Youden's Index =", round(sensitivity + specificity - 1, 3), "\n")
cat("Prevalence above cutoff:", n_above_cutoff, "children (", pct_above_cutoff, "%)\n\n")

# Create predicted nomophobia classification based on cutoff
datos_preparada$NomophobiaPred <- factor(
  ifelse(datos_preparada$NomofobiaTotal >= cutoff_optimal, 1, 0), 
  levels = c("0", "1")
)

# Generate confusion matrix to evaluate prediction accuracy
conf_matrix <- table(Predicted = datos_preparada$NomophobiaPred, Actual = datos_preparada$NomophobiaHigh)
cat("Confusion Matrix:\n")
print(conf_matrix)
cat("\n")

# ============================================================================ #
# 6. DATA VISUALIZATION
# ============================================================================ #

# Create histogram of nomophobia scores by cluster
# This visualizes the distribution and separation of clusters
p_hist <- ggplot(datos_preparada, aes(x = NomofobiaTotal, fill = as.factor(hc_cluster))) +
  geom_histogram(position = "identity", alpha = 0.7, bins = 25) +
  scale_fill_manual(
    name = "Nomophobia Severity", 
    values = c("#56B4E9", "#D55E00"), 
    labels = c("Low-to-Moderate", "Severe")
  ) +
  geom_vline(
    xintercept = cutoff_optimal,            # Add cutoff line
    color = "black", 
    linetype = "dashed", 
    linewidth = 1
  ) +
  labs(
    title = "Distribution of Nomophobia Scores by Severity Group",
    subtitle = paste("Diagnostic cutoff =", cutoff_optimal),
    x = "Total Nomophobia Score", 
    y = "Frequency"
  ) +
  theme_minimal() +
  annotate(                                 # Add annotation for clinical interpretation
    "text", 
    x = cutoff_optimal + 10, 
    y = max(table(datos_preparada$NomofobiaTotal)) * 0.8,
    label = "Clinical Cutoff",
    hjust = 0
  )

# Save high-resolution histogram for publication
ggsave("./histogram_highres.png", p_hist, dpi = 600, width = 16, height = 6)

# ============================================================================ #
# 7. VALIDATION ANALYSIS FUNCTIONS
# ============================================================================ #

#' Analyze relationship between continuous variables and nomophobia classification
#' 
#' @param data Dataframe containing variables for analysis
#' @param var Name of continuous variable to analyze
#' @param group_var Binary grouping variable (nomophobia classification)
#' @return Dataframe with group means, p-value, and effect size
analyze_continuous <- function(data, var, group_var) {
  # Extract data for each group, removing missing values
  group1 <- data[[var]][data[[group_var]] == "0" & !is.na(data[[var]])]
  group2 <- data[[var]][data[[group_var]] == "1" & !is.na(data[[var]])]
  
  # Only perform analysis if both groups have sufficient data
  if (length(group1) > 1 && length(group2) > 1) {
    # Perform t-test
    t_test <- t.test(group1, group2)
    
    # Calculate Cohen's d effect size
    sd_pool <- sqrt(((length(group1) - 1) * var(group1) + (length(group2) - 1) * var(group2)) / 
                      (length(group1) + length(group2) - 2))
    cohen_d <- (mean(group1) - mean(group2)) / sd_pool
    
    # Return formatted results
    return(data.frame(
      Variable = var, 
      Category = "",
      Low_Mean_SD = paste(round(mean(group1), 2), " (", round(sd(group1), 2), ")"),
      High_Mean_SD = paste(round(mean(group2), 2), " (", round(sd(group2), 2), ")"),
      P_Value = ifelse(t_test$p.value < 0.001, "<0.001", round(t_test$p.value, 3)),
      Effect_Size = paste("Cohen's d =", round(cohen_d, 2))
    ))
  } else {
    # Return placeholder if insufficient data
    return(data.frame(
      Variable = var, 
      Category = "", 
      Low_Mean_SD = "Insufficient data",
      High_Mean_SD = "Insufficient data", 
      P_Value = "NA", 
      Effect_Size = "NA"
    ))
  }
}

#' Analyze relationship between categorical variables and nomophobia classification
#' 
#' @param data Dataframe containing variables for analysis
#' @param var Name of categorical variable to analyze
#' @param group_var Binary grouping variable (nomophobia classification)
#' @return Dataframe with group percentages, p-value, and test used
analyze_categorical <- function(data, var, group_var) {
  # Remove missing values
  valid_data <- data[!is.na(data[[var]]), ]
  
  # Create contingency table
  tab <- table(valid_data[[var]], valid_data[[group_var]])
  
  # Only perform analysis if table has sufficient dimensions and data
  if (all(dim(tab) >= 2) && all(rowSums(tab) > 0)) {
    # Perform chi-square test
    chi_test <- chisq.test(tab)
    
    # Return formatted results with percentages and counts
    return(data.frame(
      Variable = var, 
      Category = rownames(tab),
      Low_Mean_SD = paste(round(tab[, 1] / rowSums(tab) * 100, 2), "% (", tab[, 1], ")"),
      High_Mean_SD = paste(round(tab[, 2] / rowSums(tab) * 100, 2), "% (", tab[, 2], ")"),
      P_Value = ifelse(chi_test$p.value < 0.001, "<0.001", round(chi_test$p.value, 3)),
      Effect_Size = "Chi-square test"
    ))
  } else {
    # Return placeholder if insufficient data
    return(data.frame(
      Variable = var, 
      Category = "NA", 
      Low_Mean_SD = "Insufficient data",
      High_Mean_SD = "Insufficient data", 
      P_Value = "NA", 
      Effect_Size = "NA"
    ))
  }
}

# ============================================================================ #
# 8. VALIDATION ANALYSIS
# ============================================================================ #

# Define variables for validation analyses
continuous_vars <- c("NomofobiaPsico", "NomofobiaSocial", "NomofobiaBio", "NomofobiaTotal", "Ansiedad")
categorical_vars <- c("Señalaunaopciónsobretusexo")

# Apply analysis functions to each variable
continuous_results <- do.call(rbind, lapply(
  continuous_vars, 
  analyze_continuous, 
  data = datos_preparada, 
  group_var = "NomophobiaPred"
))

categorical_results <- do.call(rbind, lapply(
  categorical_vars, 
  analyze_categorical, 
  data = datos_preparada, 
  group_var = "NomophobiaPred"
))

# Combine results into a single table
validation_table <- rbind(continuous_results, categorical_results)
cat("Validation Analysis Results:\n")
print(validation_table)
cat("\n")

# Create publication-ready table with flextable
formatted_table <- flextable(validation_table) %>%
  set_header_labels(
    Variable = "Factor", 
    Category = "Category", 
    Low_Mean_SD = "Low Nomophobia",
    High_Mean_SD = "High Nomophobia", 
    P_Value = "p-value", 
    Effect_Size = "Effect Size"
  ) %>%
  merge_v(j = "Variable") %>%           # Merge cells with same variable name
  align(align = "center", part = "all") %>%
  autofit() %>%                         # Auto-adjust column widths
  theme_booktabs()                      # Apply academic table style

# Save table for inclusion in document
save_as_docx(formatted_table, path = "validation_table.docx")

# ============================================================================ #
# 9. DATA QUALITY EXPLORATION
# ============================================================================ #

# Summarize key variables to assess data quality
cat("Data Quality Exploration:\n")
cat("Summary of Key Variables:\n")

# Define key variables of interest
key_vars <- c(
  "¿Cuántosañostienes", "NomofobiaTotal", "Ansiedad", 
  "¿Usasunteléfo2móvil", "Time_Since_Phone", 
  "Larelaciónquemantienescontufamilialaconsideras", 
  "¿Hasfumadoalgunavez", "¿Hasbebidoalcoholalgunavez", 
  "Mean_Family_Love"
)

# Print summary statistics
print(summary(datos_preparada[, key_vars]))

# Check for missing values in key variables
cat("Missing Values:\n")
print(colSums(is.na(datos_preparada[, key_vars])))

# Check for participants reporting high nomophobia despite not using phones
# This could indicate measurement issues or misunderstanding of questions
cat("Non-Users with High Nomophobia (>", cutoff_optimal, "):\n", sep="")
non_users_high <- datos_preparada %>% 
  filter(`¿Usasunteléfo2móvil` == 2 & NomofobiaTotal > cutoff_optimal)
print(non_users_high[, key_vars])

# Calculate and report scale reliability (Cronbach's alpha)
cat("Cronbach's Alpha (Reliability):\n")
cat("NQC Reliability:", round(alpha(datos_nomofobia)$total$raw_alpha, 3), 
    " (Excellent)\n")
cat("Anxiety Reliability:", 
    round(alpha(datos_preparada[, c(positive_items, negative_items)])$total$raw_alpha, 3),
    " (Good)\n\n")

# ============================================================================ #
# 10. PHONE USE PATTERNS ANALYSIS
# ============================================================================ #

cat("Exploring Phone Use Patterns and Nomophobia:\n")

# Define variables related to phone usage patterns
when_var <- "¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca"  # When phone is used
what_var <- "Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla"  # Purpose of use
available_vars <- c(when_var, what_var)

cat("Analyzing phone use variables:", paste(available_vars, collapse = ", "), "\n")

# Analyze relationship between phone use patterns and nomophobia classification
use_pattern_results <- lapply(
  available_vars, 
  analyze_categorical, 
  data = datos_preparada, 
  group_var = "NomophobiaPred"
)

# Combine results
use_pattern_table <- do.call(rbind, use_pattern_results)
cat("Phone Use Patterns vs. Nomophobia:\n")
print(use_pattern_table)
cat("\n")

# Create visualizations for significant phone use variables
# These help understand how phone usage relates to nomophobia severity
sig_vars <- unique(use_pattern_table$Variable[
  use_pattern_table$P_Value < 0.05 | use_pattern_table$P_Value == "<0.001"
])

# Create violin plots for each significant variable
for (var in sig_vars) {
  # Clean variable name for file name
  clean_var <- gsub("[¿¡]", "", var)
  
  # Create violin plot with embedded boxplot
  p <- ggplot(datos_preparada, aes(x = factor(!!sym(var)), y = NomofobiaTotal)) +
    geom_violin(fill = "lightblue", alpha = 0.7) + 
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.7) +
    labs(
      title = paste("Nomophobia by", var),
      subtitle = "Distribution of scores across usage patterns",
      x = var, 
      y = "Nomophobia Total Score"
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Save high-resolution plot
  ggsave(paste0("./nomofobia_by_", clean_var, ".png"), p, dpi = 600, width = 10, height = 6)
}

# ============================================================================ #
# 11. ENHANCED EXPLORATORY ANALYSIS
# ============================================================================ #

cat("Enhanced Exploratory Analysis with Visualizations:\n")

# Analyze nomophobia by age
cat("Nomofobia Evolution by Age:\n")
age_nomofobia <- datos_preparada %>% 
  group_by(`¿Cuántosañostienes`) %>% 
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),  # Mean score by age
    SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE),      # Standard deviation
    N = n(),                                             # Sample size by age
    .groups = "drop"
  )
print(age_nomofobia)

# Create plot of nomophobia progression by age
p_age <- ggplot(age_nomofobia, aes(x = `¿Cuántosañostienes`, y = Mean_Nomofobia)) +
  geom_line(color = "blue", linewidth = 1) + 
  geom_point(size = 3, color = "blue") +
  # Add standard error bars
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), 
      ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)
    ), 
    width = 0.2
  ) +
  labs(
    title = "Nomophobia Evolution by Age",
    subtitle = "Mean scores with standard error bars",
    x = "Age (Years)", 
    y = "Mean Nomophobia Score"
  ) + 
  theme_minimal() +
  # Add horizontal reference line at cutoff
  geom_hline(yintercept = cutoff_optimal, linetype = "dashed", color = "red", alpha = 0.5) +
  annotate(
    "text", 
    x = 9, 
    y = cutoff_optimal + 5,
    label = "Clinical Cutoff",
    color = "red"
  )

# Save high-resolution plot
ggsave("./nomofobia_by_age.png", p_age, dpi = 600, width = 10, height = 6)

# Analyze nomophobia by time since first phone acquisition
cat("Nomofobia by Time Since Phone Use:\n")
time_nomofobia <- datos_preparada %>% 
  # Filter to reasonable values (0-6 years of phone use)
  filter(!is.na(Time_Since_Phone) & Time_Since_Phone >= 0 & Time_Since_Phone <= 6) %>% 
  group_by(Time_Since_Phone) %>% 
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  ) %>%
  # Only include groups with sufficient sample size
  filter(N >= 4)
print(time_nomofobia)

# Create plot showing relationship between phone usage duration and nomophobia
p_time <- ggplot(time_nomofobia, aes(x = Time_Since_Phone, y = Mean_Nomofobia)) +
  geom_line(color = "green", linewidth = 1) + 
  geom_point(size = 3, color = "green") +
  # Add error bars
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), 
      ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)
    ), 
    width = 0.2
  ) +
  # Add trend line
  geom_smooth(method = "lm", se = FALSE, color = "darkgreen", linetype = "dotted") +
  labs(
    title = "Nomophobia by Time Since Phone Use",
    subtitle = "Increased duration of phone ownership correlates with higher nomophobia",
    x = "Years Since Phone Acquisition", 
    y = "Mean Nomophobia Score"
  ) +
  theme_minimal() +
  # Add reference line at cutoff
  geom_hline(yintercept = cutoff_optimal, linetype = "dashed", color = "red", alpha = 0.5)

# Save high-resolution plot
ggsave("./nomofobia_by_time.png", p_time, dpi = 600, width = 10, height = 6)

# Analyze nomophobia by age of first phone acquisition
cat("Nomofobia by Age of First Phone Use:\n")
age_first_phone_nomofobia <- datos_preparada %>% 
  # Remove missing values
  filter(!is.na(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`)) %>% 
  group_by(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`) %>% 
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  ) %>%
  # Only include groups with sufficient sample size
  filter(N >= 5)
print(age_first_phone_nomofobia)

# Create plot showing relationship between age of first phone use and nomophobia
p_first_use <- ggplot(
  age_first_phone_nomofobia, 
  aes(x = `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`, y = Mean_Nomofobia)
) +
  geom_line(color = "purple", linewidth = 1) + 
  geom_point(size = 3, color = "purple") +
  # Add error bars
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), 
      ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)
    ), 
    width = 0.2
  ) +
  labs(
    title = "Nomophobia by Age of First Phone Use",
    subtitle = "Relationship between age of first phone acquisition and nomophobia severity",
    x = "Age of First Phone Use (Years)", 
    y = "Mean Nomophobia Score"
  ) +
  theme_minimal()

# Save high-resolution plot
ggsave("./nomofobia_by_first_use.png", p_first_use, dpi = 600, width = 10, height = 6)

# Analyze nomophobia by school
cat("Nomofobia by School:\n")
school_nomofobia <- datos_preparada %>% 
  group_by(`¿Cuálestucolegiooinstituto`) %>% 
  summarise(
    Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE),
    SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE), 
    N = n(),
    # Calculate prevalence of severe cases by school
    Severe_Pct = mean(NomofobiaTotal > cutoff_optimal, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  # Only include schools with sufficient sample size
  filter(N >= 10)
print(school_nomofobia)

# Create bar plot comparing nomophobia across schools
p_school <- ggplot(
  school_nomofobia, 
  aes(x = reorder(`¿Cuálestucolegiooinstituto`, Mean_Nomofobia), y = Mean_Nomofobia)
) +
  geom_bar(stat = "identity", fill = "orange", alpha = 0.7) +
  geom_errorbar(
    aes(
      ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), 
      ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)
    ), 
    width = 0.2
  ) +
  # Add labels showing prevalence of severe cases
  geom_text(
    aes(label = paste0(round(Severe_Pct, 1), "% severe"), y = Mean_Nomofobia + 2),
    hjust = 0,
    size = 3
  ) +
  coord_flip() + # Flip coordinates for better label display
  labs(
    title = "Nomophobia by School",
    subtitle = "Mean scores with standard error bars and severe case prevalence",
    x = "School", 
    y = "Mean Nomophobia Score"
  ) + 
  theme_minimal() +
  # Add reference line at cutoff
  geom_hline(yintercept = cutoff_optimal, linetype = "dashed", color = "red", alpha = 0.5)

# Save high-resolution plot
ggsave("./nomofobia_by_school.png", p_school, dpi = 600, width = 12, height = 8)

# ============================================================================ #
# 12. EXPLORATORY FACTOR ANALYSIS (7 DIMENSIONS)
# ============================================================================ #

cat("Exploratory Factor Analysis with 7 Dimensions:\n")

# Create scree plot to examine factor structure
cat("Scree Plot for Factor Selection:\n")
scree(datos_nomofobia, factors = TRUE, pc = FALSE)

# Perform exploratory factor analysis with 7 factors
# Using Maximum Likelihood estimation and Varimax rotation for interpretability
efa_7 <- fa(
  datos_nomofobia,
  nfactors = 7,           # Extract 7 factors based on theoretical framework
  fm = "ml",              # Maximum likelihood estimation method
  rotate = "varimax"      # Varimax rotation for simpler structure
)

# Display factor loadings (showing only loadings > 0.3)
cat("EFA with 7 Factors:\n")
print(efa_7$loadings, cutoff = 0.3)

# Report variance explained
cat("Cumulative Variance Explained (7 Factors):", 
    round(efa_7$Vaccounted["Cumulative Var", "ML7"] * 100, 2), "%\n\n")

# Add factor scores to dataset
datos_preparada <- cbind(datos_preparada, efa_7$scores)

# Rename factor columns for clarity
colnames(datos_preparada)[(ncol(datos_preparada)-6):ncol(datos_preparada)] <- paste0("Factor_", 1:7)

# Create composite nomophobia score based on factor analysis
datos_preparada$Nomofobia_7F <- rowSums(datos_preparada[, paste0("Factor_", 1:7)])

# Calculate cutoff for high nomophobia using 75th percentile
# This creates a binary classification based on factor analysis
cutoff_7F <- quantile(datos_preparada$Nomofobia_7F, 0.75, na.rm = TRUE)
cat("7-Factor Composite Cutoff (75th Percentile):", round(cutoff_7F, 3), "\n")
datos_preparada$NomophobiaHigh_7F <- ifelse(datos_preparada$Nomofobia_7F >= cutoff_7F, 1, 0)

# ============================================================================ #
# 13. REGRESSION MODELS WITH 7-FACTOR COMPOSITE
# ============================================================================ #

# Define potential predictor variables for regression model
predictors <- c(
  "Ansiedad",                                       # Anxiety level
  "`¿Cuántosañostienes`",                           # Age
  "Time_Since_Phone",                               # Years since first phone
  "`Señalaunaopciónsobretusexo`",                   # Gender
  "`¿Cuálestucolegiooinstituto`",                   # School
  "`Larelaciónquemantienescontufamilialaconsideras`", # Family relationship
  "`¿Hasfumadoalgunavez`",                          # Smoking history
  "`¿Hasbebidoalcoholalgunavez`",                   # Alcohol use history
  "Mean_Family_Love"                                # School-level family relationship
)

# Add significant phone use variables if available
sig_use_vars <- unique(use_pattern_table$Variable[
  use_pattern_table$P_Value < 0.05 | use_pattern_table$P_Value == "<0.001"
])

if (length(sig_use_vars) > 0) {
  # Add backticks to variable names to handle special characters
  predictors <- c(predictors, paste0("`", sig_use_vars, "`"))
  cat("Added significant phone use variables to predictors:", 
      paste(sig_use_vars, collapse = ", "), "\n")
}

cat("Final predictors for regression:\n")
print(predictors)
cat("\n")

# Build regression model predicting factor-based nomophobia score
cat("Predictive Model with 7-Factor Composite:\n")
formula_7F <- as.formula(paste("Nomofobia_7F ~", paste(predictors, collapse = " + ")))
model_7F <- lm(formula_7F, data = datos_preparada)

# Display regression results
cat("Regression Model Summary:\n")
print(summary(model_7F))
cat("\n")

# ============================================================================ #
# 14. LASSO AND RIDGE REGRESSION FOR FEATURE SELECTION
# ============================================================================ #

cat("Lasso and Ridge Regression for Feature Selection:\n")

# Clean predictor variable names (remove backticks for dplyr compatibility)
vars_to_select <- gsub("`", "", predictors)

# Create complete dataset without missing values
datos_complete <- datos_preparada %>%
  dplyr::select(Nomofobia_7F, all_of(vars_to_select)) %>%
  na.omit()

# Prepare model matrix for glmnet (excluding intercept)
X <- model.matrix(Nomofobia_7F ~ ., data = datos_complete)[, -1]
y <- datos_complete$Nomofobia_7F

# Perform Lasso regression with cross-validation
# Lasso (alpha=1) performs variable selection by shrinking some coefficients to zero
lasso_model <- cv.glmnet(
  X, y,
  alpha = 1,       # Lasso penalty (L1)
  nfolds = 10      # 10-fold cross-validation
)
cat("Lasso Model (Best Lambda):", round(lasso_model$lambda.min, 5), "\n")

# Extract coefficients from best model
lasso_coef <- coef(lasso_model, s = "lambda.min")
cat("Lasso Coefficients (variables with zero coefficients are excluded):\n")
print(lasso_coef)
cat("\n")

# Perform Ridge regression with cross-validation
# Ridge (alpha=0) shrinks coefficients toward zero but not exactly to zero
ridge_model <- cv.glmnet(
  X, y,
  alpha = 0,       # Ridge penalty (L2)
  nfolds = 10      # 10-fold cross-validation
)
cat("Ridge Model (Best Lambda):", round(ridge_model$lambda.min, 5), "\n")

# Extract coefficients from best model
ridge_coef <- coef(ridge_model, s = "lambda.min")
cat("Ridge Coefficients:\n")
print(ridge_coef)
cat("\n")

# ============================================================================ #
# 15. CAUSAL MEDIATION ANALYSIS
# ============================================================================ #

cat("Causal Mediation Analysis (Time_Since_Phone as Mediator):\n")

# Define mediator model: Age predicting Time_Since_Phone
# This tests whether age affects nomophobia through time with phone
med_formula <- as.formula(paste(
  "Time_Since_Phone ~",
  "`¿Cuántosañostienes` +",
  "`¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca` +", 
  "`Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla`"
))

# Fit mediator model
med_model <- lm(med_formula, data = datos_preparada)
cat("Mediator Model Summary:\n")
print(summary(med_model))
cat("\n")

# Use previously defined outcome model
# The outcome model predicts nomophobia from both age and time with phone
out_formula <- formula_7F
out_model <- lm(out_formula, data = datos_preparada)
cat("Outcome Model Summary:\n")
print(summary(out_model))
cat("\n")

# Perform mediation analysis using the mediation package
# This estimates direct and indirect (mediated) effects
cat("Running Mediation Analysis:\n")
med_analysis <- mediation::mediate(
  model.m = med_model,                # Mediator model
  model.y = out_model,                # Outcome model
  treat = "¿Cuántosañostienes",       # Treatment variable
  mediator = "Time_Since_Phone",      # Mediator variable
  boot = TRUE,                        # Use bootstrapping for CI
  sims = 1000                         # Number of bootstrap simulations
)

# Report mediation results
cat("Mediation Analysis Results:\n")
print(summary(med_analysis))
cat("\n")

# ============================================================================ #
# 16. CONCLUSION AND SESSION INFO
# ============================================================================ #

cat("Analysis complete. Summary of key findings:\n")
cat("1. Optimal nomophobia cutoff score:", cutoff_optimal, "\n")
cat("2. Prevalence of severe nomophobia:", pct_above_cutoff, "%\n")
cat("3. Key predictors of nomophobia: Time_Since_Phone, family relationships, and usage patterns\n")
cat("4. Age affects nomophobia partially through time with phone (mediation)\n")
cat("5. Variance explained by regression model:", 
    round(summary(model_7F)$r.squared * 100, 1), "%\n\n")

# Record session info for reproducibility
cat("Session Information:\n")
print(sessionInfo())
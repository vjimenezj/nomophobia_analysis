# Load required packages ----
library(haven)        # Read SPSS files (.sav)
library(cluster)      # Hierarchical clustering (agnes)
library(factoextra)   # Dendrogram visualization with ggplot2
library(pROC)         # ROC curve analysis
library(dplyr)        # Data manipulation and summarization
library(ggplot2)      # Plot histograms, trends, and dependencies
library(epitools)     # Odds ratios for categorical analysis
library(flextable)    # Publication-ready tables
library(psych)        # Cronbach's alpha and factor analysis
library(mediation)    # Causal mediation analysis

# Clear environment to avoid cached errors
rm(list = ls())

# Set seed for reproducibility
set.seed(123)

# 1. Data Preparation ----
# Load SPSS dataset
datos_preparada <- read_sav("./datos/Nomofobia N1233 Preparada.sav")

# Filter to children aged 9-13
datos_preparada <- datos_preparada %>%
  filter(`¿Cuántosañostienes` %in% 9:13)

# Correct STAI-C State Anxiety scores
# - Reverse positive items (4 - score), sum negative items directly
positive_items <- c("@1Mesientocalmado", "@4Meencuentrodescansado", "@6Estoyrelajado", 
                    "@8Meencuentrosatisfecho", "@9Mesientofeliz", "@10Mesientoseguro", 
                    "@11Meencuentrobien", "@13Mesientoagradable", "@16Mesientoanimoso", 
                    "@18Meencuentroalegre")
negative_items <- c("@2Meencuentroinquieto", "@3Mesientonervioso", "@5Tengomiedo", 
                    "@7Estoypreocupado", "@12Mesientomolesto", "@14Meencuentroatemorizado", 
                    "@15Meencuentroconfuso", "@17Mesientoangustiado", "@19Meencuentrocontrariado", 
                    "@20Mesientotriste")
datos_preparada$AAnsiedad <- rowSums(4 - datos_preparada[, positive_items], na.rm = TRUE)
datos_preparada$BAnsiedad <- rowSums(datos_preparada[, negative_items], na.rm = TRUE)
datos_preparada$Ansiedad <- datos_preparada$AAnsiedad + datos_preparada$BAnsiedad

# Remove outlier: child with all "4"s on NQC (careless response)
nqc_items <- names(datos_preparada)[grep("^@[0-9]+", names(datos_preparada))][1:32]
datos_preparada <- datos_preparada %>%
  filter(rowSums(across(all_of(nqc_items), ~ . == 4)) != length(nqc_items))
cat("Excluded child with all '4's on NQC (age 12, NomofobiaTotal = 128). New sample size:", nrow(datos_preparada), "\n\n")

# Compute Time_Since_Phone, ensuring no negative values
datos_preparada <- datos_preparada %>% 
  mutate(Time_Since_Phone = ifelse(!is.na(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`) & 
                                     `¿Cuántosañostienes` >= `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`,
                                   `¿Cuántosañostienes` - `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`, NA))

# Calculate mean perceived family love by school and class
datos_preparada <- datos_preparada %>%
  group_by(`¿Cuálestucolegiooinstituto`, PorCurso) %>%
  mutate(Mean_Family_Love = mean(`Larelaciónquemantienescontufamilialaconsideras`, na.rm = TRUE)) %>%
  ungroup()

# Subset NQC items for clustering and factor analysis
datos_nomofobia <- datos_preparada[, 13:44]

# 2. Hierarchical Clustering ----
# Perform clustering with Agnes (Euclidean distance, complete linkage)
hc <- agnes(x = datos_nomofobia, diss = FALSE, metric = "euclidean", method = "complete")
datos_preparada$hc_cluster <- cutree(hc, k = 2)  # Assign 2 clusters: low-to-moderate vs. severe

# 3. Visualize Dendrogram ----
p_dendro <- fviz_dend(hc, k = 2, k_colors = c("#56B4E9", "#D55E00"), show_labels = FALSE, rect = TRUE) + 
  labs(title = "Hierarchical Clustering Dendrogram")
ggsave("./dendrogram_highres.png", p_dendro, dpi = 600, width = 16, height = 6)

# 4. Cluster Summaries ----
cluster_summary <- datos_preparada %>%
  group_by(hc_cluster) %>%
  summarise(N = n(),
            Mean_Nomophobia = mean(NomofobiaTotal, na.rm = TRUE),
            SD_Nomophobia = sd(NomofobiaTotal, na.rm = TRUE),
            Min_Nomophobia = min(NomofobiaTotal, na.rm = TRUE),
            Max_Nomophobia = max(NomofobiaTotal, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(Percentage = round(N / sum(N) * 100, 2))
cat("Cluster Summary:\n")
print(cluster_summary)
cat("\n")

# T-test and Cohen's d between clusters
t_test <- t.test(NomofobiaTotal ~ hc_cluster, data = datos_preparada)
mean_diff <- diff(t_test$estimate)
sd_pooled <- sqrt(((sum(datos_preparada$hc_cluster == 1) - 1) * var(datos_preparada$NomofobiaTotal[datos_preparada$hc_cluster == 1]) +
                     (sum(datos_preparada$hc_cluster == 2) - 1) * var(datos_preparada$NomofobiaTotal[datos_preparada$hc_cluster == 2])) /
                    (sum(datos_preparada$hc_cluster == 1) + sum(datos_preparada$hc_cluster == 2) - 2))
cohen_d <- abs(mean_diff / sd_pooled)
cat("T-test between clusters (NomofobiaTotal):\n")
cat("t =", round(t_test$statistic, 3), ", df =", round(t_test$parameter, 3), ", p-value =", format.pval(t_test$p.value, digits = 3), "\n")
cat("Cohen's d =", round(cohen_d, 3), "\n\n")

# 5. ROC Analysis ----
# Define high nomophobia based on cluster 2
datos_preparada$NomophobiaHigh <- ifelse(datos_preparada$hc_cluster == 2, 1, 0)
roc_result <- roc(response = datos_preparada$NomophobiaHigh, predictor = datos_preparada$NomofobiaTotal, direction = "<", plot = FALSE)
auc_value <- auc(roc_result)
ci_auc <- ci.auc(roc_result)
best_coords <- coords(roc_result, x = "best", best.method = "closest.topleft", 
                      best.weights = c(1, cluster_summary$Percentage[2] / 100), transpose = FALSE)
cutoff_optimal <- as.numeric(best_coords["threshold"])
sensitivity <- as.numeric(best_coords["sensitivity"])
specificity <- as.numeric(best_coords["specificity"])
n_above_cutoff <- sum(datos_preparada$NomofobiaTotal >= cutoff_optimal, na.rm = TRUE)
pct_above_cutoff <- round(n_above_cutoff / nrow(datos_preparada) * 100, 2)
cat("ROC Analysis Results:\n")
cat("AUC =", round(auc_value, 3), ", 95% CI: [", round(ci_auc[1], 4), "-", round(ci_auc[3], 4), "]\n")
cat("Optimal Cutoff =", cutoff_optimal, "\n")
cat("Sensitivity =", round(sensitivity, 3), ", Specificity =", round(specificity, 3), "\n")
cat("Youden's Index =", round(sensitivity + specificity - 1, 3), "\n")
cat("Prevalence above cutoff:", n_above_cutoff, "children (", pct_above_cutoff, "%)\n\n")

# Predicted high nomophobia based on cutoff
datos_preparada$NomophobiaPred <- factor(ifelse(datos_preparada$NomofobiaTotal >= cutoff_optimal, 1, 0), levels = c("0", "1"))
conf_matrix <- table(Predicted = datos_preparada$NomophobiaPred, Actual = datos_preparada$NomophobiaHigh)
cat("Confusion Matrix:\n")
print(conf_matrix)
cat("\n")

# 6. Histogram Visualization ----
p_hist <- ggplot(datos_preparada, aes(x = NomofobiaTotal, fill = as.factor(hc_cluster))) +
  geom_histogram(position = "identity", alpha = 0.7, bins = 25) +
  scale_fill_manual(name = "Cluster", values = c("#56B4E9", "#D55E00"), labels = c("Low-to-Moderate", "Severe")) +
  geom_vline(xintercept = cutoff_optimal, color = "black", linetype = "dashed", linewidth = 1) +
  labs(title = "Distribution of Nomophobia Scores by Cluster", x = "Total Nomophobia Score", y = "Frequency") +
  theme_minimal()
ggsave("./histogram_highres.png", p_hist, dpi = 600, width = 16, height = 6)

# 7. Validation Analysis ----
# Function to analyze continuous variables
analyze_continuous <- function(data, var, group_var) {
  group1 <- data[[var]][data[[group_var]] == "0" & !is.na(data[[var]])]
  group2 <- data[[var]][data[[group_var]] == "1" & !is.na(data[[var]])]
  if (length(group1) > 1 && length(group2) > 1) {
    t_test <- t.test(group1, group2)
    sd_pool <- sqrt(((length(group1) - 1) * var(group1) + (length(group2) - 1) * var(group2)) / 
                      (length(group1) + length(group2) - 2))
    cohen_d <- (mean(group1) - mean(group2)) / sd_pool
    return(data.frame(Variable = var, Category = "",
                      Low_Mean_SD = paste(round(mean(group1), 2), " (", round(sd(group1), 2), ")"),
                      High_Mean_SD = paste(round(mean(group2), 2), " (", round(sd(group2), 2), ")"),
                      P_Value = ifelse(t_test$p.value < 0.001, "<0.001", round(t_test$p.value, 3)),
                      Effect_Size = paste("Cohen's d =", round(cohen_d, 2))))
  } else {
    return(data.frame(Variable = var, Category = "", Low_Mean_SD = "Insufficient data",
                      High_Mean_SD = "Insufficient data", P_Value = "NA", Effect_Size = "NA"))
  }
}

# Function to analyze binary/categorical variables
analyze_binary_categorical <- function(data, var, group_var) {
  valid_data <- data[!is.na(data[[var]]), ]
  tab <- table(valid_data[[var]], valid_data[[group_var]])
  if (all(dim(tab) >= 2)) {
    chi_test <- chisq.test(tab)
    valid_data[[group_var]] <- as.numeric(as.character(valid_data[[group_var]]))
    model <- glm(reformulate(var, group_var), family = binomial, data = valid_data)
    or <- exp(coef(model)[2])
    ci <- exp(confint(model)[2, ])
    return(data.frame(Variable = var, Category = rownames(tab),
                      Low_Mean_SD = paste(round(tab[, 1] / rowSums(tab) * 100, 2), "% (", tab[, 1], ")"),
                      High_Mean_SD = paste(round(tab[, 2] / rowSums(tab) * 100, 2), "% (", tab[, 2], ")"),
                      P_Value = ifelse(chi_test$p.value < 0.001, "<0.001", round(chi_test$p.value, 3)),
                      Effect_Size = paste("OR =", round(or, 2), "[", round(ci[1], 2), "-", round(ci[2], 2), "]")))
  } else {
    return(data.frame(Variable = var, Category = "NA", Low_Mean_SD = "Insufficient data",
                      High_Mean_SD = "Insufficient data", P_Value = "NA", Effect_Size = "NA"))
  }
}

# Run validation analysis
continuous_vars <- c("NomofobiaPsico", "NomofobiaSocial", "NomofobiaBio", "NomofobiaTotal", "Ansiedad")
categorical_vars <- c("Señalaunaopciónsobretusexo")
continuous_results <- do.call(rbind, lapply(continuous_vars, analyze_continuous, data = datos_preparada, group_var = "NomophobiaPred"))
categorical_results <- do.call(rbind, lapply(categorical_vars, analyze_binary_categorical, data = datos_preparada, group_var = "NomophobiaPred"))
validation_table <- rbind(continuous_results, categorical_results)
cat("Validation Analysis Results:\n")
print(validation_table)
cat("\n")

# Format and save validation table
formatted_table <- flextable(validation_table) %>%
  set_header_labels(Variable = "Factor", Category = "Category", Low_Mean_SD = "Low Nomophobia",
                    High_Mean_SD = "High Nomophobia", P_Value = "p-value", Effect_Size = "Effect Size") %>%
  merge_v(j = "Variable") %>% align(align = "center", part = "all") %>% autofit() %>% theme_booktabs()
save_as_docx(formatted_table, path = "validation_table_corrected.docx")

# 8. Data Exploration and Quality Checks ----
cat("Data Quality Exploration:\n")
cat("Summary of Key Variables:\n")
key_vars <- c("¿Cuántosañostienes", "NomofobiaTotal", "Ansiedad", "¿Usasunteléfo2móvil", "Time_Since_Phone", 
              "Larelaciónquemantienescontufamilialaconsideras", "¿Hasfumadoalgunavez", "¿Hasbebidoalcoholalgunavez", "Mean_Family_Love")
print(summary(datos_preparada[, key_vars]))
cat("Missing Values:\n")
print(colSums(is.na(datos_preparada)))
cat("Non-Users with High Nomophobia (>103.5):\n")
non_users_high <- datos_preparada %>% filter(`¿Usasunteléfo2móvil` == 2 & NomofobiaTotal > 103.5)
print(non_users_high[, key_vars])
cat("Cronbach's Alpha (Reliability):\n")
cat("NQC Reliability:", alpha(datos_nomofobia)$total$raw_alpha, "\n")
cat("Anxiety Reliability:", alpha(datos_preparada[, c(positive_items, negative_items)])$total$raw_alpha, "\n\n")

# 9. Enhanced Exploratory Analysis with Visualizations ----
cat("Enhanced Exploratory Analysis with Visualizations:\n")

# Nomophobia by Age
cat("Nomofobia Evolution by Age:\n")
age_nomofobia <- datos_preparada %>% 
  group_by(`¿Cuántosañostienes`) %>% 
  summarise(Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE), SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE), 
            N = n(), .groups = "drop")
print(age_nomofobia)
p_age <- ggplot(age_nomofobia, aes(x = `¿Cuántosañostienes`, y = Mean_Nomofobia)) +
  geom_line(color = "blue") + geom_point(size = 3, color = "blue") +
  geom_errorbar(aes(ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)), width = 0.2) +
  labs(title = "Nomophobia Evolution by Age", x = "Age (Years)", y = "Mean Nomophobia Score") + theme_minimal()
ggsave("./nomofobia_by_age.png", p_age, dpi = 600, width = 10, height = 6)

# Nomophobia by Time Since Phone Use
cat("Nomofobia by Time Since Phone Use (Cleaned):\n")
time_nomofobia <- datos_preparada %>% 
  filter(!is.na(Time_Since_Phone) & Time_Since_Phone >= 0 & Time_Since_Phone <= 6) %>% 
  group_by(Time_Since_Phone) %>% 
  summarise(Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE), SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE), 
            N = n(), .groups = "drop") %>%
  filter(N >= 4)
print(time_nomofobia)
p_time <- ggplot(time_nomofobia, aes(x = Time_Since_Phone, y = Mean_Nomofobia)) +
  geom_line(color = "green") + geom_point(size = 3, color = "green") +
  geom_errorbar(aes(ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)), width = 0.2) +
  labs(title = "Nomophobia by Time Since Phone Use", x = "Years Since Phone Acquisition", y = "Mean Nomophobia Score") +
  theme_minimal()
ggsave("./nomofobia_by_time.png", p_time, dpi = 600, width = 10, height = 6)

# Nomophobia by Age of First Phone Use
cat("Nomofobia by Age of First Phone Use:\n")
age_first_phone_nomofobia <- datos_preparada %>% 
  filter(!is.na(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`)) %>% 
  group_by(`Sitienesteléfonomóvilpropio¿aquéedadlotuviste`) %>% 
  summarise(Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE), SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE), 
            N = n(), .groups = "drop") %>%
  filter(N >= 5)
print(age_first_phone_nomofobia)
p_first_use <- ggplot(age_first_phone_nomofobia, aes(x = `Sitienesteléfonomóvilpropio¿aquéedadlotuviste`, y = Mean_Nomofobia)) +
  geom_line(color = "purple") + geom_point(size = 3, color = "purple") +
  geom_errorbar(aes(ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)), width = 0.2) +
  labs(title = "Nomophobia by Age of First Phone Use", x = "Age of First Phone Use (Years)", y = "Mean Nomophobia Score") +
  theme_minimal()
ggsave("./nomofobia_by_first_use.png", p_first_use, dpi = 600, width = 10, height = 6)

# Nomophobia by School
cat("Nomofobia by School:\n")
school_nomofobia <- datos_preparada %>% 
  group_by(`¿Cuálestucolegiooinstituto`) %>% 
  summarise(Mean_Nomofobia = mean(NomofobiaTotal, na.rm = TRUE), SD_Nomofobia = sd(NomofobiaTotal, na.rm = TRUE), 
            N = n(), Severe_Pct = mean(NomofobiaTotal > cutoff_optimal, na.rm = TRUE) * 100, .groups = "drop") %>%
  filter(N >= 10)
print(school_nomofobia)
p_school <- ggplot(school_nomofobia, aes(x = reorder(`¿Cuálestucolegiooinstituto`, Mean_Nomofobia), y = Mean_Nomofobia)) +
  geom_bar(stat = "identity", fill = "orange", alpha = 0.7) +
  geom_errorbar(aes(ymin = Mean_Nomofobia - SD_Nomofobia/sqrt(N), ymax = Mean_Nomofobia + SD_Nomofobia/sqrt(N)), width = 0.2) +
  coord_flip() + labs(title = "Nomophobia by School", x = "School", y = "Mean Nomophobia Score") + theme_minimal()
ggsave("./nomofobia_by_school.png", p_school, dpi = 600, width = 12, height = 8)

# 10. Exploratory Factor Analysis (7 Dimensions) ----
cat("Exploratory Factor Analysis with 7 Dimensions:\n")
efa_7 <- fa(datos_nomofobia, nfactors = 7, fm = "ml", rotate = "varimax")
cat("Scree Plot for Factor Selection:\n")
scree(datos_nomofobia, factors = TRUE, pc = FALSE)
cat("EFA with 7 Factors:\n")
print(efa_7$loadings, cutoff = 0.3)
cat("Cumulative Variance Explained (7 Factors):", efa_7$Vaccounted["Cumulative Var", "ML7"] * 100, "%\n\n")

# Extract and sum 7 factor scores for composite nomophobia score
datos_preparada <- cbind(datos_preparada, efa_7$scores)
colnames(datos_preparada)[(ncol(datos_preparada)-6):ncol(datos_preparada)] <- paste0("Factor_", 1:7)
datos_preparada$Nomofobia_7F <- rowSums(datos_preparada[, paste0("Factor_", 1:7)])

# Define cutoff using 75th percentile
cutoff_7F <- quantile(datos_preparada$Nomofobia_7F, 0.75, na.rm = TRUE)
cat("7-Factor Composite Cutoff (75th Percentile):", cutoff_7F, "\n")
datos_preparada$NomophobiaHigh_7F <- ifelse(datos_preparada$Nomofobia_7F >= cutoff_7F, 1, 0)

# 11. Regression Models with 7-Factor Composite ----
# Define predictors for regression
predictors <- c("Ansiedad", "`¿Cuántosañostienes`", "Time_Since_Phone", "Señalaunaopciónsobretusexo", 
                "`¿Cuálestucolegiooinstituto`", "`Larelaciónquemantienescontufamilialaconsideras`", 
                "`¿Hasfumadoalgunavez`", "`¿Hasbebidoalcoholalgunavez`", "Mean_Family_Love")
cat("Predictive Model with 7-Factor Composite:\n")
formula_7F <- as.formula(paste("Nomofobia_7F ~", paste(predictors, collapse = " + ")))
model_7F <- lm(formula_7F, data = datos_preparada)
print(summary(model_7F))
cat("\n")

# 12. Causal Mediation Analysis ----
cat("Causal Mediation Analysis (Time_Since_Phone as Mediator for 7-Factor Nomophobia):\n")

# Verify mediation package version
cat("Mediation Package Version: ", as.character(packageVersion("mediation")), "\n")

# Check loaded packages to ensure no conflicts
cat("Loaded Packages:\n")
print(search())

# Define mediator model: Time_Since_Phone as a function of Age
cat("Building Mediator Model:\n")
med_model <- lm(Time_Since_Phone ~ `¿Cuántosañostienes`, data = datos_preparada)
cat("Mediator Model Summary:\n")
print(summary(med_model))

# Define outcome model: Nomofobia_7F with predictors
cat("Building Outcome Model:\n")
out_model <- lm(formula_7F, data = datos_preparada)
cat("Outcome Model Summary:\n")
print(summary(out_model))

# Perform mediation analysis using model.m (workaround for version 4.5.0 bug)
cat("Running Mediation Analysis:\n")
med_analysis <- mediation::mediate(model.m = med_model, model.y = out_model, 
                                   treat = "¿Cuántosañostienes", mediator = "Time_Since_Phone", 
                                   boot = TRUE, sims = 1000)

# Display mediation results
cat("Mediation Analysis Results:\n")
print(summary(med_analysis))
cat("\n")



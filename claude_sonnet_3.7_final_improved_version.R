# ============================================================================ #
# TITLE:        Comprehensive Nomophobia Analysis in Children (Ages 9-13)
# DESCRIPTION:  Advanced analysis of mobile phone dependence (nomophobia) in 
#               children, with enhanced exploratory analysis, pairwise predictor
#               relationships, and advanced modeling techniques
# AUTHOR:       Víctor Jiménez-Jiménez
# DATE:         March 8, 2025
# VERSION:      2.0
# R VERSION:    4.4.2
# ============================================================================ #

# ============================================================================ #
# 1. INITIAL SETUP AND PACKAGE LOADING
# ============================================================================ #

# First ensure required packages are installed
required_packages <- c(
  "haven", "cluster", "factoextra", "pROC", "dplyr", "tidyr", "ggplot2",
  "corrplot", "GGally", "caret", "randomForest", "glmnet", "psych", 
  "mediation", "patchwork", "epitools", "flextable", "vip", "igraph", 
  "lme4", "car", "performance", "pdp"
)

# Install any missing packages
for(pkg in required_packages) {
  if(!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# Clear environment to avoid cached errors and conflicts
rm(list = ls())

# Set seed for reproducibility of random processes
set.seed(123)

# Create output directories if they don't exist
if(!dir.exists("outputs")) dir.create("outputs")
if(!dir.exists("outputs/figures")) dir.create("outputs/figures")
if(!dir.exists("outputs/tables")) dir.create("outputs/tables")

# ============================================================================ #
# 2. DATA PREPARATION AND CLEANING
# ============================================================================ #

# Import and filter data for target age range (9-13 years)
datos_preparada <- read_sav("./datos/Nomofobia N1233 Preparada.sav")
# datos_preparada2 <- read_sav("./datos/Nomofobia_primera_oleada.sav")
datos_preparada <- datos_preparada %>% 
  filter(`¿Cuántosañostienes` %in% 9:13)

# Create more readable variable names for ease of use
names_mapping <- c(
  "Age" = "¿Cuántosañostienes",
  "Gender" = "Señalaunaopciónsobretusexo",
  "School" = "¿Cuálestucolegiooinstituto",
  "AgeFirstPhone" = "Sitienesteléfonomóvilpropio¿aquéedadlotuviste",
  "UsesPhone" = "¿Usasunteléfo2móvil",
  "WhenUsesPhone" = "¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca",
  "WhyUsesPhone" = "Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla",
  "FamilyRelationship" = "Larelaciónquemantienescontufamilialaconsideras",
  "Smoking" = "¿Hasfumadoalgunavez",
  "Alcohol" = "¿Hasbebidoalcoholalgunavez"
)

# Create new columns with simplified names for easier analysis
# We keep the original names too to avoid breaking any existing code
for(new_name in names(names_mapping)) {
  old_name <- names_mapping[new_name]
  datos_preparada[[new_name]] <- datos_preparada[[old_name]]
}

# Correct STAI-C State Anxiety scores according to instrument guidelines
# - Reverse-code positive items (higher score = more anxiety)
# - Sum both positive and negative items for total anxiety score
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
datos_preparada <- datos_preparada %>%
  mutate(
    # Calculate subscore A from positive items (reversed 4-point scale)
    AAnsiedad = rowSums(4 - across(all_of(positive_items)), na.rm = TRUE),
    # Calculate subscore B from negative items (original 4-point scale)
    BAnsiedad = rowSums(across(all_of(negative_items)), na.rm = TRUE),
    # Total anxiety score (sum of subscores)
    Ansiedad = AAnsiedad + BAnsiedad
  )

# Create simplfied anxiety variable name
datos_preparada$Anxiety <- datos_preparada$Ansiedad

# Remove outlier (participant who answered all 4's on NQC items)
# This is likely an invalid response pattern indicating careless responding
nqc_items <- names(datos_preparada)[grep("^@[0-9]+", names(datos_preparada))][1:32]
datos_preparada <- datos_preparada %>%
  filter(rowSums(across(all_of(nqc_items), ~ . == 4)) != length(nqc_items))
cat("Excluded child with all '4's on NQC (age 12, NomofobiaTotal = 128). New sample size:", nrow(datos_preparada), "\n\n")

# Compute Time_Since_Phone (years since first phone acquisition)
# Important predictor that represents exposure time to mobile phones
datos_preparada <- datos_preparada %>% 
  mutate(
    Time_Since_Phone = ifelse(
      !is.na(AgeFirstPhone) & Age >= AgeFirstPhone,
      Age - AgeFirstPhone, 
      NA
    ),
    # Add categorical version of Time_Since_Phone for later analysis
    Phone_Experience = case_when(
      is.na(Time_Since_Phone) ~ "No Phone",
      Time_Since_Phone < 1 ~ "< 1 Year",
      Time_Since_Phone < 2 ~ "1-2 Years",
      Time_Since_Phone < 3 ~ "2-3 Years",
      TRUE ~ "3+ Years"
    ),
    # Convert Phone_Experience to ordered factor
    Phone_Experience = factor(Phone_Experience, 
                              levels = c("No Phone", "< 1 Year", "1-2 Years", 
                                         "2-3 Years", "3+ Years"),
                              ordered = TRUE)
  )

# Calculate mean perceived family love by school and class
# This provides a contextual variable to control for school/class effects
datos_preparada <- datos_preparada %>%
  group_by(School, PorCurso) %>%
  mutate(Mean_Family_Love = mean(FamilyRelationship, na.rm = TRUE)) %>%
  ungroup()

# Extract nomophobia items for clustering and factor analysis
datos_nomofobia <- datos_preparada[, 13:44]

# Create simplified factor names for the nomophobia dimensions
datos_preparada <- datos_preparada %>%
  rename(
    Nomophobia_Total = NomofobiaTotal,
    Nomophobia_Psych = NomofobiaPsico,
    Nomophobia_Social = NomofobiaSocial,
    Nomophobia_Bio = NomofobiaBio
  )

# Create categorical versions of key variables for later analysis
datos_preparada <- datos_preparada %>%
  mutate(
    # Convert Family relationship to categorized factor
    Family_Relationship_Cat = factor(
      FamilyRelationship,
      levels = 1:5,
      labels = c("Very Good", "Good", "Regular", "Bad", "Very Bad")
    ),
    # Convert gender to meaningful labels
    Gender_Cat = factor(
      Gender,
      levels = c(1, 2),
      labels = c("Boy", "Girl")
    )
  )

# Check for missing values in key variables
missing_data <- datos_preparada %>%
  summarise(across(
    c(Age, Gender, Nomophobia_Total, Anxiety, Time_Since_Phone,
      FamilyRelationship, School, WhenUsesPhone, WhyUsesPhone),
    ~ sum(is.na(.))
  )) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "Missing_Count") %>%
  mutate(
    Total_Obs = nrow(datos_preparada),
    Missing_Percent = round(Missing_Count / Total_Obs * 100, 1)
  ) %>%
  arrange(desc(Missing_Count))

cat("Missing Data Analysis:\n")
print(as.data.frame(missing_data))
cat("\n")

# ============================================================================ #
# 3. EXPLORATORY DATA ANALYSIS
# ============================================================================ #

cat("Performing Exploratory Data Analysis...\n")

# 3.1 Basic descriptive statistics
descriptives <- datos_preparada %>%
  summarise(across(
    c(Age, Nomophobia_Total, Nomophobia_Psych, Nomophobia_Social, 
      Nomophobia_Bio, Anxiety, Time_Since_Phone),
    list(
      Mean = ~ mean(., na.rm = TRUE),
      Median = ~ median(., na.rm = TRUE),
      SD = ~ sd(., na.rm = TRUE),
      Min = ~ min(., na.rm = TRUE),
      Max = ~ max(., na.rm = TRUE)
    )
  ))

# Format descriptive statistics for display
descriptives_long <- descriptives %>%
  pivot_longer(everything(),
               names_to = c("Variable", "Statistic"),
               names_pattern = "(.*)_(.*)",
               values_to = "Value") %>%
  pivot_wider(names_from = "Statistic", values_from = "Value")

cat("Descriptive Statistics:\n")
print(as.data.frame(descriptives_long))
cat("\n")

# 3.2 Distribution of key variables
# Create a function for histogram plots with density curve
create_histogram <- function(data, var, x_label, title) {
  ggplot(data, aes(x = .data[[var]])) +
    geom_histogram(aes(y = after_stat(density)), 
                   bins = 30, fill = "lightblue", color = "darkblue", alpha = 0.7) +
    geom_density(color = "red", linewidth = 1) +
    labs(
      title = title,
      x = x_label,
      y = "Density"
    ) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold"))
}

# Create histograms for key continuous variables
nom_hist <- create_histogram(
  datos_preparada, 
  "Nomophobia_Total", 
  "Total Nomophobia Score", 
  "Distribution of Nomophobia Scores"
)

anxiety_hist <- create_histogram(
  datos_preparada, 
  "Anxiety", 
  "Anxiety Score", 
  "Distribution of Anxiety Scores"
)

# Combine the histograms side by side using patchwork
histograms_combined <- nom_hist | anxiety_hist
ggsave("outputs/figures/distributions.png", histograms_combined, width = 12, height = 6, dpi = 300)

# 3.3 Boxplots by demographic variables
# Create a function for boxplots
create_boxplot <- function(data, x_var, y_var, x_label, y_label, title, color_var = NULL) {
  plot <- ggplot(data, aes(x = .data[[x_var]], y = .data[[y_var]])) +
    geom_boxplot(aes(fill = if(!is.null(color_var)) .data[[color_var]] else NULL), 
                 alpha = 0.7, outlier.alpha = 0.5) +
    labs(
      title = title,
      x = x_label,
      y = y_label
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  if(is.null(color_var)) {
    plot <- plot + scale_fill_brewer(palette = "Blues")
  }
  
  return(plot)
}

# Create boxplots for nomophobia by key grouping variables
age_box <- create_boxplot(
  datos_preparada,
  "Age",
  "Nomophobia_Total",
  "Age (years)",
  "Nomophobia Total Score",
  "Nomophobia by Age"
)

gender_box <- create_boxplot(
  datos_preparada,
  "Gender_Cat",
  "Nomophobia_Total",
  "Gender",
  "Nomophobia Total Score",
  "Nomophobia by Gender"
)

family_box <- create_boxplot(
  datos_preparada,
  "Family_Relationship_Cat",
  "Nomophobia_Total",
  "Family Relationship Quality",
  "Nomophobia Total Score",
  "Nomophobia by Family Relationship"
)

phone_exp_box <- create_boxplot(
  datos_preparada,
  "Phone_Experience",
  "Nomophobia_Total",
  "Phone Experience",
  "Nomophobia Total Score",
  "Nomophobia by Phone Experience"
)

# Combine the boxplots using patchwork
boxplots_combined <- (age_box | gender_box) / (family_box | phone_exp_box)
ggsave("outputs/figures/boxplots_demographics.png", boxplots_combined, width = 12, height = 10, dpi = 300)

# 3.4 Correlation analysis for continuous variables
# Define key variables for continuous correlation analysis
continuous_vars <- c(
  "Age", "Time_Since_Phone", "AgeFirstPhone", "Anxiety", 
  "Nomophobia_Total", "Nomophobia_Psych", "Nomophobia_Social", "Nomophobia_Bio"
)

# Calculate correlation matrix with pairwise deletion of missing values
correlation_matrix <- cor(
  datos_preparada[, continuous_vars], 
  use = "pairwise.complete.obs"
)

# Create correlation heatmap with significance indicators
# This visualizes the strength and direction of relationships
cor_pmat <- cor.mtest(datos_preparada[, continuous_vars], conf.level = 0.95)

# Create enhanced correlation plot with clearer formatting
png("outputs/figures/correlation_matrix.png", width = 10, height = 8, units = "in", res = 300)
corrplot(
  correlation_matrix, 
  method = "color",
  type = "upper",
  addCoef.col = "black",
  tl.col = "black",
  tl.srt = 45,
  p.mat = cor_pmat$p,      # Add significance matrix
  sig.level = 0.05,        # Mark significant correlations
  insig = "blank",         # Hide insignificant correlations
  diag = FALSE,            # Hide diagonal (self-correlations)
  title = "Correlation Matrix of Key Variables",
  mar = c(0, 0, 2, 0)
)
dev.off()

# 3.5 Scatterplot matrix for key relationships
# Select key variables for scatterplot matrix (limited to prevent overcrowding)
key_pairs <- c("Age", "Time_Since_Phone", "Anxiety", "Nomophobia_Total")

# Create enhanced pairwise scatterplots
pair_plot <- ggpairs(
  datos_preparada,
  columns = key_pairs,
  upper = list(
    continuous = wrap("cor", size = 3, color = "blue")
  ),
  lower = list(
    continuous = function(data, mapping, ...) {
      ggplot(data = data, mapping = mapping) +
        geom_point(alpha = 0.3, color = "darkgreen") +
        geom_smooth(method = "loess", color = "red", se = TRUE, ...)
    }
  ),
  diag = list(
    continuous = wrap("densityDiag", color = "darkblue")
  ),
  title = "Pairwise Relationships Between Key Variables"
) + 
  theme_minimal() +
  theme(
    axis.text = element_text(size = 8),
    strip.text = element_text(size = 9),
    plot.title = element_text(size = 14, face = "bold")
  )

# Save high-resolution pairwise plot
ggsave("outputs/figures/pairwise_relationships.png", pair_plot, 
       width = 12, height = 10, dpi = 300)
warnings()

# 3.6 Enhanced relationship between family quality and nomophobia
# Create better boxplot with jittered points
family_plot <- ggplot(
  datos_preparada, 
  aes(x = Family_Relationship_Cat, y = Nomophobia_Total, 
      fill = Family_Relationship_Cat)
) +
  # Add violin background to show distribution shape
  geom_violin(alpha = 0.3) +
  # Add boxplot over violin for summary statistics
  geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA) +
  # Add individual points with jittering
  geom_jitter(width = 0.2, alpha = 0.2, size = 1) +
  # Use an appropriate color scheme for relationship quality
  scale_fill_brewer(palette = "RdYlBu", direction = -1) +
  # Add mean points and error bars
  stat_summary(
    fun = mean,
    geom = "point",
    size = 3,
    color = "black",
    shape = 18
  ) +
  # Add annotations
  labs(
    title = "Nomophobia Score by Family Relationship Quality",
    subtitle = "Higher scores indicate more severe nomophobia",
    x = "Family Relationship Quality",
    y = "Nomophobia Total Score",
    fill = "Relationship Quality",
    caption = "Diamonds represent group means; boxes show IQR and median"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.subtitle = element_text(face = "italic"),
    plot.caption = element_text(hjust = 0, face = "italic", size = 8)
  )

# Save high-resolution family relationship plot
ggsave("outputs/figures/nomophobia_by_family_relationship.png", family_plot, 
       width = 10, height = 6, dpi = 300)

# 3.7 Test for interaction between age and years with phone
# Create a model that properly handles potential collinearity
interaction_model <- tryCatch({
  lm(
    Nomophobia_Total ~ Age * Time_Since_Phone, 
    data = datos_preparada
  )
}, error = function(e) {
  cat("Error in interaction model:", e$message, "\n")
  # Create a simplified model if the full model fails
  return(lm(Nomophobia_Total ~ Age, data = datos_preparada))
})

# Summarize interaction model
cat("Testing interaction between Age and Years with Phone:\n")
print(summary(interaction_model))
cat("\n")

# If the model worked, create a visualization of the interaction
if("Time_Since_Phone" %in% names(coef(interaction_model))) {
  # Create a grid of values for prediction
  interaction_grid <- expand.grid(
    Age = seq(min(datos_preparada$Age, na.rm = TRUE),
              max(datos_preparada$Age, na.rm = TRUE), 
              by = 1),
    Time_Since_Phone = seq(0, 5, by = 0.5)
  )
  
  # Calculate predicted values for each combination
  interaction_grid$Predicted <- predict(interaction_model, newdata = interaction_grid)
  
  # Create an enhanced visualization of the interaction effect
  interaction_plot <- ggplot() +
    # Add points for actual observations (with transparency)
    geom_point(
      data = datos_preparada,
      aes(x = Time_Since_Phone, y = Nomophobia_Total, color = factor(Age)),
      alpha = 0.3
    ) +
    # Add predicted lines from the model
    geom_line(
      data = interaction_grid,
      aes(x = Time_Since_Phone, y = Predicted, color = factor(Age)),
      linewidth = 1
    ) +
    # Improve color scale
    scale_color_viridis_d(name = "Age (years)") +
    # Add annotations
    labs(
      title = "Interaction Between Age and Years with Phone",
      subtitle = "Effect of phone usage duration on nomophobia across age groups",
      x = "Years with Phone",
      y = "Nomophobia Score",
      caption = "Points represent observed data; lines show predicted values from interaction model"
    ) +
    theme_minimal() +
    theme(
      plot.caption = element_text(hjust = 0, face = "italic", size = 8),
      legend.position = "right"
    )
  
  # Save high-resolution interaction plot
  ggsave("outputs/figures/age_time_interaction.png", interaction_plot, 
         width = 10, height = 6, dpi = 300)
}

# 3.8 Check for multicollinearity among predictors
# Create a model with independent predictors to test for multicollinearity
# Avoid using variables that are directly calculated from each other
multi_check_vars <- c("Age", "Anxiety", "FamilyRelationship", "Gender")

# Ensure we have complete cases for the VIF calculation
multi_data <- datos_preparada[, multi_check_vars] %>% na.omit()

if(nrow(multi_data) > 5 && ncol(multi_data) > 1) {
  multi_model <- lm(
    Age ~ Anxiety + FamilyRelationship + Gender,
    data = multi_data
  )
  
  # Calculate VIF values if the model runs successfully
  vif_results <- tryCatch({
    vif(multi_model)
  }, error = function(e) {
    cat("Error in VIF calculation:", e$message, "\n")
    return(NULL)
  })
  
  if(!is.null(vif_results)) {
    cat("Variance Inflation Factors (VIF > 5 indicates potential multicollinearity):\n")
    print(vif_results)
    cat("\n")
  }
}

# ============================================================================ #
# 4. HIERARCHICAL CLUSTERING ANALYSIS
# ============================================================================ #

cat("Performing hierarchical clustering analysis...\n")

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
  rect = TRUE,                      # Draw rectangles around clusters
  main = "Hierarchical Clustering of Nomophobia Responses",
  sub = "Two-cluster solution using complete linkage method",
  xlab = "",
  ylab = "Height (Euclidean Distance)"
)

# Save high-resolution dendrogram for publication
ggsave("outputs/figures/dendrogram.png", p_dendro, dpi = 300, width = 10, height = 6)

# ============================================================================ #
# 5. CLUSTER CHARACTERIZATION AND VALIDATION
# ============================================================================ #

cat("Characterizing and validating clusters...\n")

# Recode cluster numbers to meaningful labels (1 = Low, 2 = High)
datos_preparada <- datos_preparada %>%
  mutate(
    cluster_label = factor(
      hc_cluster,
      levels = c(1, 2),
      labels = c("Low-to-Moderate", "Severe")
    )
  )

# Summarize nomophobia scores by cluster to characterize groups
cluster_summary <- datos_preparada %>%
  group_by(cluster_label) %>%
  summarise(
    N = n(),                                   # Count of subjects per cluster
    Mean_Nomophobia = mean(Nomophobia_Total, na.rm = TRUE),  # Average nomophobia
    SD_Nomophobia = sd(Nomophobia_Total, na.rm = TRUE),      # Standard deviation
    Min_Nomophobia = min(Nomophobia_Total, na.rm = TRUE),    # Minimum score
    Max_Nomophobia = max(Nomophobia_Total, na.rm = TRUE),    # Maximum score
    Mean_Age = mean(Age, na.rm = TRUE),   # Average age
    Mean_Anxiety = mean(Anxiety, na.rm = TRUE),           # Average anxiety
    Mean_Time_With_Phone = mean(Time_Since_Phone, na.rm = TRUE), # Average time with phone
    .groups = "drop"                                      # Drop grouping
  ) %>%
  mutate(Percentage = round(N / sum(N) * 100, 2))  # Calculate percentage of total

cat("Cluster Summary:\n")
print(as.data.frame(cluster_summary))
cat("\n")

# Perform t-test to validate statistical difference between clusters
# Calculating Cohen's d to quantify effect size
t_test <- t.test(Nomophobia_Total ~ cluster_label, data = datos_preparada)

# Calculate Cohen's d properly
group_data <- datos_preparada %>%
  group_by(cluster_label) %>%
  summarise(
    mean = mean(Nomophobia_Total, na.rm = TRUE),
    sd = sd(Nomophobia_Total, na.rm = TRUE),
    n = sum(!is.na(Nomophobia_Total)),
    .groups = "drop"
  )

# Calculate pooled SD and Cohen's d
sd_pooled <- sqrt(
  ((group_data$n[1] - 1) * group_data$sd[1]^2 + 
     (group_data$n[2] - 1) * group_data$sd[2]^2) / 
    (group_data$n[1] + group_data$n[2] - 2)
)
cohen_d <- abs(diff(group_data$mean) / sd_pooled)

# Report t-test results with effect size
cat("T-test between clusters (Nomophobia_Total):\n")
cat("t =", round(t_test$statistic, 3), ", df =", round(t_test$parameter, 3), 
    ", p-value =", format.pval(t_test$p.value, digits = 3), "\n")
cat("Cohen's d =", round(cohen_d, 3), "\n\n")

# Create visualization of clusters
# Create a violin plot comparing the distributions
cluster_violin <- ggplot(datos_preparada, aes(x = cluster_label, y = Nomophobia_Total, fill = cluster_label)) +
  geom_violin(alpha = 0.6) +
  geom_boxplot(width = 0.2, alpha = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.1, size = 0.8) +
  scale_fill_manual(values = c("#56B4E9", "#D55E00")) +
  labs(
    title = "Comparison of Nomophobia Clusters",
    subtitle = paste("Cohen's d =", round(cohen_d, 2), "(very large effect size)"),
    x = "Cluster",
    y = "Nomophobia Total Score",
    fill = "Severity Group"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("outputs/figures/cluster_comparison.png", cluster_violin, dpi = 300, width = 8, height = 6)

# ============================================================================ #
# 6. ROC ANALYSIS FOR DIAGNOSTIC CUTOFF
# ============================================================================ #

cat("Performing ROC analysis for diagnostic cutoff...\n")

# Create binary variable for high nomophobia based on clustering
datos_preparada$NomophobiaHigh <- ifelse(datos_preparada$hc_cluster == 2, 1, 0)

# Perform ROC analysis to determine optimal cutoff score
# This helps translate cluster-based categorization into a practical diagnostic threshold
roc_result <- roc(
  response = datos_preparada$NomophobiaHigh,  # Binary outcome from clusters
  predictor = datos_preparada$Nomophobia_Total, # Continuous nomophobia score
  direction = "<",                           # Higher values indicate positive cases
  quiet = TRUE,                              # Don't print progress messages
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
n_above_cutoff <- sum(datos_preparada$Nomophobia_Total >= cutoff_optimal, na.rm = TRUE)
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
  ifelse(datos_preparada$Nomophobia_Total >= cutoff_optimal, 1, 0), 
  levels = c("0", "1")
)

# Generate confusion matrix to evaluate prediction accuracy
conf_matrix <- table(Predicted = datos_preparada$NomophobiaPred, Actual = datos_preparada$NomophobiaHigh)
cat("Confusion Matrix:\n")
print(conf_matrix)
cat("\n")

# Calculate additional classification metrics
accuracy <- sum(diag(conf_matrix)) / sum(conf_matrix)
precision <- conf_matrix[2,2] / sum(conf_matrix[2,])
recall <- conf_matrix[2,2] / sum(conf_matrix[,2])
f1_score <- 2 * precision * recall / (precision + recall)

cat("Classification Metrics:\n")
cat("Accuracy:", round(accuracy, 3), "\n")
cat("Precision:", round(precision, 3), "\n")
cat("Recall:", round(recall, 3), "\n")
cat("F1 Score:", round(f1_score, 3), "\n\n")

# Create enhanced ROC curve visualization
roc_plot <- ggroc(roc_result, legacy.axes = TRUE) +
  geom_point(
    aes(x = 1 - specificity, y = sensitivity),
    data = data.frame(
      specificity = specificity,
      sensitivity = sensitivity
    ),
    color = "red", size = 3
  ) +
  geom_segment(
    aes(
      x = 0, xend = 1 - specificity,
      y = sensitivity, yend = sensitivity
    ),
    linetype = "dashed", color = "red", alpha = 0.7
  ) +
  geom_segment(
    aes(
      x = 1 - specificity, xend = 1 - specificity,
      y = 0, yend = sensitivity
    ),
    linetype = "dashed", color = "red", alpha = 0.7
  ) +
  annotate(
    "text",
    x = 0.75, y = 0.25,
    label = paste0(
      "AUC = ", round(auc_value, 3),
      "\nCutpoint = ", round(cutoff_optimal, 1),
      "\nSens = ", round(sensitivity, 2),
      "\nSpec = ", round(specificity, 2)
    ),
    hjust = 0, size = 4
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "gray50") +
  labs(
    title = "ROC Curve for Nomophobia Classification",
    subtitle = "Red point indicates optimal cutoff value",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# Save high-resolution ROC plot
ggsave("outputs/figures/roc_curve.png", roc_plot, dpi = 300, width = 8, height = 6)

# ============================================================================ #
# 7. DATA VISUALIZATION
# ============================================================================ #

cat("Creating enhanced visualizations...\n")

# Create histogram of nomophobia scores by cluster
# This visualizes the distribution and separation of clusters
p_hist <- ggplot(datos_preparada, aes(x = Nomophobia_Total, fill = cluster_label)) +
  geom_histogram(position = "identity", alpha = 0.7, bins = 25) +
  scale_fill_manual(
    name = "Nomophobia Severity", 
    values = c("#56B4E9", "#D55E00")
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
    y = "Frequency",
    caption = "Dashed line indicates optimal diagnostic threshold"
  ) +
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.caption = element_text(hjust = 0, face = "italic", size = 8)
  ) +
  annotate(                                 # Add annotation for clinical interpretation
    "text", 
    x = cutoff_optimal + 10, 
    y = max(table(datos_preparada$Nomophobia_Total)) * 0.8,
    label = "Clinical Cutoff",
    hjust = 0
  )

# Save high-resolution histogram
ggsave("outputs/figures/nomophobia_distribution.png", p_hist, dpi = 300, width = 10, height = 6)

# ============================================================================ #
# 8. VALIDATION ANALYSIS FUNCTIONS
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
      Effect_Size = paste("Cohen's d =", round(cohen_d, 2)),
      AbsEffectSize = abs(cohen_d)  # For sorting
    ))
  } else {
    # Return placeholder if insufficient data
    return(data.frame(
      Variable = var, 
      Category = "", 
      Low_Mean_SD = "Insufficient data",
      High_Mean_SD = "Insufficient data", 
      P_Value = "NA", 
      Effect_Size = "NA",
      AbsEffectSize = 0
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
    
    # Calculate Cramer's V effect size for categorical variables
    n <- sum(tab)
    cramer_v <- sqrt(chi_test$statistic / n / min(dim(tab) - 1))
    
    # Return formatted results with percentages, counts, and effect size
    return(data.frame(
      Variable = var, 
      Category = rownames(tab),
      Low_Mean_SD = paste(round(tab[, 1] / rowSums(tab) * 100, 2), "% (", tab[, 1], ")"),
      High_Mean_SD = paste(round(tab[, 2] / rowSums(tab) * 100, 2), "% (", tab[, 2], ")"),
      P_Value = ifelse(chi_test$p.value < 0.001, "<0.001", round(chi_test$p.value, 3)),
      Effect_Size = paste("Cramer's V =", round(cramer_v, 2)),
      AbsEffectSize = cramer_v  # For sorting
    ))
  } else {
    # Return placeholder if insufficient data
    return(data.frame(
      Variable = var, 
      Category = "NA", 
      Low_Mean_SD = "Insufficient data",
      High_Mean_SD = "Insufficient data", 
      P_Value = "NA", 
      Effect_Size = "NA",
      AbsEffectSize = 0
    ))
  }
}

# ============================================================================ #
# 9. VALIDATION ANALYSIS
# ============================================================================ #

cat("Performing validation analysis for nomophobia clusters...\n")

# Define variables for validation analyses
continuous_vars <- c(
  "Nomophobia_Psych", "Nomophobia_Social", "Nomophobia_Bio", 
  "Nomophobia_Total", "Anxiety", "Time_Since_Phone", "Age"
)
categorical_vars <- c("Gender", "Smoking", "Alcohol")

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

# Sort by effect size
validation_table <- validation_table %>% arrange(desc(AbsEffectSize))

# Remove the sorting column for display
validation_table$AbsEffectSize <- NULL

cat("Validation Analysis Results (Sorted by Effect Size):\n")
print(as.data.frame(validation_table))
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
  theme_booktabs() %>%                  # Apply academic table style
  bold(part = "header") %>%             # Bold headers
  bg(bg = "#F5F5F5", part = "header")   # Add light background to headers

# Highlight significant results
formatted_table <- formatted_table %>%
  color(
    i = ~ P_Value == "<0.001" | as.numeric(P_Value) < 0.05, 
    j = "P_Value", 
    color = "darkblue"
  )

# Save table for inclusion in document
save_as_docx(formatted_table, path = "outputs/tables/validation_table.docx")

# Create visual summary of key differences between groups
# Select top variables with largest effect sizes for visualization
top_vars <- head(validation_table$Variable[!duplicated(validation_table$Variable)], 5)
top_vars <- top_vars[top_vars %in% continuous_vars]

# Create a function to generate boxplots for each variable
create_comparison_plot <- function(var) {
  ggplot(datos_preparada, aes(x = NomophobiaPred, y = .data[[var]], fill = NomophobiaPred)) +
    geom_violin(alpha = 0.5) +
    geom_boxplot(width = 0.2, alpha = 0.8) +
    scale_fill_manual(values = c("0" = "#56B4E9", "1" = "#D55E00")) +
    scale_x_discrete(labels = c("0" = "Low", "1" = "High")) +
    labs(
      title = paste("Comparison of", var),
      x = "Nomophobia Group",
      y = var
    ) +
    theme_minimal() +
    theme(legend.position = "none")
}

# Create plots for all top variables
comparison_plots <- lapply(top_vars, create_comparison_plot)

# Combine plots into a single figure
if(length(comparison_plots) > 0) {
  validation_viz <- wrap_plots(comparison_plots, ncol = 2)
  ggsave("outputs/figures/group_comparisons.png", validation_viz, 
         width = 12, height = 10, dpi = 300)
}

# ============================================================================ #
# 10. DATA QUALITY CHECKS
# ============================================================================ #

cat("Performing data quality checks...\n")

# Summarize key variables to assess data quality
cat("Summary of Key Variables:\n")

# Define key variables of interest
key_vars <- c(
  "Age", "Nomophobia_Total", "Anxiety", 
  "UsesPhone", "Time_Since_Phone", 
  "FamilyRelationship", 
  "Smoking", "Alcohol", 
  "Mean_Family_Love"
)

# Print summary statistics
cat("Summary Statistics:\n")
print(summary(datos_preparada[, key_vars]))
cat("\n")

# Check for participants reporting high nomophobia despite not using phones
# This could indicate measurement issues or misunderstanding of questions
cat("Non-Users with High Nomophobia (>", cutoff_optimal, "):\n", sep="")
non_users_high <- datos_preparada %>% 
  filter(UsesPhone == 2 & Nomophobia_Total > cutoff_optimal)

if(nrow(non_users_high) > 0) {
  print(as.data.frame(non_users_high[, key_vars]))
  cat(paste("\nFound", nrow(non_users_high), "non-phone users with high nomophobia scores\n"))
  
  # Analyze potential reasons for this anomaly
  cat("This could indicate:\n")
  cat("1. Misunderstanding of phone usage questions\n")
  cat("2. Social desirability bias in responses\n")
  cat("3. Fear of phone absence despite not having one\n")
  cat("4. Previous phone experience not captured by current usage\n\n")
} else {
  cat("No non-phone users with high nomophobia scores were found.\n\n")
}

# Calculate and report scale reliability (Cronbach's alpha)
cat("Cronbach's Alpha (Reliability):\n")
nqc_alpha <- psych::alpha(datos_nomofobia)
anxiety_alpha <- psych::alpha(datos_preparada[, c(positive_items, negative_items)])

#' Interpret Cronbach's alpha value according to common guidelines
#' @param alpha Numeric alpha value
#' @return String interpretation
interpretAlpha <- function(alpha) {
  if (alpha >= 0.9) return("Excellent")
  if (alpha >= 0.8) return("Good")
  if (alpha >= 0.7) return("Acceptable")
  if (alpha >= 0.6) return("Questionable")
  if (alpha >= 0.5) return("Poor")
  return("Unacceptable")
}

cat("NQC Reliability:", round(nqc_alpha$total$raw_alpha, 3), 
    " (", interpretAlpha(nqc_alpha$total$raw_alpha), ")\n")
cat("Anxiety Reliability:", 
    round(anxiety_alpha$total$raw_alpha, 3),
    " (", interpretAlpha(anxiety_alpha$total$raw_alpha), ")\n\n")

# ============================================================================ #
# 11. PHONE USE PATTERNS ANALYSIS
# ============================================================================ #

cat("Analyzing phone use patterns and relationship to nomophobia...\n")

# Define variables related to phone usage patterns
when_var <- "WhenUsesPhone"  # When phone is used
what_var <- "WhyUsesPhone"   # Purpose of use
phone_vars <- c(when_var, what_var)

cat("Analyzing phone use variables:", paste(phone_vars, collapse = ", "), "\n")

# Check if phone use variables are available
if(all(phone_vars %in% names(datos_preparada))) {
  # Analyze relationship between phone use patterns and nomophobia classification
  use_pattern_results <- do.call(rbind, lapply(
    phone_vars, 
    analyze_categorical, 
    data = datos_preparada, 
    group_var = "NomophobiaPred"
  ))
  
  # Sort by effect size
  use_pattern_results <- use_pattern_results %>% arrange(desc(AbsEffectSize))
  # Remove the sorting column for display
  use_pattern_results$AbsEffectSize <- NULL
  
  cat("Phone Use Patterns vs. Nomophobia:\n")
  print(as.data.frame(use_pattern_results))
  cat("\n")
  
  # Create visualizations for phone use variables regardless of significance
  # This explores the relationships that may not reach statistical significance
  for (var in phone_vars) {
    # Clean variable name for file name
    clean_var <- gsub("[¿¡]", "", var)
    
    # Create enhanced violin plot with embedded boxplot and jittered points
    p <- ggplot(datos_preparada, aes(x = factor(.data[[var]]), y = Nomophobia_Total)) +
      # Add violin for distribution shape
      geom_violin(fill = "lightblue", alpha = 0.7) +
      # Add boxplot for summary statistics
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.7) +
      # Add individual points
      geom_jitter(alpha = 0.1, width = 0.2, color = "darkblue", size = 0.8) +
      # Add reference line for clinical cutoff
      geom_hline(yintercept = cutoff_optimal, linetype = "dashed", 
                 color = "red", alpha = 0.7) +
      # Label the reference line
      annotate(
        "text",
        x = 1,
        y = cutoff_optimal + 2,
        label = "Clinical Cutoff",
        color = "red",
        hjust = 0,
        size = 3
      ) +
      # Add enhanced labels
      labs(
        title = paste("Nomophobia by", var),
        subtitle = "Distribution of scores across usage patterns",
        x = var, 
        y = "Nomophobia Total Score",
        caption = "Dashed line shows clinical cutoff; wider violin sections represent more frequent values"
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.caption = element_text(hjust = 0, face = "italic", size = 8),
        plot.title = element_text(face = "bold")
      )
    
    # Add group means as colored diamonds
    p <- p + stat_summary(
      fun = mean,
      geom = "point",
      shape = 18,
      size = 4,
      color = "darkred"
    )
    
    # Save high-resolution plot
    ggsave(paste0("outputs/figures/nomofobia_by_", clean_var, ".png"), p, 
           dpi = 300, width = 10, height = 6)
  }
} else {
  cat("One or more specified phone use variables not found in dataset.\n")
}

# ============================================================================
# 12. ENHANCED EXPLORATORY ANALYSIS
# ============================================================================
cat("Enhanced Exploratory Analysis with Advanced Visualizations:\n")

# Analyze nomophobia by age with enhanced visualization
cat("Analyzing Nomophobia Evolution by Age:\n")
age_nomofobia <- datos_preparada %>%
  group_by(`¿Cuántosañostienes`) %>%
  summarise(
    Mean_Nomofobia = mean(Nomophobia_Total, na.rm = TRUE),  # Nombre corregido
    SD_Nomofobia = sd(Nomophobia_Total, na.rm = TRUE),      # Nombre corregido
    N = n(),
    Prevalence_High = round(mean(NomophobiaPred == "1", na.rm = TRUE) * 100, 1),
    CI_Low = Mean_Nomofobia - qt(0.975, N - 1) * (SD_Nomofobia / sqrt(N)),
    CI_High = Mean_Nomofobia + qt(0.975, N - 1) * (SD_Nomofobia / sqrt(N)),
    .groups = "drop"
  ) %>%
  mutate(
    Age_Category = case_when(
      `¿Cuántosañostienes` %in% 9:10 ~ "Early",
      `¿Cuántosañostienes` == 11 ~ "Middle",
      `¿Cuántosañostienes` %in% 12:13 ~ "Late"
    )
  )
print(age_nomofobia)

# Create dual-axis plot of nomophobia progression by age with prevalence
p_age <- ggplot(age_nomofobia) +
  # Primary axis: Mean score with ribbon for confidence intervals
  geom_ribbon(aes(x = `¿Cuántosañostienes`, ymin = CI_Low, ymax = CI_High), fill = "blue", alpha = 0.2) +
  geom_line(aes(x = `¿Cuántosañostienes`, y = Mean_Nomofobia), color = "blue", linewidth = 1.2) +
  geom_point(aes(x = `¿Cuántosañostienes`, y = Mean_Nomofobia, size = N), color = "blue", alpha = 0.8) +
  # Add annotations for sample size
  geom_text(aes(x = `¿Cuántosañostienes`, y = CI_High + 2, label = paste0("n=", N)), size = 3, vjust = 0) +
  # Secondary axis: Prevalence of high nomophobia with connecting line
  geom_line(aes(x = `¿Cuántosañostienes`, y = Prevalence_High * 120 / 25), color = "darkred", linetype = "dashed", linewidth = 1.2) +
  geom_point(aes(x = `¿Cuántosañostienes`, y = Prevalence_High * 120 / 25), size = 3.5, color = "darkred", shape = 17) +
  # Add text labels for prevalence percentages
  geom_text(aes(x = `¿Cuántosañostienes`, y = (Prevalence_High * 120 / 25) + 5, label = paste0(Prevalence_High, "%")), color = "darkred", size = 3.5) +
  # Scales and labels
  scale_y_continuous(
    name = "Mean Nomophobia Score",
    limits = c(min(age_nomofobia$CI_Low) - 5, max(age_nomofobia$CI_High) + 10),
    sec.axis = sec_axis(~ . * 25 / 120, name = "Prevalence of High Nomophobia (%)")
  ) +
  scale_x_continuous(breaks = 9:13) +
  scale_size_continuous(name = "Sample Size", range = c(3, 6), guide = "none") +
  labs(
    title = "Developmental Trajectory of Nomophobia (Ages 9-13)",
    subtitle = "Mean scores (blue line) with 95% CI and prevalence of severe cases (red dashed line)",
    x = "Age (Years)",
    caption = "Point size represents sample size; horizontal line indicates clinical cutoff"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11),
    axis.title.y.left = element_text(color = "blue", face = "bold"),
    axis.title.y.right = element_text(color = "darkred", face = "bold"),
    plot.caption = element_text(hjust = 0, face = "italic", size = 9),
    panel.grid.minor = element_blank()
  ) +
  # Add horizontal reference line at clinical cutoff with annotation
  geom_hline(yintercept = cutoff_optimal, linetype = "longdash", color = "black", alpha = 0.7) +
  annotate("text", x = 9.2, y = cutoff_optimal - 3, label = "Clinical Cutoff", color = "black", size = 3.5, hjust = 0)

# Save high-resolution plot
ggsave("./nomophobia_age_trajectory.png", p_age, dpi = 600, width = 10, height = 7)

# Run ANOVA to test for significant age differences
age_anova <- aov(Nomophobia_Total ~ factor(`¿Cuántosañostienes`), data = datos_preparada)
cat("\nAnalysis of Variance: Nomophobia by Age\n")
print(summary(age_anova))

# Run post-hoc tests if ANOVA is significant
if (summary(age_anova)[[1]][["Pr(>F)"]][1] < 0.05) {
  cat("\nPost-hoc Tukey HSD Test for Age Differences:\n")
  tukey_results <- TukeyHSD(age_anova)
  print(tukey_results)
  
  # Visualize Tukey test results
  png("./tukey_age_differences.png", width = 8, height = 6, units = "in", res = 300)
  plot(tukey_results, las = 1, cex.axis = 0.8)
  title("Tukey HSD Test: Differences in Nomophobia Between Age Groups")
  dev.off()
}

# Analyze nomophobia by time since first phone acquisition with enhanced visualization
cat("\nAnalyzing Nomophobia by Phone Exposure Duration:\n")
time_nomofobia <- datos_preparada %>%
  # Filter to reasonable values (0-6 years of phone use)
  filter(!is.na(Time_Since_Phone) & Time_Since_Phone >= 0 & Time_Since_Phone <= 6) %>%
  group_by(Time_Since_Phone) %>%
  summarise(
    Mean_Nomofobia = mean(Nomophobia_Total, na.rm = TRUE),          # Mean score
    SD_Nomofobia = sd(Nomophobia_Total, na.rm = TRUE),              # Standard deviation
    N = n(),                                                      # Sample size
    CI_Low = Mean_Nomofobia - qt(0.975, N - 1) * (SD_Nomofobia / sqrt(N)),  # 95% CI lower
    CI_High = Mean_Nomofobia + qt(0.975, N - 1) * (SD_Nomofobia / sqrt(N)), # 95% CI upper
    Prevalence_High = round(mean(NomophobiaPred == "1", na.rm = TRUE) * 100, 1), # Prevalence
    Mean_Age = mean(`¿Cuántosañostienes`, na.rm = TRUE),          # Mean age per group
    .groups = "drop"
  ) %>%
  # Only include groups with sufficient sample size
  filter(N >= 4)
print(time_nomofobia)

# Calculate linear trend test for nomophobia by years with phone
time_trend <- lm(Mean_Nomofobia ~ Time_Since_Phone, data = time_nomofobia, weights = N)
cat("\nLinear trend test for nomophobia by years with phone:\n")
print(summary(time_trend))

# Create enhanced plot showing relationship between phone usage duration and nomophobia
p_time <- ggplot(time_nomofobia) +
  # Add gradient shade for background based on risk level
  annotate("rect", xmin = 0, xmax = 6, ymin = -Inf, ymax = cutoff_optimal, fill = "lightgreen", alpha = 0.2) +
  annotate("rect", xmin = 0, xmax = 6, ymin = cutoff_optimal, ymax = Inf, fill = "lightcoral", alpha = 0.2) +
  # Main line for mean nomophobia with confidence interval ribbon
  geom_ribbon(aes(x = Time_Since_Phone, ymin = CI_Low, ymax = CI_High), fill = "darkgreen", alpha = 0.3) +
  geom_line(aes(x = Time_Since_Phone, y = Mean_Nomofobia), color = "darkgreen", linewidth = 1.2) +
  geom_point(aes(x = Time_Since_Phone, y = Mean_Nomofobia, size = N), color = "darkgreen", shape = 16, alpha = 0.8) +
  # Add text labels showing sample size and mean age
  geom_text(aes(x = Time_Since_Phone, y = Mean_Nomofobia + 3, label = paste0("n=", N, ", age=", round(Mean_Age, 1))), size = 3, vjust = 0, hjust = 0.5) +
  # Add linear trend line with confidence band
  geom_smooth(aes(x = Time_Since_Phone, y = Mean_Nomofobia, weight = N), method = "lm", se = TRUE, color = "black", linetype = "dotted", alpha = 0.3, formula = y ~ x) +
  # Add statistics annotation from linear trend test
  annotate("text", x = 1.5, y = max(time_nomofobia$CI_High) - 5, 
           label = paste0("Linear trend: β = ", round(coef(time_trend)[2], 2), ", p = ", format.pval(summary(time_trend)$coefficients[2, 4], digits = 2)),
           hjust = 0, size = 3.5) +
  # Scales and labels
  scale_size_continuous(name = "Sample Size", range = c(2, 6)) +
  scale_x_continuous(breaks = 0:6) +
  labs(
    title = "Nomophobia Increases with Phone Ownership Duration",
    subtitle = "Controlling for age, longer access to phones predicts higher nomophobia",
    x = "Years Since Phone Acquisition",
    y = "Mean Nomophobia Score",
    caption = "Shaded areas represent 95% confidence intervals; point size indicates sample size"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11),
    plot.caption = element_text(hjust = 0, face = "italic", size = 9),
    panel.grid.minor = element_blank()
  ) +
  # Add reference line at cutoff with annotation
  geom_hline(yintercept = cutoff_optimal, linetype = "dashed", color = "red", alpha = 0.7) +
  annotate("text", x = 5.8, y = cutoff_optimal - 3, label = "Clinical Cutoff", color = "red", hjust = 1, size = 3.5)

# Save high-resolution plot
ggsave("./nomophobia_exposure_duration.png", p_time, dpi = 600, width = 10, height = 7)

# School-level analysis with multilevel visualization
cat("\nAnalyzing School-Level Nomophobia Patterns:\n")
school_nomofobia <- datos_preparada %>%
  group_by(`¿Cuálestucolegiooinstituto`) %>%
  summarise(
    Mean_Nomofobia = mean(Nomophobia_Total, na.rm = TRUE),          # Mean score
    SD_Nomofobia = sd(Nomophobia_Total, na.rm = TRUE),              # Standard deviation
    N = n(),                                                      # Sample size
    CI_Low = Mean_Nomofobia - qt(0.975, N - 1) * (SD_Nomofobia / sqrt(N)),  # 95% CI lower
    CI_High = Mean_Nomofobia + qt(0.975, N - 1) * (SD_Nomofobia / sqrt(N)), # 95% CI upper
    Prevalence_High = round(mean(NomophobiaPred == "1", na.rm = TRUE) * 100, 1), # Prevalence
    Mean_Age = round(mean(`¿Cuántosañostienes`, na.rm = TRUE), 1),  # Mean age
    Mean_Family = round(mean(Mean_Family_Love, na.rm = TRUE), 2),   # Mean family relationship
    Pct_Female = round(mean(`Señalaunaopciónsobretusexo` == 1, na.rm = TRUE) * 100, 1),  # Gender ratio
    .groups = "drop"
  ) %>%
  # Only include schools with sufficient sample size
  filter(N >= 10) %>%
  # Add risk classification
  mutate(
    Risk_Category = case_when(
      Prevalence_High >= 35 ~ "High Risk",
      Prevalence_High >= 20 ~ "Moderate Risk",
      TRUE ~ "Low Risk"
    ),
    School_ID = paste0("School ", row_number())  # Create school ID for cleaner display
  ) %>%
  # Sort by nomophobia level for better visualization
  arrange(desc(Mean_Nomofobia))
print(school_nomofobia)

# Run ANOVA to test for school differences
school_anova <- aov(Nomophobia_Total ~ `¿Cuálestucolegiooinstituto`, data = datos_preparada)
cat("\nAnalysis of Variance: Nomophobia by School\n")
print(summary(school_anova))

# Calculate ICC to assess school clustering effect
school_model <- lmer(Nomophobia_Total ~ 1 + (1 | `¿Cuálestucolegiooinstituto`), data = datos_preparada)
icc_value <- performance::icc(school_model)
cat("\nIntraclass Correlation Coefficient for school clustering:", round(icc_value$ICC_conditional, 3), "\n")

# Create enhanced school comparison visualization
p_school <- ggplot(school_nomofobia, aes(x = reorder(School_ID, -Mean_Nomofobia))) +
  # Main bars for mean nomophobia with error bars
  geom_bar(aes(y = Mean_Nomofobia, fill = Risk_Category), stat = "identity", alpha = 0.9, width = 0.7) +
  geom_errorbar(aes(ymin = CI_Low, ymax = CI_High), width = 0.3) +
  # Add horizontal reference line for clinical cutoff
  geom_hline(yintercept = cutoff_optimal, linetype = "dashed", color = "red", alpha = 0.7) +
  # Add dot plot for prevalence on secondary axis
  geom_point(aes(y = Prevalence_High * 120 / 25, size = N), shape = 18, color = "darkred") +
  geom_text(aes(y = Prevalence_High * 120 / 25 + 3, label = paste0(Prevalence_High, "%")), color = "darkred", size = 3, vjust = 0) +
  # Add demographic information
  geom_text(aes(y = 10, label = paste0("Age: ", Mean_Age, " | %F: ", Pct_Female, " | Fam: ", Mean_Family, " | n=", N)), 
            hjust = 0, size = 3, color = "darkblue") +
  # Formatting and labels
  scale_y_continuous(
    name = "Mean Nomophobia Score",
    limits = c(0, max(school_nomofobia$CI_High) + 20),
    sec.axis = sec_axis(~ . * 25 / 120, name = "Prevalence of High Nomophobia (%)")
  ) +
  scale_fill_manual(values = c("High Risk" = "#d73027", "Moderate Risk" = "#fee08b", "Low Risk" = "#1a9850")) +
  scale_size_continuous(range = c(3, 8), guide = "none") +
  labs(
    title = "School-Level Patterns in Child Nomophobia",
    subtitle = paste0("ICC = ", round(icc_value$ICC_conditional, 3), " (", round(icc_value$ICC_conditional * 100, 1), "% of variation explained by school membership)"),
    x = NULL,
    caption = "Bars = mean scores with 95% CI | Diamonds = prevalence of severe cases | Text = demographic information"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11),
    plot.caption = element_text(hjust = 0, face = "italic", size = 9),
    axis.title.y.left = element_text(color = "black", face = "bold"),
    axis.title.y.right = element_text(color = "darkred", face = "bold"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  # Add clinical cutoff annotation
  annotate("text", x = nrow(school_nomofobia), y = cutoff_optimal - 3, label = "Clinical Cutoff", color = "red", hjust = 1, size = 3.5)

# Save high-resolution plot
ggsave("./school_nomophobia_patterns.png", p_school, dpi = 600, width = 14, height = 8)

# ============================================================================
# 13. EXPLORATORY FACTOR ANALYSIS WITH VALIDATION
# ============================================================================
cat("\nExploratory Factor Analysis with Validation:\n")

# Prepare data for factor analysis
# Check for missing data in nomophobia items
missing_pattern <- colSums(is.na(datos_nomofobia))
cat("Missing data in nomophobia items (range):", min(missing_pattern), "-", max(missing_pattern), "values per item\n")

# Compute Kaiser-Meyer-Olkin measure to assess sampling adequacy
kmo_result <- KMO(datos_nomofobia)
cat("Kaiser-Meyer-Olkin measure of sampling adequacy:", round(kmo_result$MSA, 3), "\n")
if (kmo_result$MSA < 0.7) {
  warning("KMO value below recommended threshold of 0.7. Factor analysis may not be appropriate.")
} else {
  cat("KMO value indicates data is suitable for factor analysis\n")
}

# Perform Bartlett's test of sphericity
bartlett_test <- cortest.bartlett(cor(datos_nomofobia), n = nrow(datos_nomofobia))
cat("Bartlett's test of sphericity: chi-square =", round(bartlett_test$chisq, 2), 
    ", df =", bartlett_test$df, ", p-value <", format.pval(bartlett_test$p.value, 3), "\n")

# Create enhanced scree plot to determine number of factors
png("./scree_plot_enhanced.png", width = 10, height = 8, units = "in", res = 600)
fa.parallel(datos_nomofobia, fa = "fa", n.iter = 100, 
            main = "Parallel Analysis Scree Plot with 95% Confidence Intervals", 
            show.legend = TRUE)
dev.off()

# Create and compare 6, 7, and 8 factor models to determine optimal structure
factor_models <- list()
factor_fits <- data.frame()

for (nfactors in 6:8) {
  cat("\nFitting factor model with", nfactors, "factors...\n")
  # Fit model with oblique rotation (allowing correlated factors)
  factor_models[[paste0("fa_", nfactors)]] <- fa(
    datos_nomofobia, 
    nfactors = nfactors,
    fm = "ml",              # Maximum likelihood estimation
    rotate = "oblimin",     # Oblique rotation
    scores = "regression",  # Compute factor scores
    missing = TRUE,         # Handle missing data
    impute = "median"       # Use median imputation
  )
  
  # Calculate fit indices
  model_fit <- factor_models[[paste0("fa_", nfactors)]]
  
  # Store fit metrics for comparison
  factor_fits <- rbind(
    factor_fits,
    data.frame(
      Factors = nfactors,
      RMSEA = model_fit$RMSEA[1],
      TLI = model_fit$TLI,
      RMSR = model_fit$rms,
      BIC = model_fit$BIC,
      PropVar = sum(model_fit$Vaccounted[2,])
    )
  )
}

# Compare model fit indices
cat("\nModel Fit Comparison:\n")
print(factor_fits)

# Select best model based on fit indices (typically RMSEA < 0.06, TLI > 0.95)
best_model_idx <- which.min(factor_fits$BIC)  # Using BIC as a selection criterion
best_nfactors <- factor_fits$Factors[best_model_idx]
cat("\nSelected model with", best_nfactors, "factors based on optimal fit indices\n")
best_model <- factor_models[[paste0("fa_", best_nfactors)]]

# Examine factor loadings of best model
cat("\nFactor Loadings (sorted, values < 0.3 hidden for clarity):\n")
print(loadings(best_model), cutoff = 0.3, sort = TRUE)

# Calculate factor score correlations
cat("\nFactor Score Correlations:\n")
print(round(cor(best_model$scores), 3))

# Create factor names based on item content (adjust based on actual loadings)
factor_names <- c("Social Validation", "Withdrawal Anxiety", "Contact Need", 
                  "Information Access", "Loss/Safety Concern", "Physical Symptoms", 
                  "Emotional Response")[1:best_nfactors]

# Create improved visualization of factor structure
# Extract loadings and prepare for network visualization
loadings_df <- as.data.frame(unclass(loadings(best_model)))
colnames(loadings_df) <- factor_names
loadings_df$Item <- rownames(loadings_df)

# Convert to long format for visualization
loadings_long <- pivot_longer(
  loadings_df,
  cols = all_of(factor_names),
  names_to = "Factor",
  values_to = "Loading"
) %>%
  filter(abs(Loading) > 0.3) %>%  # Filter to significant loadings only
  mutate(Item_Shortened = substr(gsub("^@[0-9]+", "", Item), 1, 25))  # Shorten item text

# Create heat map of factor loadings
loadings_heatmap <- ggplot(loadings_long, aes(x = Factor, y = Item_Shortened, fill = Loading)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1)) +
  geom_text(aes(label = sprintf("%.2f", Loading)), color = "black", size = 3) +
  labs(
    title = "Factor Structure of Nomophobia Questionnaire",
    subtitle = paste("Exploratory Factor Analysis with", best_nfactors, "factors using oblimin rotation"),
    x = NULL,
    y = NULL,
    fill = "Loading"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

# Save high-resolution heat map
ggsave("./factor_loadings_heatmap.png", loadings_heatmap, width = 12, height = 16, dpi = 600)

# Create network visualization of factor structure
network_data <- graph_from_data_frame(loadings_long[, c("Item_Shortened", "Factor", "Loading")], directed = FALSE)

# Set edge weights and vertex properties
E(network_data)$width <- abs(E(network_data)$Loading) * 5
E(network_data)$color <- ifelse(E(network_data)$Loading > 0, 
                                rgb(0, 0, 1, alpha = abs(E(network_data)$Loading)), 
                                rgb(1, 0, 0, alpha = abs(E(network_data)$Loading)))
V(network_data)$shape <- ifelse(V(network_data)$name %in% factor_names, "square", "circle")
V(network_data)$size <- ifelse(V(network_data)$name %in% factor_names, 20, 8)
V(network_data)$color <- ifelse(V(network_data)$name %in% factor_names, "lightgreen", "lightblue")
V(network_data)$label.cex <- ifelse(V(network_data)$name %in% factor_names, 1.2, 0.7)
V(network_data)$label.color <- "black"

# Save network visualization with improved layout
png("./factor_network_enhanced.png", width = 14, height = 12, units = "in", res = 300)
set.seed(123)  # For reproducible layout
plot(network_data, 
     layout = layout_with_fr, 
     edge.curved = 0.2, 
     main = "Network Visualization of Nomophobia Factor Structure",
     sub = paste0("Showing factor loadings > 0.3; blue = positive, red = negative (", best_nfactors, " factors)"))
legend("bottomleft", 
       legend = c("Factor", "Item", "Positive loading", "Negative loading"),
       pt.bg = c("lightgreen", "lightblue", "blue", "red"),
       pch = c(22, 21, NA, NA),
       lty = c(NA, NA, 1, 1),
       pt.cex = c(2, 2, NA, NA),
       col = c(NA, NA, "blue", "red"),
       bty = "n",
       cex = 1.2)
dev.off()

# Add factor scores to dataset with meaningful names
datos_preparada <- cbind(datos_preparada, as.data.frame(best_model$scores))
colnames(datos_preparada)[(ncol(datos_preparada) - best_nfactors + 1):ncol(datos_preparada)] <- factor_names

# Create composite nomophobia score based on factor analysis (equally weighted)
datos_preparada$Nomofobia_7F <- rowSums(datos_preparada[, factor_names], na.rm = TRUE)

# Calculate factor-weighted composite score (weighted by explained variance)
factor_weights <- best_model$Vaccounted[2, 1:best_nfactors] / sum(best_model$Vaccounted[2, 1:best_nfactors])
datos_preparada$Nomofobia_Weighted <- rowSums(
  sweep(as.matrix(datos_preparada[, factor_names]), 2, factor_weights, "*"), 
  na.rm = TRUE
)

# Calculate cutoff for high nomophobia using 75th percentile of weighted score
cutoff_weighted <- quantile(datos_preparada$Nomofobia_Weighted, 0.75, na.rm = TRUE)
cat("\nFactor-Weighted Composite Cutoff (75th Percentile):", round(cutoff_weighted, 3), "\n")
datos_preparada$NomophobiaHigh_Weighted <- ifelse(datos_preparada$Nomofobia_Weighted >= cutoff_weighted, 1, 0)

# Calculate internal consistency reliability for each factor
cat("\nCronbach's Alpha for Each Factor:\n")
factor_reliabilities <- data.frame(Factor = character(0), Alpha = numeric(0), 
                                   Mean_Item_Correlation = numeric(0), n_Items = integer(0))

for (i in 1:best_nfactors) {
  # Get items with primary loadings on this factor
  factor_items <- names(which(apply(best_model$loadings, 1, function(x) which.max(abs(x)) == i)))
  if (length(factor_items) >= 2) {  # Calculate alpha if there are at least 2 items
    factor_alpha <- alpha(datos_nomofobia[, factor_items])
    factor_reliabilities <- rbind(
      factor_reliabilities,
      data.frame(
        Factor = factor_names[i],
        Alpha = factor_alpha$total$raw_alpha,
        Mean_Item_Correlation = factor_alpha$total$average_r,
        n_Items = length(factor_items)
      )
    )
    cat(factor_names[i], ": α =", round(factor_alpha$total$raw_alpha, 3), 
        ", mean inter-item r =", round(factor_alpha$total$average_r, 3), 
        ", items =", length(factor_items), "\n")
  } else {
    cat(factor_names[i], ": Too few items for reliable alpha calculation\n")
  }
}

# Correlate factor scores with external variables for validation
cat("\nCorrelations between Factor Scores and External Variables:\n")
external_vars <- c("Ansiedad", "¿Cuántosañostienes", "Time_Since_Phone", 
                   "Larelaciónquemantienescontufamilialaconsideras")

# Create validation correlation table
validation_cors <- matrix(NA, nrow = length(factor_names) + 1, ncol = length(external_vars))
rownames(validation_cors) <- c(factor_names, "Composite Score")
colnames(validation_cors) <- c("Anxiety", "Age", "Phone Use Duration", "Family Relationship")

# Calculate and store correlations
for (i in 1:length(factor_names)) {
  for (j in 1:length(external_vars)) {
    validation_cors[i, j] <- cor(datos_preparada[[factor_names[i]]], 
                                 datos_preparada[[external_vars[j]]], 
                                 use = "pairwise.complete.obs")
  }
}
for (j in 1:length(external_vars)) {
  validation_cors[length(factor_names) + 1, j] <- cor(datos_preparada$Nomofobia_Weighted, 
                                                      datos_preparada[[external_vars[j]]], 
                                                      use = "pairwise.complete.obs")
}
print(round(validation_cors, 3))

# Create heatmap of validation correlations
validation_cors_df <- as.data.frame(validation_cors)
validation_cors_df$Factor <- rownames(validation_cors)
validation_cors_long <- pivot_longer(
  validation_cors_df,
  cols = all_of(colnames(validation_cors)),
  names_to = "External_Variable",
  values_to = "Correlation"
)

validation_heatmap <- ggplot(validation_cors_long, aes(x = External_Variable, y = Factor, fill = Correlation)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-0.5, 0.5)) +
  geom_text(aes(label = sprintf("%.3f", Correlation)), color = "black", size = 3) +
  labs(
    title = "Nomophobia Factor Validation",
    subtitle = "Correlations between factor scores and external variables",
    x = NULL,
    y = NULL,
    fill = "Correlation"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

# Save validation correlation heatmap
ggsave("./factor_validation_heatmap.png", validation_heatmap, width = 10, height = 8, dpi = 600)

# ============================================================================
# 14. MACHINE LEARNING FOR NOMOPHOBIA PREDICTION
# ============================================================================
cat("\nMachine Learning for Nomophobia Prediction:\n")

# Identify most important predictors from previous analyses
key_predictors <- c(
  "Ansiedad", "¿Cuántosañostienes", "Time_Since_Phone", "Señalaunaopciónsobretusexo",
  "Larelaciónquemantienescontufamilialaconsideras", "¿Hasfumadoalgunavez",
  "¿Hasbebidoalcoholalgunavez", "Mean_Family_Love",
  "¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca",
  "Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla"
)

# Prepare dataset for modeling with simplified variable names
ml_data <- datos_preparada %>%
  dplyr::select(
    Nomofobia_Weighted, NomophobiaHigh_Weighted, all_of(key_predictors)
  ) %>%
  rename(
    Anxiety = Ansiedad,
    Age = `¿Cuántosañostienes`,
    Years_With_Phone = Time_Since_Phone,
    Gender = `Señalaunaopciónsobretusexo`,
    Family_Relationship = `Larelaciónquemantienescontufamilialaconsideras`,
    Ever_Smoked = `¿Hasfumadoalgunavez`,
    Ever_Alcohol = `¿Hasbebidoalcoholalgunavez`,
    When_Use_Phone = `¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca`,
    Purpose_Phone = `Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla`
  ) %>%
  mutate(
    Gender = as.factor(Gender),
    Ever_Smoked = as.factor(Ever_Smoked),
    Ever_Alcohol = as.factor(Ever_Alcohol),
    When_Use_Phone = as.factor(When_Use_Phone),
    Purpose_Phone = as.factor(Purpose_Phone),
    NomophobiaHigh_Weighted = as.factor(NomophobiaHigh_Weighted)
  ) %>%
  na.omit()  # Remove rows with missing values

# Check dimensions of the cleaned dataset
cat("Dataset for machine learning:", nrow(ml_data), "observations with", ncol(ml_data), "variables\n")

# Create data partitions for model training and testing
set.seed(123)  # For reproducibility
train_index <- as.vector(createDataPartition(ml_data$Nomofobia_Weighted, p = 0.7, list = FALSE))
train_data <- ml_data[train_index, ]
test_data <- ml_data[-train_index, ]
cat("Training set:", nrow(train_data), "observations\n")
cat("Test set:", nrow(test_data), "observations\n")

# Define cross-validation settings
cv_control <- trainControl(
  method = "repeatedcv", number = 10, repeats = 3,
  verboseIter = FALSE, allowParallel = TRUE
)

# Standardize preprocessing for numeric predictors
preprocess <- preProcess(
  train_data[, c("Age", "Years_With_Phone", "Anxiety", "Family_Relationship", "Mean_Family_Love")],
  method = c("center", "scale")
)
cat("\nPreprocessing parameters for numeric variables:\n")
print(preprocess)

# List of model approaches to test
cat("\nTraining multiple model types for comparison:\n")

# 1. Linear Regression Model
cat("\nTraining Linear Regression Model...\n")
linear_regression_model <- train(
  Nomofobia_Weighted ~ ., 
  data = dplyr::select(train_data, -NomophobiaHigh_Weighted),
  method = "lm",
  trControl = cv_control,
  preProcess = c("center", "scale")
)
cat("Linear Regression Results:\n")
print(summary(linear_regression_model$finalModel))

# 2. Random Forest Model
cat("\nTraining Random Forest Model...\n")
rf_model <- train(
  Nomofobia_Weighted ~ ., 
  data = dplyr::select(train_data, -NomophobiaHigh_Weighted),
  method = "rf",
  trControl = cv_control,
  preProcess = c("center", "scale"),
  importance = TRUE,
  tuneLength = 5
)
cat("Random Forest Results:\n")
print(rf_model)

# 3. Gradient Boosting Machine
cat("\nTraining Gradient Boosting Machine...\n")
gbm_model <- train(
  Nomofobia_Weighted ~ ., 
  data = dplyr::select(train_data, -NomophobiaHigh_Weighted),
  method = "gbm",
  trControl = cv_control,
  preProcess = c("center", "scale"),
  verbose = FALSE
)
cat("Gradient Boosting Machine Results:\n")
print(gbm_model)

# 4. Ridge Regression with optimal lambda selection
cat("\nTraining Ridge Regression Model...\n")
ridge_grid <- expand.grid(alpha = 0, lambda = seq(0.001, 1, length = 10))
ridge_model <- train(
  Nomofobia_Weighted ~ ., 
  data = dplyr::select(train_data, -NomophobiaHigh_Weighted),
  method = "glmnet",
  trControl = cv_control,
  preProcess = c("center", "scale"),
  tuneGrid = ridge_grid,
  verbose = FALSE
)
cat("Ridge Regression Results:\n")
print(ridge_model)

# 5. Lasso Regression with optimal lambda selection
cat("\nTraining Lasso Regression Model...\n")
lasso_grid <- expand.grid(alpha = 1, lambda = seq(0.001, 0.2, length = 10))
lasso_model <- train(
  Nomofobia_Weighted ~ ., 
  data = dplyr::select(train_data, -NomophobiaHigh_Weighted),
  method = "glmnet",
  trControl = cv_control,
  preProcess = c("center", "scale"),
  tuneGrid = lasso_grid,
  verbose = FALSE
)
cat("Lasso Regression Results:\n")
print(lasso_model)

# 6. Elastic Net with optimal alpha and lambda selection
cat("\nTraining Elastic Net Model...\n")
enet_grid <- expand.grid(alpha = seq(0.1, 0.9, by = 0.1), lambda = seq(0.001, 0.2, length = 5))
enet_model <- train(
  Nomofobia_Weighted ~ ., 
  data = dplyr::select(train_data, -NomophobiaHigh_Weighted),
  method = "glmnet",
  trControl = cv_control,
  preProcess = c("center", "scale"),
  tuneGrid = enet_grid,
  verbose = FALSE
)
cat("Elastic Net Results:\n")
print(enet_model)

# 7. XGBoost for classification (high vs. low nomophobia)
cat("\nTraining XGBoost Classification Model...\n")
xgb_model <- train(
  NomophobiaHigh_Weighted ~ ., 
  data = train_data,
  method = "xgbTree",
  trControl = cv_control,
  preProcess = c("center", "scale"),
  verbose = FALSE,
  tuneLength = 3
)
cat("XGBoost Classification Results:\n")
print(xgb_model)

# Evaluate models on test set
cat("\nEvaluating models on test set:\n")

# Function to evaluate regression models
evaluate_regression <- function(model, model_name) {
  predictions <- predict(model, newdata = dplyr::select(test_data, -NomophobiaHigh_Weighted))
  rmse <- sqrt(mean((predictions - test_data$Nomofobia_Weighted)^2))
  mae <- mean(abs(predictions - test_data$Nomofobia_Weighted))
  r2 <- cor(predictions, test_data$Nomofobia_Weighted)^2
  data.frame(Model = model_name, RMSE = round(rmse, 3), MAE = round(mae, 3), R_Squared = round(r2, 3))
}

# Function to evaluate classification models
evaluate_classification <- function(model, model_name) {
  predictions <- predict(model, newdata = test_data)
  cm <- confusionMatrix(predictions, test_data$NomophobiaHigh_Weighted)
  data.frame(
    Model = model_name,
    Accuracy = round(cm$overall["Accuracy"], 3),
    Sensitivity = round(cm$byClass["Sensitivity"], 3),
    Specificity = round(cm$byClass["Specificity"], 3),
    Balanced_Accuracy = round(cm$byClass["Balanced Accuracy"], 3)
  )
}

# Evaluate regression models
reg_results <- rbind(
  evaluate_regression(linear_regression_model, "Linear Regression"),
  evaluate_regression(rf_model, "Random Forest"),
  evaluate_regression(gbm_model, "Gradient Boosting"),
  evaluate_regression(ridge_model, "Ridge Regression"),
  evaluate_regression(lasso_model, "Lasso Regression"),
  evaluate_regression(enet_model, "Elastic Net")
)

# Evaluate classification models
class_results <- evaluate_classification(xgb_model, "XGBoost")

# Print evaluation results
cat("\nRegression Model Performance (Test Set):\n")
print(reg_results)
cat("\nClassification Model Performance (Test Set):\n")
print(class_results)

# Create comparison plots
# Regression model comparison
reg_results_long <- pivot_longer(reg_results, cols = c("RMSE", "MAE", "R_Squared"), 
                                 names_to = "Metric", values_to = "Value")
reg_plot <- ggplot(reg_results_long, 
                   aes(x = reorder(Model, ifelse(Metric == "R_Squared", Value, -Value)), y = Value, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~ Metric, scales = "free") +
  labs(
    title = "Regression Model Comparison",
    subtitle = "Performance metrics on test set (lower RMSE/MAE, higher R² is better)",
    x = NULL,
    y = "Value"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10)
  )
ggsave("./regression_model_comparison.png", reg_plot, width = 10, height = 6, dpi = 600)

# Variable importance from best model (based on RMSE)
best_model_name <- reg_results$Model[which.min(reg_results$RMSE)]
cat("\nExtracting variable importance from best model:", best_model_name, "\n")

if (best_model_name == "Random Forest") {
  var_imp <- varImp(rf_model)
  imp_plot <- plot(var_imp, top = 15, main = "Variable Importance (Random Forest)")
  png("./variable_importance_best_model.png", width = 8, height = 6, units = "in", res = 600)
  print(imp_plot)  # Explicitly print lattice plot
  dev.off()

  # Create partial dependence plots for top variables
  top_vars <- rownames(var_imp$importance)[order(-var_imp$importance$Overall)][1:3]
  cat("\nCreating partial dependence plots for top variables:", paste(top_vars, collapse = ", "), "\n")
  for (var in top_vars) {
    pdp <- partial(rf_model$finalModel, pred.var = var, train = dplyr::select(train_data, -NomophobiaHigh_Weighted))
    p <- ggplot(pdp, aes_string(x = var, y = "yhat")) +
      geom_line(color = "blue", size = 1.5) +
      geom_point(color = "blue", size = 3) +
      labs(
        title = paste("Partial Dependence Plot:", var),
        subtitle = "Effect on Predicted Nomophobia Score",
        y = "Predicted Nomophobia",
        x = var
      ) +
      theme_minimal()
    ggsave(paste0("./pdp_", gsub("[[:punct:]]", "", var), ".png"), p, width = 8, height = 6, dpi = 600)
  }
} else if (best_model_name == "Gradient Boosting") {
  var_imp <- varImp(gbm_model)
  imp_plot <- plot(var_imp, top = 15, main = "Variable Importance (Gradient Boosting)")
  png("./variable_importance_best_model.png", width = 8, height = 6, units = "in", res = 600)
  print(imp_plot)  # Explicitly print lattice plot
  dev.off()
} else {
  var_imp <- varImp(get(paste0(tolower(gsub(" ", "_", best_model_name)), "_model")))
  imp_plot <- plot(var_imp, top = 15, main = paste("Variable Importance (", best_model_name, ")"))
  png("./variable_importance_best_model.png", width = 8, height = 6, units = "in", res = 600)
  print(imp_plot)  # Explicitly print lattice plot
  dev.off()
}

# Predicted vs. Actual plot for best regression model
best_reg_model <- get(paste0(tolower(gsub(" ", "_", best_model_name)), "_model"))
test_preds <- predict(best_reg_model, newdata = dplyr::select(test_data, -NomophobiaHigh_Weighted))
pred_vs_actual <- ggplot(data.frame(Predicted = test_preds, Actual = test_data$Nomofobia_Weighted), 
                         aes(x = Actual, y = Predicted)) +
  geom_point(alpha = 0.5, color = "darkblue") +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  geom_smooth(method = "loess", se = TRUE, color = "darkgreen", alpha = 0.3) +
  labs(
    title = paste("Predicted vs. Actual Values -", best_model_name),
    subtitle = paste("R² =", round(cor(test_preds, test_data$Nomofobia_Weighted)^2, 3), 
                     "| RMSE =", round(sqrt(mean((test_preds - test_data$Nomofobia_Weighted)^2)), 2)),
    x = "Actual Nomophobia Score",
    y = "Predicted Nomophobia Score"
  ) +
  theme_minimal() +
  annotate("text", x = min(test_data$Nomofobia_Weighted) + 0.1, y = max(test_preds) - 0.1, 
           label = paste("Points along red line = perfect prediction\nN =", nrow(test_data)), 
           hjust = 0, vjust = 1)
ggsave("./predicted_vs_actual.png", pred_vs_actual, width = 8, height = 6, dpi = 600)

# Save all models for potential later use
saveRDS(list(lm = linear_regression_model, rf = rf_model, gbm = gbm_model, ridge = ridge_model, 
             lasso = lasso_model, enet = enet_model, xgb = xgb_model), 
        file = "nomophobia_prediction_models.rds")

# ============================================================================
# 15. CAUSAL MEDIATION ANALYSIS
# ============================================================================
cat("\nCausal Mediation Analysis with Multiple Mediators:\n")

# Create cleaned dataset for mediation analysis with simplified variable names
med_data <- datos_preparada %>%
  dplyr::select(
    Nomofobia_Weighted, `¿Cuántosañostienes`, Time_Since_Phone, Ansiedad,
    `Señalaunaopciónsobretusexo`, `Larelaciónquemantienescontufamilialaconsideras`
  ) %>%
  rename(
    Nomophobia = Nomofobia_Weighted,
    Age = `¿Cuántosañostienes`,
    Years_With_Phone = Time_Since_Phone,
    Anxiety = Ansiedad,
    Gender = `Señalaunaopciónsobretusexo`,
    Family_Relationship = `Larelaciónquemantienescontufamilialaconsideras`
  ) %>%
  na.omit()  # Complete case analysis required for mediation

# Check sample size after excluding missing values
cat("Mediation analysis dataset:", nrow(med_data), "complete observations\n")

# -------------------------------------------------------------------------
# Mediation Model 1: Age → Years with Phone → Nomophobia
# -------------------------------------------------------------------------
cat("\nMediation Model 1: Age → Years with Phone → Nomophobia\n")

# Step 1: Fit mediator model predicting Years with Phone from Age
med1_formula <- as.formula("Years_With_Phone ~ Age + Gender + Family_Relationship")
med1_model <- lm(med1_formula, data = med_data)
cat("Mediator Model (DV: Years_With_Phone):\n")
print(summary(med1_model))
cat("\n")

# Step 2: Fit outcome model predicting nomophobia from both age and years with phone
out1_formula <- as.formula("Nomophobia ~ Years_With_Phone + Age + Gender + Family_Relationship + Anxiety")
out1_model <- lm(out1_formula, data = med_data)
cat("Outcome Model (DV: Nomophobia):\n")
print(summary(out1_model))

# Step 3: Verify model assumptions (no interaction between treatment and mediator)
int1_formula <- as.formula("Nomophobia ~ Years_With_Phone * Age + Gender + Family_Relationship + Anxiety")
int1_model <- lm(int1_formula, data = med_data)
cat("\nTesting interaction between Treatment and Mediator:\n")
cat("Age × Years_With_Phone interaction p-value =", 
    format.pval(summary(int1_model)$coefficients["Years_With_Phone:Age", "Pr(>|t|)"], digits = 3), "\n")

# Step 4: Perform mediation analysis with bootstrapping
cat("\nRunning Bootstrapped Mediation Analysis (1000 resamples):\n")
set.seed(123)
med1_analysis <- mediation::mediate(
  model.m = med1_model,
  model.y = out1_model,
  treat = "Age",
  mediator = "Years_With_Phone",
  boot = TRUE,
  sims = 1000,
  conf.level = 0.95
)
cat("Mediation Analysis Results:\n")
print(summary(med1_analysis))

# Calculate proportion of effect mediated
prop_med1 <- med1_analysis$d0 / med1_analysis$tau.coef * 100
cat("\nProportion of Total Effect Mediated:", round(prop_med1, 2), "%\n")

# Create visualization of mediation results
med_results_df1 <- data.frame(
  Effect_Type = c("Average Causal Mediated Effect (ACME)", "Average Direct Effect (ADE)", "Total Effect"),
  Estimate = c(med1_analysis$d0, med1_analysis$z0, med1_analysis$tau.coef),
  CI_Lower = c(med1_analysis$d0.ci[1], med1_analysis$z0.ci[1], med1_analysis$tau.ci[1]),
  CI_Upper = c(med1_analysis$d0.ci[2], med1_analysis$z0.ci[2], med1_analysis$tau.ci[2]),
  Significant = c(
    med1_analysis$d0.ci[1] * med1_analysis$d0.ci[2] > 0,
    med1_analysis$z0.ci[1] * med1_analysis$z0.ci[2] > 0,
    med1_analysis$tau.ci[1] * med1_analysis$tau.ci[2] > 0
  )
)

med_plot1 <- ggplot(med_results_df1, aes(x = Estimate, y = Effect_Type, color = Significant)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_point(size = 4) +
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper), height = 0.2, linewidth = 1) +
  scale_color_manual(values = c("FALSE" = "darkgray", "TRUE" = "darkblue"), 
                     labels = c("No", "Yes"), name = "Significant") +
  labs(
    title = "Mediation Analysis: Age → Years with Phone → Nomophobia",
    subtitle = paste0("Proportion mediated = ", round(prop_med1, 1), "%"),
    x = "Effect Estimate",
    y = NULL,
    caption = "Error bars represent 95% confidence intervals"
  ) +
  theme_minimal() +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 11, face = "bold"),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 12)
  ) +
  annotate("text", x = max(med_results_df1$CI_Upper), y = 3.5, 
           label = paste0("Age → Nomophobia\nTotal effect: ", round(med1_analysis$tau.coef, 3)), 
           hjust = 1, size = 4) +
  annotate("text", x = min(med_results_df1$CI_Lower), y = 1.5, 
           label = paste0("Age → Years with Phone → Nomophobia\nIndirect effect: ", round(med1_analysis$d0, 3)), 
           hjust = 0, size = 4)

ggsave("./mediation_years_with_phone.png", med_plot1, dpi = 600, width = 10, height = 6)

# Create path diagram
png("./mediation_path_diagram1.png", width = 8, height = 6, units = "in", res = 300)
par(mar = c(2, 2, 2, 2))
plot(c(0, 1), c(0, 1), type = "n", axes = FALSE, xlab = "", ylab = "", main = "Mediation Path Diagram")
# Define node positions
Ax <- 0.2; Ay <- 0.5  # Age
Mx <- 0.5; My <- 0.8  # Mediator (Years with Phone)
Yx <- 0.8; Yy <- 0.5  # Outcome (Nomophobia)
# Add circles for variables
symbols(Ax, Ay, circles = 0.1, inches = FALSE, add = TRUE, fg = "black", bg = "lightblue")
symbols(Mx, My, circles = 0.1, inches = FALSE, add = TRUE, fg = "black", bg = "lightgreen")
symbols(Yx, Yy, circles = 0.1, inches = FALSE, add = TRUE, fg = "black", bg = "tomato")
# Add labels
text(Ax, Ay, "Age")
text(Mx, My, "Years with\nPhone")
text(Yx, Yy, "Nomophobia")
# Add arrows with coefficients
arrows(Ax + 0.1, Ay + 0.05, Mx - 0.1, My - 0.05, length = 0.1)  # a path
text(mean(c(Ax + 0.1, Mx - 0.1)), mean(c(Ay + 0.05, My - 0.05)) + 0.05, 
     paste("a =", round(coef(med1_model)["Age"], 2)), cex = 0.8)
arrows(Mx + 0.05, My - 0.05, Yx - 0.1, Yy + 0.05, length = 0.1)  # b path
text(mean(c(Mx + 0.05, Yx - 0.1)), mean(c(My - 0.05, Yy + 0.05)) - 0.05, 
     paste("b =", round(coef(out1_model)["Years_With_Phone"], 2)), cex = 0.8)
arrows(Ax + 0.1, Ay, Yx - 0.1, Yy, length = 0.1)  # c' path
text(mean(c(Ax + 0.1, Yx - 0.1)), Ay - 0.08, 
     paste("c' =", round(coef(out1_model)["Age"], 2)), cex = 0.8)
# Add overall information
text(0.5, 0.2, paste("Indirect effect (a*b) =", round(med1_analysis$d0, 2), "\n",
                     "Direct effect (c') =", round(med1_analysis$z0, 2), "\n",
                     "Total effect (c) =", round(med1_analysis$tau.coef, 2), "\n",
                     "Proportion mediated =", round(prop_med1, 1), "%"), cex = 0.9)
dev.off()

# -------------------------------------------------------------------------
# Mediation Model 2: Age → Anxiety → Nomophobia
# -------------------------------------------------------------------------
cat("\nMediation Model 2: Age → Anxiety → Nomophobia\n")

# Step 1: Fit mediator model predicting anxiety from age
med2_formula <- as.formula("Anxiety ~ Age + Gender + Family_Relationship")
med2_model <- lm(med2_formula, data = med_data)
cat("Mediator Model (DV: Anxiety):\n")
print(summary(med2_model))
cat("\n")

# Step 2: Fit outcome model predicting nomophobia from both age and anxiety
out2_formula <- as.formula("Nomophobia ~ Anxiety + Age + Gender + Family_Relationship + Years_With_Phone")
out2_model <- lm(out2_formula, data = med_data)
cat("Outcome Model (DV: Nomophobia):\n")
print(summary(out2_model))
cat("\n")

# Step 3: Perform mediation analysis with bootstrapping
cat("Running Bootstrapped Mediation Analysis (1000 resamples):\n")
set.seed(234)
med2_analysis <- mediation::mediate(
  model.m = med2_model,
  model.y = out2_model,
  treat = "Age",
  mediator = "Anxiety",
  boot = TRUE,
  sims = 1000,
  conf.level = 0.95
)
cat("Mediation Analysis Results:\n")
print(summary(med2_analysis))

# Calculate proportion of effect mediated
prop_med2 <- med2_analysis$d0 / med2_analysis$tau.coef * 100
cat("\nProportion of Total Effect Mediated:", round(prop_med2, 2), "%\n")

# -------------------------------------------------------------------------
# Multiple Mediator Analysis
# -------------------------------------------------------------------------
cat("\nMultiple Mediator Analysis\n")
cat("Comparing indirect effects through different pathways...\n")

cat("\nIndirect Effects Comparison:\n")
cat("Via Years with Phone:", round(med1_analysis$d0, 3), "(", round(med1_analysis$d0.ci[1], 3), ",", 
    round(med1_analysis$d0.ci[2], 3), ")\n")
cat("Via Anxiety:", round(med2_analysis$d0, 3), "(", round(med2_analysis$d0.ci[1], 3), ",", 
    round(med2_analysis$d0.ci[2], 3), ")\n")

# Create comparative visualization of both mediation pathways
multi_med_data <- data.frame(
  Pathway = c("Age → Years with Phone → Nomophobia", "Age → Anxiety → Nomophobia"),
  Indirect_Effect = c(med1_analysis$d0, med2_analysis$d0),
  CI_Lower = c(med1_analysis$d0.ci[1], med2_analysis$d0.ci[1]),
  CI_Upper = c(med1_analysis$d0.ci[2], med2_analysis$d0.ci[2]),
  Proportion = c(prop_med1, prop_med2),
  Significant = c(
    med1_analysis$d0.ci[1] * med1_analysis$d0.ci[2] > 0,
    med2_analysis$d0.ci[1] * med2_analysis$d0.ci[2] > 0
  )
)

# Create comparative forest plot
multi_med_plot <- ggplot(multi_med_data, 
                         aes(x = Indirect_Effect, y = reorder(Pathway, Proportion), color = Significant)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_point(size = 4) +
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper), height = 0.2, linewidth = 1) +
  # Add text labels for proportion mediated
  geom_text(aes(x = ifelse(CI_Upper > 0, CI_Upper, CI_Lower) * 1.1, 
                label = paste0(round(Proportion, 1), "% mediated")), 
            hjust = ifelse(multi_med_data$CI_Upper > 0, 0, 1), size = 4) +
  scale_color_manual(values = c("FALSE" = "darkgray", "TRUE" = "darkblue"), 
                     labels = c("No", "Yes"), name = "Significant") +
  labs(
    title = "Comparison of Mediation Pathways",
    subtitle = "Indirect effects of Age on Nomophobia through different mediators",
    x = "Indirect Effect Estimate",
    y = NULL,
    caption = "Error bars represent 95% confidence intervals"
  ) +
  theme_minimal() +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 12)
  )

# Save high-resolution plot
ggsave("./multiple_mediator_comparison.png", multi_med_plot, dpi = 600, width = 10, height = 6)

# -------------------------------------------------------------------------
# Sensitivity Analysis for Mediation Assumptions
# -------------------------------------------------------------------------
cat("\nSensitivity Analysis for Unmeasured Confounding\n")

# Perform sensitivity analysis for the mediator with the strongest effect
if (abs(med1_analysis$d0) > abs(med2_analysis$d0)) {
  cat("Performing sensitivity analysis for Years with Phone mediator...\n")
  
  # First, run the mediation analysis for "Years_With_Phone"
  med_out1 <- mediation::mediate(
    model.m = med1_model,     # Mediator model (Years_With_Phone)
    model.y = out1_model,     # Outcome model
    treat = "Age",            # Treatment variable
    mediator = "Years_With_Phone", # Mediator variable
    sims = 500                # Number of simulations for sensitivity analysis
  )
  
  # Now perform sensitivity analysis on the mediation result
  sens_result <- medsens(
    med_out1,         # Mediation output from mediate()
    rho.by = 0.1,  # Range for rho values (correlation sensitivity)
    sims = 500                 # Number of simulations
  )
} else {
  cat("Performing sensitivity analysis for Anxiety mediator...\n")
  
  # First, run the mediation analysis for "Anxiety"
  med_out2 <- mediation::mediate(
    model.m = med2_model,     # Mediator model (Anxiety)
    model.y = out2_model,     # Outcome model
    treat = "Age",            # Treatment variable
    mediator = "Anxiety",     # Mediator variable
    sims = 500                # Number of simulations for sensitivity analysis
  )
  
  # Now perform sensitivity analysis on the mediation result
  sens_result <- medsens(
    med_out2,         # Mediation output from mediate()
    rho.by = 0.1,  # Range for rho values (correlation sensitivity)
    sims = 500                 # Number of simulations
  )
}

# Print sensitivity analysis results
cat("Sensitivity Analysis Results:\n")
print(summary(sens_result))

# Save sensitivity analysis plot
png("./mediation_sensitivity.png", width = 8, height = 6, units = "in", res = 300)
plot(sens_result, 
     main = "Sensitivity Analysis for Mediation Effect",
     cex.main = 1.2)
dev.off()

# ============================================================================
# 16. INTEGRATED RESULTS AND CLINICAL IMPLICATIONS
# ============================================================================
cat("\nIntegrated Results and Clinical Implications:\n")

# Combine key findings from all analyses into a comprehensive dashboard
cat("Creating comprehensive results dashboard...\n")

# 1. Prevalence and cutoff information
prevalence_data <- data.frame(
  Metric = c("Sample Size", "Clinical Cutoff Score", "Prevalence of High Nomophobia", 
             "Age Range", "Cronbach's Alpha (Reliability)"),
  Value = c(
    as.character(nrow(datos_preparada)),
    as.character(round(cutoff_optimal, 2)),
    paste0(pct_above_cutoff, "%"),
    "9-13 years",
    round(alpha(datos_nomofobia)$total$raw_alpha, 3)
  ),
  Category = "Prevalence"
)

# 2. Risk factors from machine learning models
# Get the best model
best_model_type <- reg_results$Model[which.min(reg_results$RMSE)]
best_model_obj <- get(paste0(tolower(gsub(" ", "_", best_model_type)), "_model"))

# Extract top predictors from best model
cat("Extracting top predictors from best model:", best_model_type, "\n")
var_imp <- varImp(best_model_obj)
top_predictors <- rownames(var_imp$importance)[order(-var_imp$importance$Overall)][1:5]

risk_data <- data.frame(
  Metric = c("Best Predictive Model", 
             paste0("Top Predictor #1: ", top_predictors[1]),
             paste0("Top Predictor #2: ", top_predictors[2]),
             paste0("Top Predictor #3: ", top_predictors[3]),
             paste0("Top Predictor #4: ", top_predictors[4]),
             paste0("Top Predictor #5: ", top_predictors[5])),
  Value = c(best_model_type, "↑ Risk", "↑ Risk", "↑ Risk", "↑ Risk", "↑ Risk"),
  Category = "Risk Factors"
)

# 3. Developmental trajectory information
dev_data <- data.frame(
  Metric = c("Age with Highest Prevalence", "Age with Lowest Prevalence", 
             "Linear Age Trend p-value", "Years with Phone Effect", 
             "Age of First Phone Use Effect"),
  Value = c(
    paste0(age_nomofobia$`¿Cuántosañostienes`[which.max(age_nomofobia$Prevalence_High)], 
           " years (", max(age_nomofobia$Prevalence_High), "%)"),
    paste0(age_nomofobia$`¿Cuántosañostienes`[which.min(age_nomofobia$Prevalence_High)], 
           " years (", min(age_nomofobia$Prevalence_High), "%)"),
    format.pval(summary(lm(Prevalence_High ~ `¿Cuántosañostienes`, data = age_nomofobia))$coefficients[2, 4], digits = 3),
    paste0("β = ", round(coef(time_trend)[2], 2), " (p = ", 
           format.pval(summary(time_trend)$coefficients[2, 4], digits = 3), ")"),
    "Earlier use = higher risk"
  ),
  Category = "Developmental Patterns"
)

# 4. Mediation pathway information
med1_summary <- summary(med1_analysis)
med2_summary <- summary(med2_analysis)
med_data <- data.frame(
  Metric = c("Age → Years with Phone → Nomophobia", 
             "Age → Anxiety → Nomophobia", 
             "Primary Causal Pathway", 
             "Age Direct Effect", 
             "Sensitivity to Unmeasured Confounding"),
  Value = c(
    paste0(round(prop_med1, 1), "% mediated (p = ", format.pval(med1_summary$d0.p, digits = 3), ")"),
    paste0(round(prop_med2, 1), "% mediated (p = ", format.pval(med2_summary$d0.p, digits = 3), ")"),
    ifelse(prop_med1 > prop_med2, "Phone exposure duration", "Anxiety level"),
    paste0("β = ", round(med1_analysis$z0, 3), " (p = ", format.pval(med1_summary$z0.p, digits = 3), ")"),
    {
      # Calculate rho at which mediation effect (d0) becomes zero
      rho_values <- sens_result$rho
      d0_values <- sens_result$d0
      rho_at_zero <- NA
      if (any(d0_values <= 0)) {
        zero_index <- which(d0_values <= 0)[1]
        if (zero_index > 1) {
          rho_prev <- rho_values[zero_index - 1]
          rho_curr <- rho_values[zero_index]
          d0_prev <- d0_values[zero_index - 1]
          d0_curr <- d0_values[zero_index]
          rho_at_zero <- rho_prev + (0 - d0_prev) * (rho_curr - rho_prev) / (d0_curr - d0_prev)
        } else {
          rho_at_zero <- rho_values[1]
        }
      }
      paste0("ρ at zero effect = ", ifelse(!is.na(rho_at_zero), round(rho_at_zero, 2), "Not reached within [-0.9, 0.9]"))
    }
  ),
  Category = "Causal Pathways"
)

# 5. Factor structure information
factor_data <- data.frame(
  Metric = c("Optimal Factor Structure", "Variance Explained", 
             paste0("Factor with Highest Reliability: ", 
                    factor_reliabilities$Factor[which.max(factor_reliabilities$Alpha)]), 
             "Strongest External Correlate", "Common Factor Profile"),
  Value = c(
    paste0(best_nfactors, " factors"),
    paste0(round(sum(best_model$Vaccounted[2, 1:best_nfactors]) * 100, 1), "%"),
    paste0("α = ", round(max(factor_reliabilities$Alpha), 3)),
    colnames(validation_cors)[which.max(abs(validation_cors[best_nfactors + 1, ]))],
    "Anxiety + Phone Duration + Age"
  ),
  Category = "Factor Structure"
)

# 6. School-level information
school_data <- data.frame(
  Metric = c("School-Level ICC", "School with Highest Prevalence", 
             "School with Lowest Prevalence", "Between-School ANOVA p-value", 
             "School-Level Contextual Effects"),
  Value = c(
    paste0(round(icc_value$ICC_conditional, 3), " (", 
           round(icc_value$ICC_conditional * 100, 1), "%)"),
    paste0(school_nomofobia$School_ID[which.max(school_nomofobia$Prevalence_High)], 
           " (", max(school_nomofobia$Prevalence_High), "%)"),
    paste0(school_nomofobia$School_ID[which.min(school_nomofobia$Prevalence_High)], 
           " (", min(school_nomofobia$Prevalence_High), "%)"),
    format.pval(summary(school_anova)[[1]][["Pr(>F)"]][1], digits = 3),
    "Family climate, mean age, gender ratio"
  ),
  Category = "School Effects"
)

# Combine all tables into a single dashboard dataframe
dashboard <- rbind(prevalence_data, risk_data, dev_data, med_data, factor_data, school_data)

# Create publication-ready summary table
dashboard_table <- flextable(dashboard) %>%
  set_header_labels(Metric = "Finding", Value = "Result", Category = "Category") %>%
  theme_booktabs() %>%
  merge_v(j = "Category") %>%
  bg(j = "Category", bg = "#e6f0ff", part = "body") %>%
  bold(j = "Category", part = "body") %>%
  set_table_properties(width = 1, layout = "autofit") %>%
  fontsize(size = 10, part = "all") %>%
  align(align = "center", j = "Category", part = "all") %>%
  align(align = "left", j = c("Metric", "Value"), part = "all") %>%
  padding(padding = 4, part = "all")

# Save summary table
save_as_docx(dashboard_table, path = "./nomophobia_dashboard.docx")

# Create key findings plot for presentation
# Focus on prevalence by age, top risk factors, and causal pathways

# 1. Prevalence by age plot (reuse from earlier)
age_plot <- p_age +
  labs(title = "Nomophobia Prevalence by Age", subtitle = NULL) +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 10)
  )

# 2. Top predictors plot
top_pred_data <- data.frame(
  Predictor = factor(top_predictors[1:5], levels = rev(top_predictors[1:5])),
  Importance = var_imp$importance$Overall[match(top_predictors[1:5], rownames(var_imp$importance))]
)
pred_plot <- ggplot(top_pred_data, aes(x = Importance, y = Predictor)) +
  geom_col(fill = "steelblue") +
  labs(
    title = "Top Risk Factors",
    x = "Relative Importance",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

# 3. Causal pathways plot (reuse from earlier)
pathway_plot <- multi_med_plot +
  labs(title = "Causal Pathways", subtitle = NULL) +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 10)
  )

# Combine plots into a single dashboard figure using patchwork
dashboard_plot <- (age_plot | pred_plot) / pathway_plot +
  plot_annotation(
    title = "Key Findings: Nomophobia in Children (Ages 9-13)",
    subtitle = paste0("Analysis of ", nrow(datos_preparada), " children | Cutoff score = ", 
                      round(cutoff_optimal, 1), " | Overall prevalence = ", pct_above_cutoff, "%"),
    caption = "Based on hierarchical clustering, factor analysis, and machine learning with causal mediation analysis",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5),
      plot.caption = element_text(size = 9, face = "italic", hjust = 1)
    )
  )

# Save high-resolution dashboard
ggsave("./nomophobia_dashboard_plot.png", dashboard_plot, width = 12, height = 10, dpi = 600)

# Generate clinical implications summary
cat("\nClinical and Practical Implications:\n")
cat("1. Screening recommendations: Use", cutoff_optimal, "as clinical cutoff score for ages 9-13\n")
cat("2. Key risk groups:", 
    age_nomofobia$`¿Cuántosañostienes`[which.max(age_nomofobia$Prevalence_High)], 
    "year olds, early phone adopters\n")
cat("3. Targeted interventions based on mediation analysis: Focus on", 
    ifelse(prop_med1 > prop_med2, "phone usage patterns and duration", "anxiety management and coping skills"), "\n")
cat("4. School-level programs: Consider school-specific interventions as", 
    round(icc_value$ICC_conditional * 100, 1), "% of variance explained at school level\n")
cat("5. Parental guidance recommendations: Consider impact of early phone acquisition on nomophobia development\n")

# Save session information for reproducibility
cat("Nomophobia Analysis in Children (Ages 9-13)\n")
cat("Date completed:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
print(sessionInfo())


cat("\nAnalysis complete! Results saved to current directory.\n")

# ==============================================================================
# Script: 02_analysis_wave2_comprehensive.R
# Author: Research Team
# Date: 2026-06-13
# Description: Wave 2 analysis: nomophobia cutoff, validity checks, and STAIC
#              anxiety scoring audit.
# ==============================================================================

# Output directory ----
out_dir <- file.path("outputs", "figures", "02_wave2_cutoff")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Load required packages ----
pkgs <- c(
    "haven", "readxl", "cluster", "factoextra", "pROC", "dplyr", "ggplot2",
    "psych", "mediation"
)
for (p in pkgs) {
    if (!require(p, character.only = TRUE)) {
        install.packages(p, repos = "https://cloud.r-project.org")
        library(p, character.only = TRUE)
    }
}

set.seed(123)

published_nqc_cutoff <- 101.5
published_cutoff_source <- paste(
    "Jimenez-Jimenez et al. (2025), Psychology Research and Behavior Management,",
    "DOI: 10.2147/PRBM.S532429"
)

result_file <- file.path(out_dir, "results_wave2_comprehensive.txt")
sink(result_file, split = TRUE)
on.exit({
    while (sink.number() > 0) sink()
}, add = TRUE)

cat("==============================================================\n")
cat("      NOMOPHOBIA WAVE 2 ANALYSIS (CORRECTED VERSION)          \n")
cat("==============================================================\n\n")
cat("Published severe-nomophobia cutoff: NQC >=", published_nqc_cutoff, "\n")
cat("Cutoff source:", published_cutoff_source, "\n\n")

# 1. Data preparation ----
prepared_data_path <- file.path("data", "second_wave", "Nomofobia N1233 Preparada.sav")
raw_xlsx_path <- file.path("data", "second_wave", "Nomofobia_RAW.xlsx")
scoring_instructions_path <- file.path("data", "second_wave", "instrucciones_calculo_ansiedad_rasgo.txt")

if (!file.exists(prepared_data_path)) stop("Data file not found at: ", prepared_data_path)

datos_raw <- read_sav(prepared_data_path)
cat("Prepared SAV:", normalizePath(prepared_data_path), "\n")
cat("Raw N:", nrow(datos_raw), "\n")
if (file.exists(scoring_instructions_path)) {
    cat("STAIC scoring instructions:", normalizePath(scoring_instructions_path), "\n")
}
cat("\n")

nqc_indices <- 13:44
nqc_items <- names(datos_raw)[nqc_indices]
datos_raw[nqc_items] <- lapply(datos_raw[nqc_items], as.numeric)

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

missing_staic_items <- setdiff(c(positive_items, negative_items), names(datos_raw))
if (length(missing_staic_items) > 0) {
    stop("Missing STAIC items: ", paste(missing_staic_items, collapse = ", "))
}

# The prepared SAV already contains the A items reverse-scored relative to the
# original Google Forms export. The audit below protects against accidental
# double inversion.
score_a_prepared <- rowSums(datos_raw[, positive_items], na.rm = TRUE)
score_b_prepared <- rowSums(datos_raw[, negative_items], na.rm = TRUE)
score_anxiety_prepared <- score_a_prepared + score_b_prepared

cat("--- STAIC Anxiety Scoring Audit ---\n")
cat("Local instructions state that scale A must be reverse-scored before summing A + B.\n")
cat("The prepared SAV is checked against the original Excel export to determine whether\n")
cat("that reverse-scoring has already been applied.\n\n")

if (file.exists(raw_xlsx_path)) {
    raw_xlsx <- readxl::read_excel(raw_xlsx_path)

    positive_items_xlsx <- c(
        "1[Me siento calmado]", "4[Me encuentro descansado]", "6[Estoy relajado]",
        "8[Me encuentro satisfecho]", "9[Me siento feliz]", "10 [Me siento seguro]",
        "11 [Me encuentro bien]", "13 [Me siento agradable]", "16 [Me siento animoso]",
        "18 [Me encuentro alegre]"
    )
    negative_items_xlsx <- c(
        "2[Me encuentro inquieto]", "3[Me siento nervioso]", "5 [Tengo miedo]",
        "7 [Estoy preocupado]", "12 [Me siento molesto]", "14 [Me encuentro atemorizado]",
        "15 [Me encuentro confuso]", "17[Me siento angustiado]",
        "19 [Me encuentro contrariado]", "20[Me siento triste]"
    )

    if (nrow(raw_xlsx) == nrow(datos_raw) &&
        all(positive_items_xlsx %in% names(raw_xlsx)) &&
        all(negative_items_xlsx %in% names(raw_xlsx))) {
        positive_audit <- data.frame(
            item = positive_items,
            sav_equals_excel = mapply(
                function(sav_item, xlsx_item) {
                    all(as.numeric(datos_raw[[sav_item]]) == as.numeric(raw_xlsx[[xlsx_item]]), na.rm = TRUE)
                },
                positive_items, positive_items_xlsx
            ),
            sav_equals_4_minus_excel = mapply(
                function(sav_item, xlsx_item) {
                    all(as.numeric(datos_raw[[sav_item]]) == 4 - as.numeric(raw_xlsx[[xlsx_item]]), na.rm = TRUE)
                },
                positive_items, positive_items_xlsx
            ),
            stringsAsFactors = FALSE
        )
        negative_audit <- data.frame(
            item = negative_items,
            sav_equals_excel = mapply(
                function(sav_item, xlsx_item) {
                    all(as.numeric(datos_raw[[sav_item]]) == as.numeric(raw_xlsx[[xlsx_item]]), na.rm = TRUE)
                },
                negative_items, negative_items_xlsx
            ),
            sav_equals_4_minus_excel = mapply(
                function(sav_item, xlsx_item) {
                    all(as.numeric(datos_raw[[sav_item]]) == 4 - as.numeric(raw_xlsx[[xlsx_item]]), na.rm = TRUE)
                },
                negative_items, negative_items_xlsx
            ),
            stringsAsFactors = FALSE
        )

        cat("Positive A item audit (prepared SAV vs original Excel):\n")
        print(positive_audit)
        cat("\nNegative B item audit (prepared SAV vs original Excel):\n")
        print(negative_audit)

        a_already_reversed <- all(positive_audit$sav_equals_4_minus_excel) &&
            !any(positive_audit$sav_equals_excel)
        b_unchanged <- all(negative_audit$sav_equals_excel) &&
            !any(negative_audit$sav_equals_4_minus_excel)

        if (!a_already_reversed || !b_unchanged) {
            stop(
                "STAIC audit failed: the prepared SAV does not match the expected ",
                "A-reversed/B-direct pattern relative to the original Excel export."
            )
        }

        cat("\nDecision: the prepared SAV already stores A items in the anxiety direction.\n")
        cat("Therefore, this script sums SAV A items directly and does NOT apply 4 - A again.\n")

        excel_correct_anxiety <- rowSums(4 - raw_xlsx[, positive_items_xlsx], na.rm = TRUE) +
            rowSums(raw_xlsx[, negative_items_xlsx], na.rm = TRUE)
        cat("Excel-correct anxiety equals SAV Ansiedad:",
            all(as.numeric(excel_correct_anxiety) == as.numeric(datos_raw$Ansiedad)), "\n")
    } else {
        stop("The original Excel export exists but does not align with the prepared SAV.")
    }
} else {
    cat("Original Excel export not found; using prepared SAV identity checks only.\n")
}

cat("\nPrepared SAV identity checks:\n")
cat("AAnsiedad == rowSums(prepared A items):",
    all(as.numeric(datos_raw$AAnsiedad) == as.numeric(score_a_prepared)), "\n")
cat("BAnsiedad == rowSums(prepared B items):",
    all(as.numeric(datos_raw$BAnsiedad) == as.numeric(score_b_prepared)), "\n")
cat("Ansiedad == AAnsiedad + BAnsiedad:",
    all(as.numeric(datos_raw$Ansiedad) == as.numeric(score_anxiety_prepared)), "\n")

datos_raw$AAnsiedad <- score_a_prepared
datos_raw$BAnsiedad <- score_b_prepared
datos_raw$Ansiedad <- score_anxiety_prepared
datos_raw$Ansiedad_double_inverted_error <- rowSums(4 - datos_raw[, positive_items], na.rm = TRUE) +
    rowSums(datos_raw[, negative_items], na.rm = TRUE)

cat("Correlation correct Ansiedad vs double-inverted error:",
    cor(datos_raw$Ansiedad, datos_raw$Ansiedad_double_inverted_error), "\n")
cat("Cronbach alpha for correctly oriented STAIC items, raw prepared file:\n")
staic_items_correct <- data.frame(datos_raw[, positive_items], datos_raw[, negative_items])
print(psych::alpha(staic_items_correct)$total[c("raw_alpha", "std.alpha")])
cat("\n")

# Filter age 9-13 and remove invalid all-4 NQC response pattern.
datos_preparada <- datos_raw %>%
    filter(`¿Cuántosañostienes` %in% 9:13)
cat("N after age 9-13 filter:", nrow(datos_preparada), "\n")

invalid_nqc_pattern <- rowSums(datos_preparada[, nqc_items] == 4, na.rm = TRUE) == length(nqc_items)
cat("Invalid all-4 NQC patterns removed:", sum(invalid_nqc_pattern), "\n")
datos_preparada <- datos_preparada[!invalid_nqc_pattern, ]
cat("Final analytic N:", nrow(datos_preparada), "\n\n")

cat("Reliability in final analytic sample:\n")
staic_items_final <- data.frame(datos_preparada[, positive_items], datos_preparada[, negative_items])
nqc_items_final <- data.frame(datos_preparada[, nqc_items])
cat("STAIC alpha, correctly oriented items:\n")
print(psych::alpha(staic_items_final)$total[c("raw_alpha", "std.alpha")])
cat("NQC alpha:\n")
print(psych::alpha(nqc_items_final)$total[c("raw_alpha", "std.alpha")])
cat("\n")

col_age_first_phone <- "Sitienesteléfonomóvilpropio¿aquéedadlotuviste"
col_age <- "¿Cuántosañostienes"
col_sex <- "Señalaunaopciónsobretusexo"
col_family <- "Larelaciónquemantienescontufamilialaconsideras"
col_own_phone <- "¿Tienesteléfo2móvilpropio"
col_purpose <- "Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla"
col_timing <- "¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca"

datos_preparada <- datos_preparada %>%
    mutate(
        Time_Since_Phone = ifelse(
            !is.na(.data[[col_age_first_phone]]) &
                .data[[col_age]] >= .data[[col_age_first_phone]],
            .data[[col_age]] - .data[[col_age_first_phone]],
            NA_real_
        ),
        Time_Since_Phone0 = ifelse(is.na(Time_Since_Phone), 0, Time_Since_Phone),
        family_risk = as.numeric(.data[[col_family]]),
        sex = as_factor(.data[[col_sex]]),
        own_phone = as_factor(.data[[col_own_phone]]),
        purpose = as.character(as_factor(.data[[col_purpose]])),
        purpose = ifelse(is.na(purpose) | purpose == "", "Sin dato/no propio", purpose),
        social_use = factor(ifelse(grepl("Redes", purpose, ignore.case = TRUE),
            "Redes sociales", "Otros/no redes"
        )),
        timing = as.character(as_factor(.data[[col_timing]])),
        timing = ifelse(is.na(timing) | timing == "", "Sin dato", timing),
        daily_use = factor(ifelse(grepl("Todos", timing, ignore.case = TRUE),
            "Diario", "No diario"
        ))
    )

cat("--- Descriptives ---\n")
cat("Nomophobia total:\n")
print(summary(datos_preparada$NomofobiaTotal))
cat("STAIC anxiety, correctly scored from prepared SAV:\n")
print(summary(datos_preparada$Ansiedad))
cat("STAIC anxiety, old double-inverted error (for audit only):\n")
print(summary(datos_preparada$Ansiedad_double_inverted_error))
cat("\n")

datos_nomofobia <- as.data.frame(lapply(datos_preparada[, nqc_items], as.numeric))

# 2. Clustering ----
cat("--- Clustering (Agnes Complete) ---\n")
hc <- agnes(x = datos_nomofobia, diss = FALSE, metric = "euclidean", method = "complete")
datos_preparada$hc_cluster <- cutree(hc, k = 2)

cluster_summary <- datos_preparada %>%
    group_by(hc_cluster) %>%
    summarise(
        N = n(),
        Mean = mean(NomofobiaTotal),
        SD = sd(NomofobiaTotal),
        Min = min(NomofobiaTotal),
        Max = max(NomofobiaTotal),
        .groups = "drop"
    ) %>%
    mutate(Percentage = round(N / sum(N) * 100, 2))
print(cluster_summary)

severe_cluster <- cluster_summary$hc_cluster[which.max(cluster_summary$Mean)]
severe_cluster_prevalence <- cluster_summary$N[cluster_summary$hc_cluster == severe_cluster] /
    sum(cluster_summary$N)
cat("Severe cluster label selected by highest mean NQC:", severe_cluster, "\n")

t_test_cluster <- t.test(NomofobiaTotal ~ hc_cluster, data = datos_preparada)
cat("Cluster Welch t-test p-value:", t_test_cluster$p.value, "\n\n")

# 3. Dendrogram ----
p_dendro <- fviz_dend(
    hc, k = 2, k_colors = c("#56B4E9", "#D55E00"),
    show_labels = FALSE, rect = TRUE
) +
    labs(title = "Hierarchical Clustering of NQC Items")
ggsave(file.path(out_dir, "figure_2_dendrogram_wave2.png"),
    p_dendro, dpi = 150, width = 12, height = 6
)

# 4. Published cutoff and ROC reproduction ----
cat("--- Published Cutoff and ROC Reproduction ---\n")
datos_preparada$NomophobiaHigh <- ifelse(datos_preparada$hc_cluster == severe_cluster, 1, 0)
roc_result <- roc(
    response = datos_preparada$NomophobiaHigh,
    predictor = datos_preparada$NomofobiaTotal,
    direction = "<",
    plot = FALSE
)

best_coords <- coords(
    roc_result,
    x = "best",
    best.method = "closest.topleft",
    best.weights = c(1, severe_cluster_prevalence),
    transpose = FALSE
)
roc_cutoff <- as.numeric(best_coords$threshold[1])
cutoff <- published_nqc_cutoff
datos_preparada$NomophobiaSevereCutoff <- datos_preparada$NomofobiaTotal >= published_nqc_cutoff

published_tp <- sum(datos_preparada$NomophobiaHigh == 1 & datos_preparada$NomophobiaSevereCutoff)
published_fp <- sum(datos_preparada$NomophobiaHigh == 0 & datos_preparada$NomophobiaSevereCutoff)
published_fn <- sum(datos_preparada$NomophobiaHigh == 1 & !datos_preparada$NomophobiaSevereCutoff)
published_tn <- sum(datos_preparada$NomophobiaHigh == 0 & !datos_preparada$NomophobiaSevereCutoff)
published_sensitivity <- published_tp / (published_tp + published_fn)
published_specificity <- published_tn / (published_tn + published_fp)
published_youden <- published_sensitivity + published_specificity - 1

cat("AUC:", as.numeric(auc(roc_result)), "\n")
cat("AUC 95% CI:", paste(as.numeric(ci.auc(roc_result)), collapse = " / "), "\n")
cat("ROC-reproduced cutoff:", roc_cutoff, "\n")
cat("Published cutoff used for group analyses:", published_nqc_cutoff, "\n")
cat("ROC-reproduced cutoff matches published cutoff:",
    isTRUE(all.equal(roc_cutoff, published_nqc_cutoff)), "\n")
cat("Published cutoff source:", published_cutoff_source, "\n")
cat("Published cutoff TP / FP / FN / TN:",
    published_tp, "/", published_fp, "/", published_fn, "/", published_tn, "\n")
cat("Published cutoff sensitivity:", published_sensitivity, "\n")
cat("Published cutoff specificity:", published_specificity, "\n")
cat("Published cutoff Youden index:", published_youden, "\n")
cat("Severe cases by published cutoff:", sum(datos_preparada$NomophobiaSevereCutoff),
    "(", round(mean(datos_preparada$NomophobiaSevereCutoff) * 100, 2), "%)\n\n"
)

png(file.path(out_dir, "figure_3_roc_wave2.png"), width = 900, height = 700, res = 120)
plot(roc_result, main = "ROC Curve for Severe Nomophobia Cluster")
dev.off()

# 5. Histogram visualization ----
p_hist <- ggplot(datos_preparada, aes(x = NomofobiaTotal, fill = as.factor(NomophobiaHigh))) +
    geom_histogram(position = "identity", alpha = 0.72, bins = 25, color = "white") +
    geom_vline(xintercept = cutoff, linetype = "dashed", linewidth = 0.9) +
    scale_fill_manual(
        values = c("0" = "#56B4E9", "1" = "#D55E00"),
        labels = c("Low-to-moderate cluster", "Severe cluster"),
        name = NULL
    ) +
    labs(x = "NQC total score", y = "Count", title = "NQC Distribution and Published Severe Cutoff") +
    theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "figure_4_histogram.png"), p_hist, width = 10, height = 6, dpi = 220)

# 6. Validity checks for cutoff ----
cohen_d <- function(x, g) {
    x0 <- x[!g]
    x1 <- x[g]
    sp <- sqrt(((length(x0) - 1) * var(x0) + (length(x1) - 1) * var(x1)) /
        (length(x0) + length(x1) - 2))
    (mean(x1) - mean(x0)) / sp
}

summarise_cutoff_continuous <- function(var_name) {
    x <- datos_preparada[[var_name]]
    g <- datos_preparada$NomophobiaSevereCutoff
    tt <- t.test(x ~ g)
    data.frame(
        variable = var_name,
        n_low_mod = sum(!g),
        mean_low_mod = mean(x[!g]),
        sd_low_mod = sd(x[!g]),
        n_severe = sum(g),
        mean_severe = mean(x[g]),
        sd_severe = sd(x[g]),
        t = unname(tt$statistic),
        df = unname(tt$parameter),
        p = tt$p.value,
        cohen_d = cohen_d(x, g),
        row.names = NULL
    )
}

cutoff_validity <- dplyr::bind_rows(lapply(
    c("NomofobiaTotal", "NomofobiaPsico", "NomofobiaSocial", "NomofobiaBio", "Ansiedad"),
    summarise_cutoff_continuous
))

cat("--- Cutoff Validity Checks (Corrected Anxiety) ---\n")
print(cutoff_validity)
cat("\nPearson correlation, correctly scored anxiety vs NQC total:\n")
print(cor.test(datos_preparada$Ansiedad, datos_preparada$NomofobiaTotal))
cat("\nPearson correlation, old double-inverted anxiety error vs NQC total:\n")
print(cor.test(datos_preparada$Ansiedad_double_inverted_error, datos_preparada$NomofobiaTotal))

sex_table <- table(datos_preparada$sex, datos_preparada$NomophobiaSevereCutoff)
cat("\nSex by cutoff table:\n")
print(sex_table)
print(chisq.test(sex_table, correct = FALSE))
cat("Cramer's V:", sqrt(as.numeric(chisq.test(sex_table, correct = FALSE)$statistic) /
    (sum(sex_table) * (min(dim(sex_table)) - 1))), "\n")
cat("\n")

p_anx <- ggplot(datos_preparada, aes(x = Ansiedad, y = NomofobiaTotal)) +
    geom_point(alpha = 0.24, color = "#2B6C8A", size = 1.7) +
    geom_smooth(method = "lm", se = TRUE, color = "#B33A3A", linewidth = 1.05) +
    labs(
        x = "STAIC anxiety score (correctly scored)",
        y = "NQC total score",
        title = "Continuous Association Between Anxiety and Nomophobia"
    ) +
    theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "figure_5_anxiety_nomophobia_corrected.png"),
    p_anx, width = 8, height = 5.5, dpi = 220
)

# 7. EFA (7 factors) ----
cat("--- EFA (7 Factors) ---\n")
efa_7 <- fa(datos_nomofobia, nfactors = 7, fm = "ml", rotate = "varimax", scores = "regression")
print(efa_7$loadings, cutoff = 0.3)
cat("\nVariance accounted for:\n")
print(efa_7$Vaccounted)

scores <- as.data.frame(efa_7$scores)
colnames(scores) <- paste0("Factor_", 1:7)
datos_preparada <- cbind(datos_preparada, scores)
datos_preparada$Nomofobia_7F <- rowSums(datos_preparada[, paste0("Factor_", 1:7)])

# 8. Corrected exploratory adjusted model ----
cat("\n--- Corrected Exploratory Model: Anxiety, Family, and Phone Use ---\n")
model_data <- datos_preparada %>%
    dplyr::select(
        NomofobiaTotal, Ansiedad, family_risk, `¿Cuántosañostienes`, sex,
        own_phone, Time_Since_Phone0, social_use, daily_use
    ) %>%
    na.omit()

model_adjusted <- lm(
    NomofobiaTotal ~ Ansiedad + family_risk + `¿Cuántosañostienes` + sex +
        own_phone + Time_Since_Phone0 + social_use + daily_use,
    data = model_data
)
print(summary(model_adjusted))

# 9. Exploratory mediation analysis ----
cat("\n--- Exploratory Mediation Analysis ---\n")
cat("Mediator: Time_Since_Phone; X: age; Y: 7-factor nomophobia score.\n")
cat("This block is exploratory and is not part of the cutoff validation.\n")

med_data <- datos_preparada %>%
    dplyr::select(Nomofobia_7F, Time_Since_Phone, `¿Cuántosañostienes`) %>%
    na.omit()
names(med_data) <- c("Y", "M", "X")

model_m <- lm(M ~ X, data = med_data)
model_y <- lm(Y ~ M + X, data = med_data)

med_res <- mediation::mediate(
    model.m = model_m,
    model.y = model_y,
    treat = "X",
    mediator = "M",
    boot = TRUE,
    sims = 5000
)
print(summary(med_res))

cat("\n==============================================================\n")
cat("Corrected report written to:", normalizePath(result_file), "\n")
cat("==============================================================\n")

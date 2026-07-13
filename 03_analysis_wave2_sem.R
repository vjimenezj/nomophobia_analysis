# ==============================================================================
# Script: 03_analysis_wave2_sem.R
# Paper 4: Anxiety, family relationship and smartphone exposure -> Nomophobia
#          Diathesis-exposure model (Wave 2, cross-sectional)
# Data:    data/second_wave/Nomofobia N1233 Preparada.sav
# Notes:   - STAIC A items are ALREADY reverse-scored in the prepared SAV
#            (see publications/second_wave/wave2_anxiety_scoring_correction_note.md).
#            Use `Ansiedad` / prepared items directly. Do NOT re-invert.
#          - NQC item allocation (verified against saved subscale scores):
#            Psico = items 1-10, Social = items 11-27, Bio = items 28-32.
#          - "Uso de redes" NQC items (19-23) are NOT used as exposure to avoid
#            circularity; exposure = behavioral variables external to the scale.
# ==============================================================================

out_dir <- file.path("outputs", "figures", "03_wave2_sem")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

pkgs <- c("haven", "dplyr", "lavaan", "semTools", "psych", "ggplot2",
          "sandwich", "lmtest")
for (p in pkgs) {
    if (!require(p, character.only = TRUE)) {
        install.packages(p, repos = "https://cloud.r-project.org")
        library(p, character.only = TRUE)
    }
}
set.seed(123)

result_file <- file.path(out_dir, "results_wave2_sem.txt")
sink(result_file, split = TRUE)
on.exit({ while (sink.number() > 0) sink() }, add = TRUE)

cat("==============================================================\n")
cat("  WAVE 2 SEM: DIATHESIS-EXPOSURE MODEL OF NOMOPHOBIA\n")
cat("==============================================================\n\n")

# 1. Data preparation ----------------------------------------------------------
datos_raw <- read_sav(file.path("data", "second_wave", "Nomofobia N1233 Preparada.sav"))

edad_var <- "¿Cuántosañostienes"
nqc_items_raw <- names(datos_raw)[13:44]

df <- datos_raw %>%
    filter(.data[[edad_var]] >= 9, .data[[edad_var]] <= 13)
cat("N after age 9-13 filter:", nrow(df), "\n")

# Exclude invalid all-4 NQC response pattern (same rule as script 02 /
# published cutoff paper) -> final analytic N = 1,153
invalid_nqc_pattern <- rowSums(
    sapply(df[nqc_items_raw], function(x) as.numeric(x) == 4),
    na.rm = TRUE
) == length(nqc_items_raw)
cat("Invalid all-4 NQC patterns removed:", sum(invalid_nqc_pattern), "\n")
df <- df[!invalid_nqc_pattern, ]

df <- df %>%
    mutate(
        Edad        = as.numeric(.data[[edad_var]]),
        Chica       = as.numeric(Señalaunaopciónsobretusexo == 1),
        # Family relationship item reversed: higher = better relationship
        FamRel      = 6 - as.numeric(Larelaciónquemantienescontufamilialaconsideras),
        Anx         = as.numeric(Ansiedad),        # correctly scored (see header)
        Nomo        = as.numeric(NomofobiaTotal),
        UsoDiario   = as.numeric(`¿Cuándoutilizaselmóvilseñalalaopciónquemásseparezca` == 1),
        MovilPropio = as.numeric(`¿Tienesteléfo2móvilpropio` == 1),
        UsoRedesChat = as.numeric(
            `Sitienesteléfonomóvilpropio¿paraquélousasseñalaunaopciónla` %in% c(3, 4)
        ),
        Exposicion  = UsoDiario + MovilPropio + UsoRedesChat,   # 0-3 index
        ExpoGrupo   = factor(ifelse(Exposicion == 0, "sin_exposicion", "con_exposicion"),
                             levels = c("sin_exposicion", "con_exposicion"))
    )

cat("Analytic N (9-13y):", nrow(df), "\n")
print(table(df$Exposicion, dnn = "Exposure index"))
print(table(df$ExpoGrupo))
cat("\n")

# NQC item names by dimension (verified allocation)
nqc_items   <- names(datos_raw)[13:44]
nqc_psico   <- nqc_items[1:10]
nqc_social  <- nqc_items[11:27]
nqc_bio     <- nqc_items[28:32]

# STAIC items (prepared, A already reversed)
staic_a <- c("@1Mesientocalmado", "@4Meencuentrodescansado", "@6Estoyrelajado",
             "@8Meencuentrosatisfecho", "@9Mesientofeliz", "@10Mesientoseguro",
             "@11Meencuentrobien", "@13Mesientoagradable", "@16Mesientoanimoso",
             "@18Meencuentroalegre")
staic_b <- c("@2Meencuentroinquieto", "@3Mesientonervioso", "@5Tengomiedo",
             "@7Estoypreocupado", "@12Mesientomolesto", "@14Meencuentroatemorizado",
             "@15Meencuentroconfuso", "@17Mesientoangustiado",
             "@19Meencuentrocontrariado", "@20Mesientotriste")

df[c(nqc_items, staic_a, staic_b)] <- lapply(df[c(nqc_items, staic_a, staic_b)], as.numeric)

# Sanity check: rebuilt sums must match saved scores
stopifnot(all(rowSums(df[nqc_psico])  == df$NomofobiaPsico))
stopifnot(all(rowSums(df[nqc_social]) == df$NomofobiaSocial))
stopifnot(all(rowSums(df[nqc_bio])    == df$NomofobiaBio))
stopifnot(all(rowSums(df[c(staic_a, staic_b)]) == df$Ansiedad))
cat("Item-to-subscale allocation verified against saved scores.\n\n")

# Rename items to lavaan-safe names
names(df)[match(nqc_items, names(df))] <- paste0("nq", 1:32)
names(df)[match(staic_a, names(df))]   <- paste0("stA", 1:10)
names(df)[match(staic_b, names(df))]   <- paste0("stB", 1:10)

# 2. Descriptives and reliability ----------------------------------------------
cat("--- Descriptives ---\n")
desc_vars <- c("Edad", "Chica", "FamRel", "Anx", "Nomo", "UsoDiario",
               "MovilPropio", "UsoRedesChat", "Exposicion")
print(round(psych::describe(df[desc_vars]), 2))
cat("\n--- Correlations (Pearson below / Spearman above not shown) ---\n")
print(round(cor(df[desc_vars], use = "pairwise"), 3))
cat("\n--- Reliability ---\n")
cat("NQC alpha:  ", round(psych::alpha(df[paste0("nq", 1:32)])$total$raw_alpha, 3), "\n")
cat("STAIC alpha:", round(psych::alpha(df[c(paste0("stA", 1:10), paste0("stB", 1:10))])$total$raw_alpha, 3), "\n")
cat("NQC omega (3-factor): see CFA below\n\n")

# 3. Measurement models (WLSMV, ordered items) ---------------------------------
cat("=== 3. MEASUREMENT MODELS ===\n\n")

mod_nqc <- paste0(
    "Psico  =~ ", paste(paste0("nq", 1:10),  collapse = " + "), "\n",
    "Social =~ ", paste(paste0("nq", 11:27), collapse = " + "), "\n",
    "Bio    =~ ", paste(paste0("nq", 28:32), collapse = " + "), "\n",
    "NOMO   =~ Psico + Social + Bio\n"
)
fit_nqc <- cfa(mod_nqc, data = df, ordered = paste0("nq", 1:32),
               estimator = "WLSMV", std.lv = TRUE)
cat("--- NQC second-order CFA (WLSMV) ---\n")
print(fitMeasures(fit_nqc, c("chisq.scaled", "df.scaled", "pvalue.scaled",
                             "cfi.scaled", "tli.scaled", "rmsea.scaled",
                             "srmr")))
cat("\n")

mod_staic <- paste0(
    "AnsA =~ ", paste(paste0("stA", 1:10), collapse = " + "), "\n",
    "AnsB =~ ", paste(paste0("stB", 1:10), collapse = " + "), "\n",
    "ANX  =~ AnsA + AnsB\n"
)
fit_staic <- cfa(mod_staic, data = df,
                 ordered = c(paste0("stA", 1:10), paste0("stB", 1:10)),
                 estimator = "WLSMV", std.lv = TRUE)
cat("--- STAIC second-order CFA (WLSMV) ---\n")
print(fitMeasures(fit_staic, c("chisq.scaled", "df.scaled", "pvalue.scaled",
                               "cfi.scaled", "tli.scaled", "rmsea.scaled",
                               "srmr")))
cat("\n")

# 4. Structural models (MLR + parcels for tractability) -------------------------
# Latent variables built from parcels (item-to-construct balance) so that the
# structural part converges cleanly with 1,154 cases and allows bootstrap.
cat("=== 4. STRUCTURAL MODELS ===\n\n")

parcel_means <- function(items, k = 3) {
    split_idx <- suppressWarnings(split(items, rep(1:k, length.out = length(items))))
    lapply(split_idx, function(s) rowMeans(df[s], na.rm = TRUE))
}
p_nomo <- data.frame(
    nomoP = rowMeans(df[paste0("nq", 1:10)]),
    nomoS = rowMeans(df[paste0("nq", 11:27)]),
    nomoB = rowMeans(df[paste0("nq", 28:32)])
)
p_anx <- setNames(as.data.frame(parcel_means(c(paste0("stA", 1:10),
                                               paste0("stB", 1:10)), 3)),
                  c("anx1", "anx2", "anx3"))
df <- cbind(df, p_nomo, p_anx)

# --- M1: mediation only  Fam -> Anx -> Nomo -----------------------------------
m1 <- '
  ANX  =~ anx1 + anx2 + anx3
  NOMO =~ nomoP + nomoS + nomoB

  ANX  ~ a*FamRel + Edad + Chica
  NOMO ~ b*ANX + cprime*FamRel + Edad + Chica

  indirecto := a*b
  total     := cprime + a*b
  prop_med  := (a*b) / (cprime + a*b)
'
fit_m1 <- sem(m1, data = df, estimator = "ML", se = "bootstrap",
              bootstrap = 5000, parallel = "multicore")
cat("--- M1: Family -> Anxiety -> Nomophobia (bootstrap 5000) ---\n")
summary(fit_m1, standardized = TRUE, ci = TRUE, fit.measures = TRUE)
print(parameterEstimates(fit_m1, boot.ci.type = "perc") %>%
          filter(label %in% c("a", "b", "cprime", "indirecto", "total", "prop_med")))
cat("\n")

# --- M2: M1 + exposure main effects -------------------------------------------
m2 <- '
  ANX  =~ anx1 + anx2 + anx3
  NOMO =~ nomoP + nomoS + nomoB

  ANX  ~ a*FamRel + Edad + Chica
  NOMO ~ b*ANX + cprime*FamRel + UsoDiario + MovilPropio + UsoRedesChat + Edad + Chica

  indirecto := a*b
'
fit_m2 <- sem(m2, data = df, estimator = "MLR")
cat("--- M2: M1 + exposure main effects (MLR) ---\n")
summary(fit_m2, standardized = TRUE, fit.measures = TRUE)
cat("\n--- M1 vs M2 (AIC/BIC; M2 fitted with ML for comparability) ---\n")
fit_m1_ml <- sem(m1, data = df, estimator = "ML")
fit_m2_ml <- sem(m2, data = df, estimator = "ML")
print(rbind(M1 = c(AIC = AIC(fit_m1_ml), BIC = BIC(fit_m1_ml)),
            M2 = c(AIC = AIC(fit_m2_ml), BIC = BIC(fit_m2_ml))))
cat("\n")

# --- M3a: multigroup test of moderation (no exposure vs any exposure) ---------
# Cleanest latent test: is the ANX -> NOMO path invariant across exposure groups?
m3 <- '
  ANX  =~ anx1 + anx2 + anx3
  NOMO =~ nomoP + nomoS + nomoB

  ANX  ~ FamRel + Edad + Chica
  NOMO ~ b*ANX + FamRel + Edad + Chica
'
fit_free  <- sem(m3, data = df, group = "ExpoGrupo", estimator = "MLR")
fit_equal <- sem(m3, data = df, group = "ExpoGrupo", estimator = "MLR",
                 group.equal = "regressions")
fit_eq_b  <- sem(gsub("b\\*ANX", "c(b1,b1)*ANX", m3), data = df,
                 group = "ExpoGrupo", estimator = "MLR")
cat("--- M3a: Multigroup (sin_exposicion vs con_exposicion) ---\n")
cat("Free model, ANX->NOMO by group:\n")
pe <- parameterEstimates(fit_free, standardized = TRUE)
print(pe[pe$label == "b", c("group", "est", "se", "pvalue", "std.all")])
cat("\nLR test, constraining ONLY b (ANX->NOMO) equal across groups:\n")
print(lavTestLRT(fit_free, fit_eq_b))
cat("\nLR test, all regressions equal:\n")
print(lavTestLRT(fit_free, fit_equal))
cat("\n")

# --- M3b: latent interaction via double mean centering (sensitivity) ----------
cat("--- M3b: Latent interaction ANX x Exposicion (product indicators, DMC) ---\n")
df_int <- indProd(df, var1 = c("anx1", "anx2", "anx3"),
                  var2 = "Exposicion", match = FALSE,
                  meanC = TRUE, doubleMC = TRUE)
m3b <- '
  ANX    =~ anx1 + anx2 + anx3
  NOMO   =~ nomoP + nomoS + nomoB
  ANXxE  =~ anx1.Exposicion + anx2.Exposicion + anx3.Exposicion

  ANX ~ FamRel + Edad + Chica
  NOMO ~ b*ANX + w*Exposicion + int*ANXxE + FamRel + Edad + Chica
'
fit_m3b <- sem(m3b, data = df_int, estimator = "MLR")
summary(fit_m3b, standardized = TRUE, fit.measures = TRUE)
cat("\n")

# --- Moderation with observed scores, HC3 robust SEs (matches manuscript) ----
cat("--- Observed-score moderations (HC3 robust standard errors) ---\n")
df_c <- df %>% mutate(Anx_c = Anx - mean(Anx), FamRel_c = FamRel - mean(FamRel),
                      Expo_c = Exposicion - mean(Exposicion))
hc3 <- function(m) lmtest::coeftest(m, vcov. = sandwich::vcovHC(m, type = "HC3"))

cat("\nAnx x FamRel (solo):\n")
print(hc3(lm(Nomo ~ Anx_c * FamRel_c + Edad + Chica, df_c)))
cat("\nAnx x Exposicion (solo):\n")
print(hc3(lm(Nomo ~ Anx_c * Expo_c + Edad + Chica, df_c)))
cat("\nAnx x Exposicion controlando FamRel:\n")
print(hc3(lm(Nomo ~ Anx_c * Expo_c + FamRel_c + Edad + Chica, df_c)))
cat("\nBoth interactions simultaneously:\n")
print(hc3(lm(Nomo ~ Anx_c * Expo_c + Anx_c * FamRel_c + Edad + Chica, df_c)))

cat("\nHierarchical regression (HC3), steps 1-4:\n")
steps <- list(
    Nomo ~ Edad + Chica,
    Nomo ~ Edad + Chica + FamRel_c + Anx_c,
    Nomo ~ Edad + Chica + FamRel_c + Anx_c + Expo_c,
    Nomo ~ Edad + Chica + FamRel_c + Anx_c + Expo_c +
        Anx_c:FamRel_c + Anx_c:Expo_c
)
fits <- lapply(steps, lm, data = df_c)
for (i in seq_along(fits)) {
    cat(sprintf("\nStep %d (R2 = %.3f):\n", i, summary(fits[[i]])$r.squared))
    print(hc3(fits[[i]]))
}
cat("\nDelta R2 F-tests:\n")
print(anova(fits[[1]], fits[[2]], fits[[3]], fits[[4]]))

cat("\nSimple slopes Anx -> Nomo by exposure level (HC3):\n")
for (e in 0:3) {
    s <- df[df$Exposicion == e, ]
    m <- lm(Nomo ~ Anx + Edad + Chica, s)
    ct <- lmtest::coeftest(m, vcov. = sandwich::vcovHC(m, type = "HC3"))
    cat(sprintf("  Exposicion=%d (n=%4d): b=%6.3f se=%.3f p=%.4f\n", e, nrow(s),
                ct["Anx", 1], ct["Anx", 2], ct["Anx", 4]))
}
cat("\n")

# --- H6: interaction across NQC dimensions (HC3) -------------------------------
cat("--- Anx x Exposicion by NQC dimension (HC3) ---\n")
for (sub in c("NomofobiaPsico", "NomofobiaSocial", "NomofobiaBio")) {
    m <- lm(as.formula(paste(sub, "~ Anx_c * Expo_c + Edad + Chica")), df_c)
    ct <- lmtest::coeftest(m, vcov. = sandwich::vcovHC(m, type = "HC3"))
    cat(sprintf("  %-16s int b=%.4f se=%.4f p=%.5f\n", sub,
                ct["Anx_c:Expo_c", 1], ct["Anx_c:Expo_c", 2], ct["Anx_c:Expo_c", 4]))
}
cat("\n")

# --- H5: moderated mediation (PROCESS model 14 equivalent, 5000 boot) ----------
cat("--- Moderated mediation: index = a * b3(Anx x Expo) ---\n")
set.seed(123)
nboot <- 5000
n <- nrow(df_c)
imm <- numeric(nboot)
cond <- matrix(NA_real_, nboot, 4)
expo_mean <- mean(df_c$Exposicion)
for (i in seq_len(nboot)) {
    s <- df_c[sample.int(n, n, replace = TRUE), ]
    a  <- coef(lm(Anx ~ FamRel + Edad + Chica, s))["FamRel"]
    bb <- coef(lm(Nomo ~ Anx_c * Expo_c + FamRel + Edad + Chica, s))
    imm[i] <- a * bb["Anx_c:Expo_c"]
    for (e in 0:3) cond[i, e + 1] <- a * (bb["Anx_c"] + bb["Anx_c:Expo_c"] * (e - expo_mean))
}
a_hat  <- coef(lm(Anx ~ FamRel + Edad + Chica, df_c))["FamRel"]
b_full <- coef(lm(Nomo ~ Anx_c * Expo_c + FamRel + Edad + Chica, df_c))
cat(sprintf("Index = %.4f, boot 95%% CI [%.4f, %.4f]\n",
            a_hat * b_full["Anx_c:Expo_c"], quantile(imm, .025), quantile(imm, .975)))
for (e in 0:3) {
    ce <- a_hat * (b_full["Anx_c"] + b_full["Anx_c:Expo_c"] * (e - expo_mean))
    cat(sprintf("  Conditional indirect at Expo=%d: %.4f [%.4f, %.4f]\n",
                e, ce, quantile(cond[, e + 1], .025), quantile(cond[, e + 1], .975)))
}
cat("\n")

# 5. Figures --------------------------------------------------------------------
theme_pub <- theme_classic(base_size = 12)

fig1 <- ggplot(df, aes(Anx, Nomo, color = factor(Exposicion))) +
    geom_point(alpha = .25, size = 1) +
    geom_smooth(method = "lm", se = TRUE) +
    scale_color_viridis_d(name = "Exposure index\n(own phone + daily + social use)") +
    labs(x = "Trait anxiety (STAIC)", y = "Nomophobia (NQC total)",
         title = "Anxiety converts into nomophobia only under smartphone exposure") +
    theme_pub
ggsave(file.path(out_dir, "Fig1_interaction_anx_exposure.pdf"), fig1, width = 8, height = 5.5)
ggsave(file.path(out_dir, "Fig1_interaction_anx_exposure.tiff"), fig1,
       width = 8, height = 5.5, dpi = 300, compression = "lzw")

slopes <- do.call(rbind, lapply(0:3, function(e) {
    s <- df[df$Exposicion == e, ]
    m <- summary(lm(Nomo ~ Anx + Edad + Chica, s))$coefficients
    data.frame(Exposicion = e, b = m["Anx", 1], se = m["Anx", 2], n = nrow(s))
}))
fig2 <- ggplot(slopes, aes(Exposicion, b)) +
    geom_col(fill = "steelblue", alpha = .8) +
    geom_errorbar(aes(ymin = b - 1.96 * se, ymax = b + 1.96 * se), width = .15) +
    geom_text(aes(label = paste0("n=", n)), vjust = -2.5, size = 3.2) +
    labs(x = "Smartphone exposure index (0-3)",
         y = "Slope: anxiety -> nomophobia (unstandardized)",
         title = "Diathesis-exposure: anxiety-nomophobia slope by exposure") +
    theme_pub
ggsave(file.path(out_dir, "Fig2_slopes_by_exposure.pdf"), fig2, width = 7, height = 5)
ggsave(file.path(out_dir, "Fig2_slopes_by_exposure.tiff"), fig2,
       width = 7, height = 5, dpi = 300, compression = "lzw")

cat("Figures saved to", out_dir, "\n")

# 6. Anxious-resilient profile (descriptive) ------------------------------------
cat("\n=== 6. ANXIOUS-RESILIENT vs ANXIOUS-VULNERABLE (Anx >= P75) ===\n")
q75 <- quantile(df$Anx, .75)
hi <- df %>% filter(Anx >= q75) %>%
    mutate(grupo = case_when(
        Nomo <= quantile(Nomo, 1/3) ~ "resiliente",
        Nomo >= quantile(Nomo, 2/3) ~ "vulnerable",
        TRUE ~ "medio"))
cat("High-anxiety subsample n =", nrow(hi), "(Anx P75 =", q75, ")\n\n")
comp_vars <- c("Nomo", "Anx", "FamRel", "UsoDiario", "MovilPropio",
               "UsoRedesChat", "Edad", "Chica")
print(hi %>% filter(grupo != "medio") %>% group_by(grupo) %>%
          summarise(across(all_of(comp_vars), \(x) round(mean(x), 2)), n = n()))
for (v in comp_vars) {
    a <- hi[[v]][hi$grupo == "resiliente"]; b <- hi[[v]][hi$grupo == "vulnerable"]
    tt <- t.test(a, b)
    d  <- (mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 2)
    cat(sprintf("  %-13s t=%6.2f p=%.4f d=%5.2f\n", v, tt$statistic, tt$p.value, d))
}

cat("\nDone. Full log:", result_file, "\n")
sink()

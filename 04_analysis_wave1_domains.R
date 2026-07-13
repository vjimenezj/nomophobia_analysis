# ==============================================================================
# Script: 04_analysis_wave1_domains.R
# Paper 5: Which domains explain child nomophobia? Domain-level variance
#          decomposition (Shapley/LMG) + nonlinear robustness (random forest)
# Data:    data/first_wave/Nomofobia_primera_oleada.sav  (N = 592, ages 9-13)
# Domains: (1) Demographics, (2) Smartphone access, (3) Use patterns,
#          (4) Family/academic context, (5) Risk behaviors
# Notes:   - Outcome NQC-32 (wave 1 item allocation: Psico_1-10, Social_11-25,
#            Bio_26-32).
#          - Multiple imputation (mice, m = 20) for predictors; outcome NOT
#            imputed (cases with missing outcome are dropped).
#          - Domain-level Shapley decomposition computed manually over the
#            2^5 = 32 domain subsets; bootstrap CIs (Bca not needed; percentile).
#          - Sensitivity: NQC without use-overlapping items (Social_19-23).
# ==============================================================================

out_dir <- file.path("outputs", "figures", "04_wave1_domains")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

pkgs <- c("haven", "dplyr", "mice", "ranger", "ggplot2", "psych")
for (p in pkgs) {
    if (!require(p, character.only = TRUE)) {
        install.packages(p, repos = "https://cloud.r-project.org")
        library(p, character.only = TRUE)
    }
}
set.seed(123)

result_file <- file.path(out_dir, "results_wave1_domains.txt")
sink(result_file, split = TRUE)
on.exit({ while (sink.number() > 0) sink() }, add = TRUE)

cat("==============================================================\n")
cat("  WAVE 1: DOMAIN-LEVEL VARIANCE DECOMPOSITION OF NOMOPHOBIA\n")
cat("==============================================================\n\n")

# 1. Data preparation ----------------------------------------------------------
raw <- read_sav(file.path("data", "first_wave", "Nomofobia_primera_oleada.sav"))

nqc_items   <- grep("^(Psico|Social|Bio)_", names(raw), value = TRUE)
stopifnot(length(nqc_items) == 32)
raw[nqc_items] <- lapply(raw[nqc_items], as.numeric)
raw$Nomo      <- rowSums(raw[nqc_items])
# Sensitivity outcome: exclude items conceptually overlapping with use
# predictors (need for social networks/likes/sharing/news: Social_19-23)
overlap_items <- paste0("Social_", 19:23)
raw$Nomo_sens <- rowSums(raw[setdiff(nqc_items, overlap_items)])

cat("NQC alpha (32 items):", round(psych::alpha(raw[nqc_items])$total$raw_alpha, 3), "\n")

dat <- raw %>%
    transmute(
        Nomo, Nomo_sens,
        # D1 Demographics
        Edad         = as.numeric(Edad),
        Chica        = as.numeric(Sexo == 2),
        # D2 Access
        UsaMovil     = as.numeric(MOVIL_DC),
        MovilPropio  = as.numeric(Movil_PROPIETARIO == 1),
        EdadPrimer   = ifelse(Edad_primer_movil == 0, NA, as.numeric(Edad_primer_movil)),
        SinMovilFlag = as.numeric(Edad_primer_movil == 0 | is.na(Edad_primer_movil)),
        # D3 Use patterns
        UsoRedes     = as.numeric(Movil_usos_Redes),
        UsoChat      = as.numeric(Movil_usos_chatear),
        UsoJugar     = as.numeric(Movil_usos_jugar),
        UsoVideos    = as.numeric(MOVIL_USOS_VER_VIDEOS),
        UsoFotos     = as.numeric(Movil_usos_Fotos_videos),
        TodaSemana   = as.numeric(MOVIL_TIEMPO1 == 1),
        TodoDia      = as.numeric(Movil_TIEMPO2 == 1),
        # D4 Family/academic
        RelFam       = as.numeric(Relacion_familia),
        Monoparental = as.numeric(VIVES_CON != 0),
        Nota         = suppressWarnings(as.numeric(as.character(Nota_media))),
        # D5 Risk behaviors
        Fumado       = as.numeric(Fumado),
        Alcohol      = as.numeric(Consumido_alcohol)
    ) %>%
    filter(!is.na(Nomo))

cat("N with outcome:", nrow(dat), "\n")
cat("Missingness per predictor:\n")
print(sort(colSums(is.na(dat)), decreasing = TRUE))

domains <- list(
    Demographics    = c("Edad", "Chica"),
    Access          = c("UsaMovil", "MovilPropio", "EdadPrimer", "SinMovilFlag"),
    UsePatterns     = c("UsoRedes", "UsoChat", "UsoJugar", "UsoVideos",
                        "UsoFotos", "TodaSemana", "TodoDia"),
    FamilyAcademic  = c("RelFam", "Monoparental", "Nota"),
    RiskBehaviors   = c("Fumado", "Alcohol")
)
dnames <- names(domains)

# 2. Multiple imputation --------------------------------------------------------
cat("\n=== 2. MULTIPLE IMPUTATION (mice, m = 20) ===\n")
pred_vars <- unlist(domains, use.names = FALSE)
imp <- mice(dat[c("Nomo", pred_vars)], m = 20, maxit = 20,
            printFlag = FALSE, seed = 123)
# do not let Nomo be imputed (it has no NA by construction) but keep as predictor
completed <- lapply(seq_len(20), function(i) complete(imp, i))

# 3. Domain-level Shapley decomposition -----------------------------------------
cat("\n=== 3. DOMAIN-LEVEL SHAPLEY (LMG) DECOMPOSITION ===\n")

r2_fun <- function(df, doms, y = "Nomo") {
    if (length(doms) == 0) return(0)
    f <- reformulate(unlist(domains[doms]), response = y)
    summary(lm(f, data = df))$r.squared
}

all_subsets <- unlist(lapply(0:5, function(k) combn(dnames, k, simplify = FALSE)),
                      recursive = FALSE)
skey <- function(s) paste(sort(s), collapse = "+")

shapley_domains <- function(df, y = "Nomo") {
    r2s <- setNames(
        vapply(all_subsets, function(s) r2_fun(df, s, y), numeric(1)),
        vapply(all_subsets, skey, character(1))
    )
    out <- setNames(numeric(length(dnames)), dnames)
    n <- length(dnames)
    for (k in dnames) {
        others <- setdiff(dnames, k)
        for (r in 0:length(others)) {
            for (S in combn(others, r, simplify = FALSE)) {
                w <- factorial(r) * factorial(n - r - 1) / factorial(n)
                out[k] <- out[k] + w * (r2s[skey(c(S, k))] - r2s[skey(S)])
            }
        }
    }
    list(shapley = out, total = r2s[skey(dnames)],
         alone  = vapply(dnames, function(k) r2s[skey(k)], numeric(1)),
         unique = vapply(dnames, function(k)
             r2s[skey(dnames)] - r2s[skey(setdiff(dnames, k))], numeric(1)))
}

# Pool across imputations
res_list <- lapply(completed, shapley_domains)
pool_mat <- sapply(res_list, function(r) r$shapley)
shap_pooled  <- rowMeans(pool_mat)
total_pooled <- mean(sapply(res_list, `[[`, "total"))
alone_pooled <- rowMeans(sapply(res_list, `[[`, "alone"))
uniq_pooled  <- rowMeans(sapply(res_list, `[[`, "unique"))

cat(sprintf("\nTotal R2 (pooled over imputations) = %.3f\n\n", total_pooled))
tab <- data.frame(
    Domain    = dnames,
    Shapley   = round(shap_pooled, 3),
    PctOfR2   = round(100 * shap_pooled / total_pooled, 1),
    UniqueDR2 = round(uniq_pooled, 3),
    R2alone   = round(alone_pooled, 3)
)
print(tab[order(-tab$Shapley), ], row.names = FALSE)

# 4. Bootstrap CIs (percentile, 2000 resamples on first completed dataset,
#    re-imputed noise negligible relative to sampling error) -------------------
cat("\n=== 4. BOOTSTRAP CIs (2,000 resamples) ===\n")
nboot <- 2000
d1 <- completed[[1]]
boot_shap <- matrix(NA_real_, nboot, length(dnames),
                    dimnames = list(NULL, dnames))
boot_diff <- numeric(nboot)   # UsePatterns - Access difference
for (b in seq_len(nboot)) {
    s <- d1[sample.int(nrow(d1), replace = TRUE), ]
    r <- shapley_domains(s)
    boot_shap[b, ] <- r$shapley
    boot_diff[b]   <- r$shapley["UsePatterns"] - r$shapley["Access"]
}
for (k in dnames) {
    ci <- quantile(boot_shap[, k], c(.025, .975))
    cat(sprintf("  %-15s Shapley = %.3f [%.3f, %.3f]\n",
                k, shap_pooled[k], ci[1], ci[2]))
}
ci_d <- quantile(boot_diff, c(.025, .975))
cat(sprintf("\n  Difference UsePatterns - Access: %.3f [%.3f, %.3f]\n",
            shap_pooled["UsePatterns"] - shap_pooled["Access"], ci_d[1], ci_d[2]))

# 5. Nonlinear robustness: random forest, leave-domain-out OOB R2 ---------------
# (leave-domain-out avoids the baseline mismatch of naive permutation
#  importance computed on training predictions)
cat("\n=== 5. RANDOM FOREST ROBUSTNESS (leave-domain-out, OOB R2) ===\n")
rf_oob <- function(vars) {
    rf <- ranger(reformulate(vars, "Nomo"), data = d1, num.trees = 2000,
                 seed = 123, oob.error = TRUE)
    1 - rf$prediction.error / var(d1$Nomo)
}
r2_full_rf <- rf_oob(pred_vars)
cat(sprintf("Full RF OOB R2 = %.3f\n", r2_full_rf))
grp_imp <- sapply(dnames, function(k) {
    r2_full_rf - rf_oob(setdiff(pred_vars, domains[[k]]))
})
cat("Leave-domain-out OOB delta R2:\n")
print(round(sort(grp_imp, decreasing = TRUE), 3))

# 6. Sensitivity analyses --------------------------------------------------------
cat("\n=== 6. SENSITIVITY ===\n")
cat("\n(a) Outcome without use-overlapping items (Social_19-23):\n")
d1s <- d1; d1s$Nomo <- dat$Nomo_sens[match(rownames(d1), rownames(dat))]
d1s <- d1s[!is.na(d1s$Nomo), ]
rs <- shapley_domains(d1s)
print(round(sort(rs$shapley, decreasing = TRUE), 3))
cat(sprintf("Total R2 = %.3f\n", rs$total))

cat("\n(b) By NQC dimension:\n")
dims <- list(Psico = paste0("Psico_", 1:10),
             Social = paste0("Social_", 11:25),
             Bio = paste0("Bio_", 26:32))
for (nm in names(dims)) {
    dd <- d1
    dd$Nomo <- rowSums(raw[match(rownames(d1), rownames(raw)), dims[[nm]]])
    r <- shapley_domains(dd)
    cat(sprintf("  %-7s totalR2=%.3f | ", nm, r$total))
    print(round(sort(r$shapley, decreasing = TRUE), 3))
}

cat("\n(c) Within-domain dominance (UsePatterns predictors, LMG at item level):\n")
r2_one <- function(v) summary(lm(reformulate(v, "Nomo"), d1))$r.squared
print(round(sort(sapply(domains$UsePatterns, r2_one), decreasing = TRUE), 3))

# 7. Figure ----------------------------------------------------------------------
ci_lo <- apply(boot_shap, 2, quantile, .025)
ci_hi <- apply(boot_shap, 2, quantile, .975)
figd <- data.frame(Domain = factor(dnames, levels = dnames[order(shap_pooled)]),
                   Shapley = shap_pooled, lo = ci_lo, hi = ci_hi)
fig <- ggplot(figd, aes(Shapley, Domain)) +
    geom_col(fill = "steelblue", alpha = .85) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = .18) +
    labs(x = expression("Shapley contribution to " * R^2),
         y = NULL,
         title = "Which domains explain child nomophobia?",
         subtitle = sprintf("Domain-level Shapley decomposition (total R² = %.2f, N = %d)",
                            total_pooled, nrow(d1))) +
    theme_classic(base_size = 12)
ggsave(file.path(out_dir, "Fig1_domain_shapley.pdf"), fig, width = 7.5, height = 4.5)
ggsave(file.path(out_dir, "Fig1_domain_shapley.tiff"), fig,
       width = 7.5, height = 4.5, dpi = 300, compression = "lzw")
cat("\nFigure saved to", out_dir, "\n")

cat("\nDone. Full log:", result_file, "\n")
sink()

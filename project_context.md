# Project Context: Nomophobia Analysis

## Project Overview
Status: **Active Pipeline** (updated Jul 2026; see README.md for folder map).
Targeting 6 publications (Children 9-13y). 2 published, 3 manuscript-ready, 1 planned.

## Publication Roadmap

### 1. NQC Validation (Wave 1) - *Published 2023*
*   López et al., Atención Primaria, 55, 102528. PDF in `publications/published/`.

### 2. Measurement & Cutoff (Wave 2) - *Published 2025*
*   **Script**: `02_analysis_wave2_comprehensive.R`
*   Jiménez et al., PRBM, DOI 10.2147/PRBM.S532429.
*   **Key Finding**: Cutoff **101.5**. ~4.9% Prevalence. STAIC scoring note in `publications/published/`.

### 3. Mediation: Family -> Nomophobia -> Grades (Wave 1, N=497) - *Ready for submission (CHBR)*
*   **Script**: `01_analysis_wave1_mediation.R`
*   **Manuscript**: `publications/03_mediation_CHBR/Nomophobia_FINAL_CHBR_submission.docx`
    (red-marked twin shows all edits vs v3; old versions archived).
*   **Key Finding**: ACME = 0.043 [0.015, 0.080]; ~22% mediated. Results verified against data;
    3 defective references repaired; 61 refs; Elsevier-compliant highlights/keywords.

### 4. Diathesis-Exposure Model: Anxiety, Family & Smartphone Exposure (Pub 4) - *Manuscript Ready*
*   **Data**: Wave 2 (N = 1,153; all-4 invalid case excluded; HC3 robust SEs).
*   **Script**: `03_analysis_wave2_sem.R` (run locally to confirm lavaan values)
*   **Manuscript**: `publications/04_diathesis_exposure_CHB/paper4_manuscript_CHB.docx` (target: Computers in Human Behavior; structure modeled on Tams et al., 2018).
*   **Key Findings**:
    *   Mediation wins: Fam $\rightarrow$ Anx $\rightarrow$ Nomo (indirect = -1.71 [-2.50, -1.02], 24% mediated). Family buffering rejected (p = .644).
    *   Star result: at zero smartphone exposure, Anx-Nomo slope = 0.01 (ns, n = 258); under exposure 0.79-1.08. Index of moderated mediation = -0.64 [-1.07, -0.22].
    *   Anxious-resilient children differ in exposure (d ~ 1.1) far more than in family (d = 0.63).

### 5. Domain-Level Variance Decomposition (Wave 1, Pub 5) - *Manuscript Ready*
*   **Data**: Wave 1 (N = 592; MICE m = 20).
*   **Script**: `04_analysis_wave1_domains.R` (run locally to confirm values)
*   **Manuscript**: `publications/05_domains_JBA/paper5_manuscript_JBA.docx` (target: Journal of Behavioral Addictions; comparative-benchmarking framing a la Orben & Przybylski, 2019).
*   **Key Findings**:
    *   Total R² = .51. Shapley: use patterns .229 (45%) > access .152 (30%), diff significant [.007, .149]; risk .054 > demographics .044 > family .033.
    *   Smartphone domains = 75% of explained variance. Strongest single predictor: social networking use (R² = .288); gaming ~0.
    *   Ranking replicates under RF (leave-domain-out) and without overlapping NQC items; physiological dimension is access-led (exception).

### 6. Longitudinal Trends (Planned - Pub 6)
*   **Focus**: Consistent factors across waves.

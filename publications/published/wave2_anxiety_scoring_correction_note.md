# Wave 2 Anxiety Scoring Correction Note

Date: 2026-06-13

## Issue

The Wave 2 script was double-inverting the STAIC A-scale items when reading
`data/second_wave/Nomofobia N1233 Preparada.sav`.

The local STAIC scoring instructions state that A-scale items must be
reverse-scored before summing A + B. That instruction is correct for the
original Google Forms/Excel export. However, the prepared SAV file had already
applied this reversal to the A-scale items.

## Evidence

The prepared SAV was compared row-by-row with
`data/second_wave/Nomofobia_RAW.xlsx`.

For all positive A-scale items:

```text
prepared SAV item = 4 - original Excel item
```

For all negative B-scale items:

```text
prepared SAV item = original Excel item
```

Therefore, in the prepared SAV:

```text
AAnsiedad = sum(prepared A items)
BAnsiedad = sum(prepared B items)
Ansiedad  = AAnsiedad + BAnsiedad
```

The saved `Ansiedad` variable is thus the correctly scored anxiety variable
for analyses using the prepared SAV. Applying `4 - A` again produces an
incorrect double-inverted score.

## Script Correction

`02_analysis_wave2_comprehensive.R` now:

- Pre-specifies the published severe-nomophobia cutoff as `NQC >= 101.5`
  from Jimenez-Jimenez et al. (2025), Psychology Research and Behavior
  Management, DOI: `10.2147/PRBM.S532429`.
- Keeps the ROC/clustering block as a reproduction check and confirms that the
  re-estimated ROC cutoff matches the published cutoff (`101.5`).
- Audits the prepared SAV against the original Excel export.
- Stops if the expected A-reversed/B-direct pattern is not found.
- Uses the prepared A items directly when computing `AAnsiedad`.
- Keeps an audit-only variable named `Ansiedad_double_inverted_error`.
- Reports the correlation between correct anxiety and the double-inverted
  error score.
- Reports reliability in the final analytic sample.
- Uses the corrected anxiety score in cutoff validity checks and adjusted
  exploratory models.

## Corrected Key Values

Final analytic sample:

```text
N = 1,153
Age: M = 11.35, SD = 1.29
Girls: n = 548, 47.5%
Boys: n = 605, 52.5%
```

Reliability:

```text
NQC alpha = 0.910
STAIC alpha, correctly oriented final sample = 0.847
```

Correctly scored STAIC anxiety:

```text
M = 28.77, SD = 6.10, range = 20-56
```

Cutoff validity, using the published threshold `NQC >= 101.5`:

```text
Low-to-moderate group: n = 1,097, anxiety M = 28.55, SD = 5.93
Severe group:          n = 56,    anxiety M = 33.14, SD = 7.75
Welch t = -4.37, df = 58.33, p = 5.12e-05
Cohen's d = 0.76
```

Correlation:

```text
Correct anxiety vs NQC total: r = .232, p = 1.38e-15
Double-inverted error vs NQC total: r = .146, p = 6.89e-07
Correct anxiety vs double-inverted error: r = -.280
```

## Manuscript Corrections Made

`publications/second_wave/paper2_cutoff.txt` was updated to replace the old
double-inverted anxiety values:

```text
Old: M = 38.68 vs. 36.83, p = .019, d = 0.38
New: M = 33.14 vs. 28.55, p < .001, d = 0.76
```

Additional corrections made in the same file:

- Removed the unsupported phrase "weekly smartphone use" from the final sample
  description.
- Corrected final-sample age and sex descriptives.
- Corrected cluster ranges: low-to-moderate `32-112`, severe `95-149`.
- Corrected cluster Welch t-test: `t = -22.63`, `df = 39.29`, `d = 2.87`.
- Corrected Table 2 caption, which previously referred to threshold `103.5`.
- Corrected Table 3 sample sizes: `n = 1,097` and `n = 56`.
- Corrected the swapped psychological/social dimension rows in Table 3.
- Corrected physiological effect size: `d = 1.96`.
- Corrected sex comparison: `p = .321`, Cramer's `V = .03`.

## Obsolete Outputs Removed

The old exploratory directory
`outputs/figures/02_wave2_continuous_exploration` was removed because it
contained figures and reports generated during the mistaken double-inversion
interpretation.

The corrected output is now:

```text
outputs/figures/02_wave2_cutoff/results_wave2_comprehensive.txt
```

# Nomophobia Analysis — Proyecto de investigación (niños 9–13 años)

Pipeline de publicaciones sobre nomofobia infantil a partir de dos olas de encuesta escolar en España (wave 1: N = 592, prepandemia 2020; wave 2: N = 1.233/1.153 analítico).

## Estructura

```
├── 01_analysis_wave1_mediation.R      # Pub 3: mediación familia→nomofobia→notas (wave 1)
├── 02_analysis_wave2_comprehensive.R  # Pub 2: cutoff NQC≥101.5 + auditoría STAIC (wave 2)
├── 03_analysis_wave2_sem.R            # Pub 4: modelo diátesis–exposición, lavaan (wave 2)
├── 04_analysis_wave1_domains.R        # Pub 5: descomposición Shapley por dominios (wave 1)
├── data/
│   ├── first_wave/    # Nomofobia_primera_oleada.sav (N=592) + sintaxis SPSS originales
│   └── second_wave/   # Nomofobia N1233 Preparada.sav (usar esta; STAIC A ya invertida,
│                      #   ver publications/published/wave2_anxiety_scoring_correction_note.md)
├── outputs/figures/   # Salidas de cada script (01_, 02_, 03_...)
├── publications/
│   ├── published/                  # Pub 1 (validación, At. Primaria 2023), Pub 2 (cutoff,
│   │                               #   PRBM 2025, DOI 10.2147/PRBM.S532429) + nota STAIC
│   ├── 03_mediation_CHBR/          # → CHBR. FINAL_CHBR_cambios_en_rojo (marcado interno)
│   │   │                           #   y FINAL_CHBR_submission (limpio, para envío)
│   │   └── old_versions/           # v1–v4 históricas
│   ├── 04_diathesis_exposure_CHB/  # → Computers in Human Behavior. Manuscrito + figuras
│   └── 05_domains_JBA/             # → Journal of Behavioral Addictions. Manuscrito + figura
├── archive/           # nomophobia_prediction_models.rds (ML exploratorio, mar 2025)
└── project_context.md # Roadmap y hallazgos clave por publicación
```

## Ejecución

Los scripts R se ejecutan **desde la raíz del proyecto** (rutas relativas a `data/` y `outputs/`).
Los scripts 03 y 04 escriben sus resultados en `outputs/figures/03_wave2_sem/` y
`outputs/figures/04_wave1_domains/` respectivamente.

## Reglas de datos importantes

- **Wave 2**: usar siempre `Nomofobia N1233 Preparada.sav`. La variable `Ansiedad` ya está
  correctamente calculada (NO re-invertir la escala A del STAIC). Muestra analítica: 9–13 años
  y exclusión de 1 caso con patrón inválido all-4 en NQC → N = 1.153.
- **Wave 1**: asignación NQC: psicológica ítems 1–10, social 11–25, biológica 26–32.
  Mediación (Pub 3): caso completo N = 497.
- Asignación NQC wave 2: psicológica 1–10, social 11–27, fisiológica 28–32.

## Estado (jul 2026)

| Pub | Tema | Estado | Destino |
|---|---|---|---|
| 1 | Validación NQC | Publicada (2023) | Atención Primaria |
| 2 | Cutoff severidad | Publicada (2025) | PRBM |
| 3 | Mediación familia→nomo→notas | Lista para envío | CHBR |
| 4 | Diátesis–exposición | Manuscrito listo (ejecutar 03_*.R para confirmar cifras) | CHB |
| 5 | Dominios (Shapley) | Manuscrito listo (ejecutar 04_*.R para confirmar cifras) | JBA |
| 6 | Pre-post COVID / longitudinal | Pendiente | — |

## Pendientes de cierre

- Pub 3: verificación final de DOIs añadidos sin DOI; confirmar autoría Geng & Liu (2025);
  el envío usa `Nomophobia_FINAL_CHBR_submission.docx`.
- Pub 4 y 5: correr scripts R locales y sustituir/confirmar cifras del manuscrito.
- Seguridad: el token de GitHub fue eliminado del disco (`github_PAT.txt`), pero **revócalo
  en GitHub** — puede persistir en el historial de git (207MB, estructura antigua sin commitear).

* Encoding: UTF-8.
**20 JUNIO 21**

*Cálculo P de los 6 componentes finales. Como el componenete 6 salía un alfa de 0,561 y p baja. paso item 40, 41 y 42 a componente 5. El componente 7 pasa a componente 6**

*Alfa componente 1*

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Social_23 Social_31 Social_32 
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=ANOVA.


* Alfa componente 2*

DATASET ACTIVATE ConjuntoDatos1.
  RELIABILITY
  /VARIABLES=Social_26 Social_27 Social_28 Social_29 Social_30 Bio_39 
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=ANOVA.

**C3**

DATASET ACTIVATE ConjuntoDatos1.

RELIABILITY
  /VARIABLES= Psico_4 Psico_5 Psico_7 Psico_8 Psico_9 Psico_11 Psico_12 Psico_13
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=ANOVA.

**C4**

DATASET ACTIVATE ConjuntoDatos1.

RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_6 Psico_10 Bio_37 
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=ANOVA.

**C5***

DATASET ACTIVATE ConjuntoDatos1.

RELIABILITY
  /VARIABLES= Social_14 Social_15 Social_17 Social_20 Bio_40 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=ANOVA.

**C6**

DATASET ACTIVATE ConjuntoDatos1.

RELIABILITY
  /VARIABLES= Bio_34 Bio_35 Bio_36 
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=ANOVA.



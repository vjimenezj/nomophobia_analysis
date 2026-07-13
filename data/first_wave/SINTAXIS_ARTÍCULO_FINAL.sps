* Encoding: UTF-8.
*** 26 Junio 2021**

**TABLA 1*
**Faltan items 19, 21, 22, 33 y 38 porque se vio que los niños no los entendían. Se eliminan también los items 2, 16, 18, 24 y 25.*
*La tabla 1, por tanto, se hace sin esos ITEMS; se evalúan solo 32**

*TABLA 2*
**De este mismo análisis sale la tabla 2 que es la matriz de componente rotado**

RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15  Social_17  Social_20 Social_23 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_34 Bio_35 Bio_36 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

FACTOR 
  /VARIABLES Psico_1 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15  Social_17  Social_20 Social_23 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_34 Bio_35 Bio_36 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /MISSING LISTWISE 
  /ANALYSIS Psico_1 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15  Social_17  Social_20 Social_23 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_34 Bio_35 Bio_36 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /PRINT UNIVARIATE INITIAL KMO AIC EXTRACTION ROTATION 
  /FORMAT SORT BLANK(.4) 
  /PLOT EIGEN 
  /CRITERIA MINEIGEN(1) ITERATE(50) 
  /EXTRACTION PC 
  /CRITERIA ITERATE(50) 
  /ROTATION VARIMAX 
  /METHOD=CORRELATION. 


* TABLA 3*
*Es la figura de la encuesta final*

* TABLA 4*

**CÁLCULO DE APHA PARA PILOTO GLOBAL Y TRES COMPONENTES***

RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Social_13
    Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 Social_21 Social_22 Social_23 Social_24 Social_25 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 Bio_32 Bio_33 Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

*Dimensión psicológica cálculo alfa*

RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

* Dimensión social*

RELIABILITY
  /VARIABLES= Social_13 Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 Social_21 Social_22 Social_23 Social_24 Social_25 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

*Dimensión biológica**

RELIABILITY
  /VARIABLES= Bio_32 Bio_33 Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

**CÁCULO ALFA PARA ESTUDIO DE CAMPO 42 ITEMS Y TRES COMPONENTES***

RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 Social_21 Social_22 Social_23 Social_24 Social_25 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Social_33 Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40 Bio_41 Bio_42
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

*Alfa Dimensión psicológica**

RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
          /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

**Dimensión social**

RELIABILITY
  /VARIABLES= Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 Social_21 Social_22 Social_23 Social_24 Social_25 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Social_33 
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

*Dimensión biológica***

RELIABILITY
  /VARIABLES= Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40 Bio_41 Bio_42
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

*CÁCULO ALFA PARA ESTUDIO DE CAMPO ESCALA FINAL DE 32 ITEMS*

RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15 Social_17 Social_20 Social_23 Social_26 Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_34 Bio_35 Bio_36 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.
 
*ALFA DIMENSIÓN PSICO**

RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_13 Bio_37
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

**Alfa dimensión social*

RELIABILITY
  /VARIABLES= Psico_5 Psico_11 Psico_12 Social_14 Social_15 Social_17 Social_20 Social_23 Social_26 Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_39 Bio_40
    /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

*Dimensión biológica**

RELIABILITY
  /VARIABLES= Bio_34 Bio_35 Bio_36 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.


*Cálculo de la P cuestionario 42 items*

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 
    Psico_11 Psico_12 Psico_13 Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 
    Social_21 Social_22 Social_23 Social_24 Social_25 Social_26 Social_27 Social_28 Social_29 Social_30 
    Social_31 Social_32 Social_33 Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=ANOVA.

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 
    Psico_11 Psico_12 Psico_13
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=ANOVA.

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 
    Social_21 Social_22 Social_23 Social_24 Social_25 Social_26 Social_27 Social_28 Social_29 Social_30 
    Social_31 Social_32 Social_33 
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=ANOVA.

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES= Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=ANOVA.

*Cálculo P cuestionario 32 Items*

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15 Social_17 Social_20 Social_23 Social_26 Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_34 Bio_35 Bio_36 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=ANOVA.

**Dimensión PSICO*


DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_13 Bio_37
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=ANOVA.

*Dimensión Social*

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES= Psico_5 Psico_11 Psico_12 Social_14 Social_15 Social_17 Social_20 Social_23 Social_26 Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_39 Bio_40 
    /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=ANOVA.

*Dimensión BIO*


DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES= Bio_34 Bio_35 Bio_36 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=ANOVA.


** Pruebas sábado 26 de Junio 2021******

**** Quito items 9, 29, 32 y 36 para ver si se mantiene el alfa de la encuesta***

RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_5  Psico_7 Psico_8 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15 Social_16 Social_17 Social_18 Social_20 Social_23 Social_24 Social_26
    Social_27 Social_28 Social_30 Social_31 Bio_34 Bio_35 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA.

FACTOR 
  /VARIABLES Psico_1 Psico_3 Psico_4 Psico_5  Psico_7 Psico_8 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15 Social_16 Social_17 Social_18 Social_20 Social_23 Social_24 Social_26
    Social_27 Social_28 Social_30 Social_31 Bio_34 Bio_35 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /MISSING LISTWISE 
  /ANALYSIS Psico_1 Psico_3 Psico_4 Psico_5  Psico_7 Psico_8 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15 Social_16 Social_17 Social_18 Social_20 Social_23 Social_24 Social_26
    Social_27 Social_28 Social_30 Social_31 Bio_34 Bio_35 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /PRINT UNIVARIATE INITIAL KMO AIC EXTRACTION ROTATION 
  /FORMAT SORT BLANK(.4) 
  /PLOT EIGEN 
  /CRITERIA MINEIGEN(1) ITERATE(50) 
  /EXTRACTION PC 
  /CRITERIA ITERATE(50) 
  /ROTATION VARIMAX 
  /METHOD=CORRELATION. 

***1 JULIO 21*
*** COEFICIENTE INTRACLASE**


** 40 items PILOTO y 3 dimensiones**


RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Social_13
    Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 Social_21 Social_22 Social_23 Social_24 Social_25 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 Bio_32 Bio_33 Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
 /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.

*Dimensión psicológica*

RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
   /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.

* Dimensión social*

RELIABILITY
  /VARIABLES= Social_13 Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 Social_21 Social_22 Social_23 Social_24 Social_25 Social_26
    Social_27 Social_28 Social_29 Social_30 Social_31 
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
   /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.

*Dimensión biológica**

RELIABILITY
  /VARIABLES= Bio_32 Bio_33 Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
   /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.



*42 items y después las 3 dimensiones*

DATASET ACTIVATE ConjuntoDatos3.
RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 
    Psico_11 Psico_12 Psico_13 Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 
    Social_21 Social_22 Social_23 Social_24 Social_25 Social_26 Social_27 Social_28 Social_29 Social_30 
    Social_31 Social_32 Social_33 Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.


DATASET ACTIVATE ConjuntoDatos3.
RELIABILITY
  /VARIABLES=Psico_1 Psico_2 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 
    Psico_11 Psico_12 Psico_13
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.


DATASET ACTIVATE ConjuntoDatos3.
RELIABILITY
  /VARIABLES=Social_14 Social_15 Social_16 Social_17 Social_18 Social_19 Social_20 
    Social_21 Social_22 Social_23 Social_24 Social_25 Social_26 Social_27 Social_28 Social_29 Social_30 
    Social_31 Social_32 Social_33
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.


DATASET ACTIVATE ConjuntoDatos3.
RELIABILITY
  /VARIABLES=Bio_34 Bio_35 Bio_36 Bio_37 Bio_38 Bio_39 Bio_40 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.

* 32 items**

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_5 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_11 Psico_12 Psico_13
    Social_14 Social_15 Social_17 Social_20 Social_23 Social_26 Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_34 Bio_35 Bio_36 Bio_37 Bio_39 Bio_40
    Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.

**Dimensión PSICO*


DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES=Psico_1 Psico_3 Psico_4 Psico_6 Psico_7 Psico_8 Psico_9 Psico_10 Psico_13 Bio_37
      /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
  /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.


*Dimensión Social*

DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES= Psico_5 Psico_11 Psico_12 Social_14 Social_15 Social_17 Social_20 Social_23 Social_26 Social_27 Social_28 Social_29 Social_30 Social_31 Social_32 Bio_39 Bio_40 
    /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
   /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.


*Dimensión BIO*


DATASET ACTIVATE ConjuntoDatos1.
RELIABILITY
  /VARIABLES= Bio_34 Bio_35 Bio_36 Bio_41 Bio_42
  /SCALE('ALL VARIABLES') ALL
  /MODEL=ALPHA
    /STATISTICS=CORR ANOVA FRIEDMAN
  /SUMMARY=MEANS
  /ICC=MODEL(MIXED) TYPE(CONSISTENCY) CIN=95 TESTVAL=0.










Survival Analysis: Clinical Outcomes
================
Hailey Mai
2025-12-19

## Setup

``` r
rm(list = ls(all.names = TRUE))
gc()
```

    ##          used (Mb) gc trigger (Mb) limit (Mb) max used (Mb)
    ## Ncells 492135 26.3    1048235   56         NA   715728 38.3
    ## Vcells 922372  7.1    8388608   64      24576  2010225 15.4

``` r
options(
  max.print = .Machine$integer.max,
  scipen = 999,
  stringsAsFactors = FALSE,
  dplyr.summarise.inform = FALSE
)
set.seed(42)
```

## Libraries

``` r
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.1.4     ✔ readr     2.1.5
    ## ✔ forcats   1.0.1     ✔ stringr   1.5.1
    ## ✔ ggplot2   4.0.0     ✔ tibble    3.3.0
    ## ✔ lubridate 1.9.4     ✔ tidyr     1.3.1
    ## ✔ purrr     1.1.0     
    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(survival)
library(ggsurvfit)
library(survminer)
```

    ## Loading required package: ggpubr
    ## 
    ## Attaching package: 'survminer'
    ## 
    ## The following object is masked from 'package:survival':
    ## 
    ##     myeloma

## Load Data

``` r
df <- read.csv("data/raw/breast_cancer_metabric.csv")
head(df)
```

    ##   Patient.ID Age.at.Diagnosis Type.of.Breast.Surgery   Cancer.Type
    ## 1    MB-0000            75.65             Mastectomy Breast Cancer
    ## 2    MB-0002            43.19      Breast Conserving Breast Cancer
    ## 3    MB-0005            48.87             Mastectomy Breast Cancer
    ## 4    MB-0006            47.68             Mastectomy Breast Cancer
    ## 5    MB-0008            76.97             Mastectomy Breast Cancer
    ## 6    MB-0010            78.77             Mastectomy Breast Cancer
    ##                        Cancer.Type.Detailed Cellularity Chemotherapy
    ## 1          Breast Invasive Ductal Carcinoma                       No
    ## 2          Breast Invasive Ductal Carcinoma        High           No
    ## 3          Breast Invasive Ductal Carcinoma        High          Yes
    ## 4 Breast Mixed Ductal and Lobular Carcinoma    Moderate          Yes
    ## 5 Breast Mixed Ductal and Lobular Carcinoma        High          Yes
    ## 6          Breast Invasive Ductal Carcinoma    Moderate           No
    ##   Pam50...Claudin.low.subtype Cohort ER.status.measured.by.IHC ER.Status
    ## 1                 claudin-low      1                   Positve  Positive
    ## 2                        LumA      1                   Positve  Positive
    ## 3                        LumB      1                   Positve  Positive
    ## 4                        LumB      1                   Positve  Positive
    ## 5                        LumB      1                   Positve  Positive
    ## 6                        LumB      1                   Positve  Positive
    ##   Neoplasm.Histologic.Grade HER2.status.measured.by.SNP6 HER2.Status
    ## 1                         3                      Neutral    Negative
    ## 2                         3                      Neutral    Negative
    ## 3                         2                      Neutral    Negative
    ## 4                         2                      Neutral    Negative
    ## 5                         3                      Neutral    Negative
    ## 6                         3                      Neutral    Negative
    ##   Tumor.Other.Histologic.Subtype Hormone.Therapy Inferred.Menopausal.State
    ## 1                     Ductal/NST             Yes                      Post
    ## 2                     Ductal/NST             Yes                       Pre
    ## 3                     Ductal/NST             Yes                       Pre
    ## 4                          Mixed             Yes                       Pre
    ## 5                          Mixed             Yes                      Post
    ## 6                     Ductal/NST             Yes                      Post
    ##   Integrative.Cluster Primary.Tumor.Laterality Lymph.nodes.examined.positive
    ## 1                4ER+                    Right                            10
    ## 2                4ER+                    Right                             0
    ## 3                   3                    Right                             1
    ## 4                   9                    Right                             3
    ## 5                   9                    Right                             8
    ## 6                   7                     Left                             0
    ##   Mutation.Count Nottingham.prognostic.index Oncotree.Code
    ## 1             NA                       6.044           IDC
    ## 2              2                       4.020           IDC
    ## 3              2                       4.030           IDC
    ## 4              1                       4.050          MDLC
    ## 5              2                       6.080          MDLC
    ## 6              4                       4.062           IDC
    ##   Overall.Survival..Months. Overall.Survival.Status PR.Status Radio.Therapy
    ## 1                 140.50000                  Living  Negative           Yes
    ## 2                  84.63333                  Living  Positive           Yes
    ## 3                 163.70000                Deceased  Positive            No
    ## 4                 164.93333                  Living  Positive           Yes
    ## 5                  41.36667                Deceased  Positive           Yes
    ## 6                   7.80000                Deceased  Positive           Yes
    ##   Relapse.Free.Status..Months. Relapse.Free.Status    Sex
    ## 1                       138.65        Not Recurred Female
    ## 2                        83.52        Not Recurred Female
    ## 3                       151.28            Recurred Female
    ## 4                       162.76        Not Recurred Female
    ## 5                        18.55            Recurred Female
    ## 6                         2.89            Recurred Female
    ##   X3.Gene.classifier.subtype Tumor.Size Tumor.Stage Patient.s.Vital.Status
    ## 1                  ER-/HER2-         22           2                 Living
    ## 2      ER+/HER2- High Prolif         10           1                 Living
    ## 3                                    15           2        Died of Disease
    ## 4                                    25           2                 Living
    ## 5      ER+/HER2- High Prolif         40           2        Died of Disease
    ## 6      ER+/HER2- High Prolif         31           4        Died of Disease

``` r
colnames(df)
```

    ##  [1] "Patient.ID"                     "Age.at.Diagnosis"              
    ##  [3] "Type.of.Breast.Surgery"         "Cancer.Type"                   
    ##  [5] "Cancer.Type.Detailed"           "Cellularity"                   
    ##  [7] "Chemotherapy"                   "Pam50...Claudin.low.subtype"   
    ##  [9] "Cohort"                         "ER.status.measured.by.IHC"     
    ## [11] "ER.Status"                      "Neoplasm.Histologic.Grade"     
    ## [13] "HER2.status.measured.by.SNP6"   "HER2.Status"                   
    ## [15] "Tumor.Other.Histologic.Subtype" "Hormone.Therapy"               
    ## [17] "Inferred.Menopausal.State"      "Integrative.Cluster"           
    ## [19] "Primary.Tumor.Laterality"       "Lymph.nodes.examined.positive" 
    ## [21] "Mutation.Count"                 "Nottingham.prognostic.index"   
    ## [23] "Oncotree.Code"                  "Overall.Survival..Months."     
    ## [25] "Overall.Survival.Status"        "PR.Status"                     
    ## [27] "Radio.Therapy"                  "Relapse.Free.Status..Months."  
    ## [29] "Relapse.Free.Status"            "Sex"                           
    ## [31] "X3.Gene.classifier.subtype"     "Tumor.Size"                    
    ## [33] "Tumor.Stage"                    "Patient.s.Vital.Status"

## Data Cleaning

``` r
df <- df %>%
  filter(
    Relapse.Free.Status != "" & !is.na(Relapse.Free.Status),
    !is.na(Relapse.Free.Status..Months.),
    Chemotherapy != "" & !is.na(Chemotherapy),
    Hormone.Therapy != "" & !is.na(Hormone.Therapy)
  )

df <- df %>%
  mutate(
    relapse_event = case_when(
      Relapse.Free.Status == "Recurred"     ~ 1,
      Relapse.Free.Status == "Not Recurred" ~ 0
    )
  )

head(df)
```

    ##   Patient.ID Age.at.Diagnosis Type.of.Breast.Surgery   Cancer.Type
    ## 1    MB-0000            75.65             Mastectomy Breast Cancer
    ## 2    MB-0002            43.19      Breast Conserving Breast Cancer
    ## 3    MB-0005            48.87             Mastectomy Breast Cancer
    ## 4    MB-0006            47.68             Mastectomy Breast Cancer
    ## 5    MB-0008            76.97             Mastectomy Breast Cancer
    ## 6    MB-0010            78.77             Mastectomy Breast Cancer
    ##                        Cancer.Type.Detailed Cellularity Chemotherapy
    ## 1          Breast Invasive Ductal Carcinoma                       No
    ## 2          Breast Invasive Ductal Carcinoma        High           No
    ## 3          Breast Invasive Ductal Carcinoma        High          Yes
    ## 4 Breast Mixed Ductal and Lobular Carcinoma    Moderate          Yes
    ## 5 Breast Mixed Ductal and Lobular Carcinoma        High          Yes
    ## 6          Breast Invasive Ductal Carcinoma    Moderate           No
    ##   Pam50...Claudin.low.subtype Cohort ER.status.measured.by.IHC ER.Status
    ## 1                 claudin-low      1                   Positve  Positive
    ## 2                        LumA      1                   Positve  Positive
    ## 3                        LumB      1                   Positve  Positive
    ## 4                        LumB      1                   Positve  Positive
    ## 5                        LumB      1                   Positve  Positive
    ## 6                        LumB      1                   Positve  Positive
    ##   Neoplasm.Histologic.Grade HER2.status.measured.by.SNP6 HER2.Status
    ## 1                         3                      Neutral    Negative
    ## 2                         3                      Neutral    Negative
    ## 3                         2                      Neutral    Negative
    ## 4                         2                      Neutral    Negative
    ## 5                         3                      Neutral    Negative
    ## 6                         3                      Neutral    Negative
    ##   Tumor.Other.Histologic.Subtype Hormone.Therapy Inferred.Menopausal.State
    ## 1                     Ductal/NST             Yes                      Post
    ## 2                     Ductal/NST             Yes                       Pre
    ## 3                     Ductal/NST             Yes                       Pre
    ## 4                          Mixed             Yes                       Pre
    ## 5                          Mixed             Yes                      Post
    ## 6                     Ductal/NST             Yes                      Post
    ##   Integrative.Cluster Primary.Tumor.Laterality Lymph.nodes.examined.positive
    ## 1                4ER+                    Right                            10
    ## 2                4ER+                    Right                             0
    ## 3                   3                    Right                             1
    ## 4                   9                    Right                             3
    ## 5                   9                    Right                             8
    ## 6                   7                     Left                             0
    ##   Mutation.Count Nottingham.prognostic.index Oncotree.Code
    ## 1             NA                       6.044           IDC
    ## 2              2                       4.020           IDC
    ## 3              2                       4.030           IDC
    ## 4              1                       4.050          MDLC
    ## 5              2                       6.080          MDLC
    ## 6              4                       4.062           IDC
    ##   Overall.Survival..Months. Overall.Survival.Status PR.Status Radio.Therapy
    ## 1                 140.50000                  Living  Negative           Yes
    ## 2                  84.63333                  Living  Positive           Yes
    ## 3                 163.70000                Deceased  Positive            No
    ## 4                 164.93333                  Living  Positive           Yes
    ## 5                  41.36667                Deceased  Positive           Yes
    ## 6                   7.80000                Deceased  Positive           Yes
    ##   Relapse.Free.Status..Months. Relapse.Free.Status    Sex
    ## 1                       138.65        Not Recurred Female
    ## 2                        83.52        Not Recurred Female
    ## 3                       151.28            Recurred Female
    ## 4                       162.76        Not Recurred Female
    ## 5                        18.55            Recurred Female
    ## 6                         2.89            Recurred Female
    ##   X3.Gene.classifier.subtype Tumor.Size Tumor.Stage Patient.s.Vital.Status
    ## 1                  ER-/HER2-         22           2                 Living
    ## 2      ER+/HER2- High Prolif         10           1                 Living
    ## 3                                    15           2        Died of Disease
    ## 4                                    25           2                 Living
    ## 5      ER+/HER2- High Prolif         40           2        Died of Disease
    ## 6      ER+/HER2- High Prolif         31           4        Died of Disease
    ##   relapse_event
    ## 1             0
    ## 2             0
    ## 3             1
    ## 4             0
    ## 5             1
    ## 6             1

``` r
table(df$Relapse.Free.Status)
```

    ## 
    ## Not Recurred     Recurred 
    ##         1176          803

## Time-to-Event

``` r
df$Relapse.Free.Status..Months. %>% head()
```

    ## [1] 138.65  83.52 151.28 162.76  18.55   2.89

``` r
df <- df %>% mutate(years_to_relapse = Relapse.Free.Status..Months. / 12)
head(df)
```

    ##   Patient.ID Age.at.Diagnosis Type.of.Breast.Surgery   Cancer.Type
    ## 1    MB-0000            75.65             Mastectomy Breast Cancer
    ## 2    MB-0002            43.19      Breast Conserving Breast Cancer
    ## 3    MB-0005            48.87             Mastectomy Breast Cancer
    ## 4    MB-0006            47.68             Mastectomy Breast Cancer
    ## 5    MB-0008            76.97             Mastectomy Breast Cancer
    ## 6    MB-0010            78.77             Mastectomy Breast Cancer
    ##                        Cancer.Type.Detailed Cellularity Chemotherapy
    ## 1          Breast Invasive Ductal Carcinoma                       No
    ## 2          Breast Invasive Ductal Carcinoma        High           No
    ## 3          Breast Invasive Ductal Carcinoma        High          Yes
    ## 4 Breast Mixed Ductal and Lobular Carcinoma    Moderate          Yes
    ## 5 Breast Mixed Ductal and Lobular Carcinoma        High          Yes
    ## 6          Breast Invasive Ductal Carcinoma    Moderate           No
    ##   Pam50...Claudin.low.subtype Cohort ER.status.measured.by.IHC ER.Status
    ## 1                 claudin-low      1                   Positve  Positive
    ## 2                        LumA      1                   Positve  Positive
    ## 3                        LumB      1                   Positve  Positive
    ## 4                        LumB      1                   Positve  Positive
    ## 5                        LumB      1                   Positve  Positive
    ## 6                        LumB      1                   Positve  Positive
    ##   Neoplasm.Histologic.Grade HER2.status.measured.by.SNP6 HER2.Status
    ## 1                         3                      Neutral    Negative
    ## 2                         3                      Neutral    Negative
    ## 3                         2                      Neutral    Negative
    ## 4                         2                      Neutral    Negative
    ## 5                         3                      Neutral    Negative
    ## 6                         3                      Neutral    Negative
    ##   Tumor.Other.Histologic.Subtype Hormone.Therapy Inferred.Menopausal.State
    ## 1                     Ductal/NST             Yes                      Post
    ## 2                     Ductal/NST             Yes                       Pre
    ## 3                     Ductal/NST             Yes                       Pre
    ## 4                          Mixed             Yes                       Pre
    ## 5                          Mixed             Yes                      Post
    ## 6                     Ductal/NST             Yes                      Post
    ##   Integrative.Cluster Primary.Tumor.Laterality Lymph.nodes.examined.positive
    ## 1                4ER+                    Right                            10
    ## 2                4ER+                    Right                             0
    ## 3                   3                    Right                             1
    ## 4                   9                    Right                             3
    ## 5                   9                    Right                             8
    ## 6                   7                     Left                             0
    ##   Mutation.Count Nottingham.prognostic.index Oncotree.Code
    ## 1             NA                       6.044           IDC
    ## 2              2                       4.020           IDC
    ## 3              2                       4.030           IDC
    ## 4              1                       4.050          MDLC
    ## 5              2                       6.080          MDLC
    ## 6              4                       4.062           IDC
    ##   Overall.Survival..Months. Overall.Survival.Status PR.Status Radio.Therapy
    ## 1                 140.50000                  Living  Negative           Yes
    ## 2                  84.63333                  Living  Positive           Yes
    ## 3                 163.70000                Deceased  Positive            No
    ## 4                 164.93333                  Living  Positive           Yes
    ## 5                  41.36667                Deceased  Positive           Yes
    ## 6                   7.80000                Deceased  Positive           Yes
    ##   Relapse.Free.Status..Months. Relapse.Free.Status    Sex
    ## 1                       138.65        Not Recurred Female
    ## 2                        83.52        Not Recurred Female
    ## 3                       151.28            Recurred Female
    ## 4                       162.76        Not Recurred Female
    ## 5                        18.55            Recurred Female
    ## 6                         2.89            Recurred Female
    ##   X3.Gene.classifier.subtype Tumor.Size Tumor.Stage Patient.s.Vital.Status
    ## 1                  ER-/HER2-         22           2                 Living
    ## 2      ER+/HER2- High Prolif         10           1                 Living
    ## 3                                    15           2        Died of Disease
    ## 4                                    25           2                 Living
    ## 5      ER+/HER2- High Prolif         40           2        Died of Disease
    ## 6      ER+/HER2- High Prolif         31           4        Died of Disease
    ##   relapse_event years_to_relapse
    ## 1             0       11.5541667
    ## 2             0        6.9600000
    ## 3             1       12.6066667
    ## 4             0       13.5633333
    ## 5             1        1.5458333
    ## 6             1        0.2408333

## Kaplan-Meier Estimation

``` r
surv_obj <- Surv(time = df$years_to_relapse, event = df$relapse_event)
head(surv_obj)
```

    ## [1] 11.5541667+  6.9600000+ 12.6066667  13.5633333+  1.5458333   0.2408333

``` r
s1 <- survfit(surv_obj ~ 1, data = df)
summary(s1)
```

    ## Call: survfit(formula = surv_obj ~ 1, data = df)
    ## 
    ##      time n.risk n.event survival  std.err lower 95% CI upper 95% CI
    ##   0.00000   1979       3    0.998 0.000875        0.997        1.000
    ##   0.00833   1975       1    0.998 0.001010        0.996        1.000
    ##   0.03000   1974       1    0.997 0.001129        0.995        1.000
    ##   0.05750   1973       2    0.996 0.001335        0.994        0.999
    ##   0.06833   1970       1    0.996 0.001427        0.993        0.999
    ##   0.11000   1967       1    0.995 0.001513        0.992        0.998
    ##   0.13417   1965       1    0.995 0.001595        0.992        0.998
    ##   0.17000   1962       1    0.994 0.001673        0.991        0.998
    ##   0.23333   1956       1    0.994 0.001748        0.991        0.997
    ##   0.24083   1954       1    0.993 0.001819        0.990        0.997
    ##   0.32583   1950       1    0.993 0.001888        0.989        0.997
    ##   0.32917   1949       1    0.992 0.001955        0.989        0.996
    ##   0.33167   1948       1    0.992 0.002019        0.988        0.996
    ##   0.34833   1947       1    0.991 0.002081        0.987        0.995
    ##   0.36500   1946       1    0.991 0.002142        0.987        0.995
    ##   0.41417   1944       1    0.990 0.002200        0.986        0.995
    ##   0.41917   1942       2    0.989 0.002313        0.985        0.994
    ##   0.43000   1940       1    0.989 0.002368        0.984        0.993
    ##   0.43583   1939       1    0.988 0.002421        0.984        0.993
    ##   0.48000   1937       1    0.988 0.002473        0.983        0.993
    ##   0.51500   1936       2    0.987 0.002573        0.982        0.992
    ##   0.53167   1934       1    0.986 0.002622        0.981        0.991
    ##   0.55667   1933       1    0.986 0.002670        0.981        0.991
    ##   0.57833   1932       1    0.985 0.002717        0.980        0.991
    ##   0.59250   1931       2    0.984 0.002808        0.979        0.990
    ##   0.59500   1929       1    0.984 0.002853        0.978        0.989
    ##   0.62500   1928       1    0.983 0.002897        0.978        0.989
    ##   0.63083   1927       1    0.983 0.002940        0.977        0.988
    ##   0.65250   1926       1    0.982 0.002982        0.976        0.988
    ##   0.66583   1925       1    0.982 0.003024        0.976        0.988
    ##   0.66917   1924       1    0.981 0.003065        0.975        0.987
    ##   0.67167   1923       1    0.981 0.003106        0.975        0.987
    ##   0.68500   1922       1    0.980 0.003146        0.974        0.986
    ##   0.69333   1921       2    0.979 0.003224        0.973        0.985
    ##   0.69667   1919       1    0.979 0.003262        0.972        0.985
    ##   0.71000   1918       1    0.978 0.003300        0.972        0.985
    ##   0.72083   1917       1    0.978 0.003338        0.971        0.984
    ##   0.73167   1916       1    0.977 0.003375        0.971        0.984
    ##   0.74000   1915       1    0.977 0.003412        0.970        0.983
    ##   0.74583   1914       1    0.976 0.003448        0.969        0.983
    ##   0.74833   1913       2    0.975 0.003519        0.968        0.982
    ##   0.75417   1911       2    0.974 0.003588        0.967        0.981
    ##   0.75917   1909       1    0.974 0.003623        0.966        0.981
    ##   0.77000   1908       1    0.973 0.003656        0.966        0.980
    ##   0.77333   1907       1    0.973 0.003690        0.965        0.980
    ##   0.77583   1906       1    0.972 0.003723        0.965        0.979
    ##   0.77833   1905       1    0.971 0.003756        0.964        0.979
    ##   0.78417   1904       1    0.971 0.003788        0.964        0.978
    ##   0.78917   1903       1    0.970 0.003821        0.963        0.978
    ##   0.80583   1901       1    0.970 0.003853        0.962        0.978
    ##   0.80833   1900       1    0.969 0.003884        0.962        0.977
    ##   0.81667   1899       1    0.969 0.003916        0.961        0.977
    ##   0.82000   1898       1    0.968 0.003947        0.961        0.976
    ##   0.82250   1897       1    0.968 0.003978        0.960        0.976
    ##   0.82750   1896       1    0.967 0.004008        0.960        0.975
    ##   0.83083   1895       1    0.967 0.004038        0.959        0.975
    ##   0.83333   1894       1    0.966 0.004068        0.958        0.974
    ##   0.84417   1893       3    0.965 0.004157        0.957        0.973
    ##   0.85833   1890       1    0.964 0.004186        0.956        0.973
    ##   0.86333   1889       1    0.964 0.004215        0.956        0.972
    ##   0.86583   1888       1    0.963 0.004243        0.955        0.972
    ##   0.88000   1887       1    0.963 0.004272        0.954        0.971
    ##   0.89083   1886       1    0.962 0.004300        0.954        0.971
    ##   0.89333   1884       2    0.961 0.004355        0.953        0.970
    ##   0.90167   1882       1    0.961 0.004383        0.952        0.969
    ##   0.90500   1881       2    0.960 0.004437        0.951        0.968
    ##   0.91000   1879       1    0.959 0.004464        0.951        0.968
    ##   0.92667   1878       1    0.959 0.004491        0.950        0.968
    ##   0.94833   1877       1    0.958 0.004518        0.949        0.967
    ##   0.95417   1876       1    0.958 0.004544        0.949        0.967
    ##   0.96500   1874       1    0.957 0.004570        0.948        0.966
    ##   0.97333   1873       1    0.957 0.004596        0.948        0.966
    ##   0.97583   1872       2    0.956 0.004648        0.947        0.965
    ##   0.97833   1870       1    0.955 0.004673        0.946        0.964
    ##   0.98167   1869       1    0.955 0.004699        0.945        0.964
    ##   1.00083   1868       1    0.954 0.004724        0.945        0.963
    ##   1.00583   1867       1    0.954 0.004749        0.944        0.963
    ##   1.01417   1866       1    0.953 0.004774        0.944        0.963
    ##   1.01667   1865       1    0.953 0.004799        0.943        0.962
    ##   1.02833   1863       1    0.952 0.004823        0.943        0.962
    ##   1.03583   1862       1    0.952 0.004848        0.942        0.961
    ##   1.03917   1861       1    0.951 0.004872        0.942        0.961
    ##   1.04417   1860       2    0.950 0.004920        0.940        0.960
    ##   1.05833   1858       1    0.950 0.004944        0.940        0.959
    ##   1.06083   1857       1    0.949 0.004968        0.939        0.959
    ##   1.06333   1856       2    0.948 0.005015        0.938        0.958
    ##   1.06667   1854       2    0.947 0.005061        0.937        0.957
    ##   1.06917   1852       2    0.946 0.005107        0.936        0.956
    ##   1.07167   1850       2    0.945 0.005152        0.935        0.955
    ##   1.07750   1848       2    0.944 0.005197        0.934        0.954
    ##   1.09917   1846       1    0.943 0.005220        0.933        0.954
    ##   1.10500   1843       1    0.943 0.005242        0.933        0.953
    ##   1.11000   1842       1    0.942 0.005264        0.932        0.953
    ##   1.11333   1841       1    0.942 0.005286        0.932        0.952
    ##   1.12417   1839       1    0.941 0.005308        0.931        0.952
    ##   1.12667   1838       1    0.941 0.005329        0.930        0.951
    ##   1.12917   1837       1    0.940 0.005351        0.930        0.951
    ##   1.13500   1836       1    0.940 0.005373        0.929        0.950
    ##   1.13750   1835       1    0.939 0.005394        0.929        0.950
    ##   1.14583   1834       2    0.938 0.005437        0.928        0.949
    ##   1.15167   1832       1    0.938 0.005458        0.927        0.949
    ##   1.16250   1831       1    0.937 0.005479        0.927        0.948
    ##   1.16750   1830       1    0.937 0.005500        0.926        0.948
    ##   1.17833   1828       1    0.936 0.005520        0.925        0.947
    ##   1.18167   1827       1    0.936 0.005541        0.925        0.947
    ##   1.18667   1826       1    0.935 0.005562        0.924        0.946
    ##   1.19000   1825       2    0.934 0.005603        0.923        0.945
    ##   1.20083   1823       1    0.934 0.005623        0.923        0.945
    ##   1.21167   1822       1    0.933 0.005643        0.922        0.944
    ##   1.21417   1821       1    0.933 0.005663        0.922        0.944
    ##   1.21750   1820       1    0.932 0.005683        0.921        0.943
    ##   1.22500   1819       1    0.932 0.005703        0.920        0.943
    ##   1.22833   1818       1    0.931 0.005723        0.920        0.942
    ##   1.24417   1816       1    0.931 0.005743        0.919        0.942
    ##   1.24750   1815       2    0.930 0.005782        0.918        0.941
    ##   1.26083   1812       1    0.929 0.005802        0.918        0.940
    ##   1.27167   1811       2    0.928 0.005840        0.917        0.940
    ##   1.27500   1809       1    0.928 0.005860        0.916        0.939
    ##   1.28000   1807       2    0.926 0.005898        0.915        0.938
    ##   1.28250   1805       1    0.926 0.005917        0.914        0.938
    ##   1.28833   1804       1    0.925 0.005936        0.914        0.937
    ##   1.30500   1803       2    0.924 0.005974        0.913        0.936
    ##   1.32417   1801       1    0.924 0.005992        0.912        0.936
    ##   1.32917   1800       2    0.923 0.006029        0.911        0.935
    ##   1.33750   1797       1    0.922 0.006048        0.911        0.934
    ##   1.34083   1796       1    0.922 0.006066        0.910        0.934
    ##   1.34333   1795       1    0.921 0.006085        0.909        0.933
    ##   1.38167   1794       1    0.921 0.006103        0.909        0.933
    ##   1.38667   1792       1    0.920 0.006121        0.908        0.932
    ##   1.39833   1791       2    0.919 0.006157        0.907        0.931
    ##   1.41417   1788       1    0.919 0.006175        0.907        0.931
    ##   1.42583   1787       1    0.918 0.006193        0.906        0.930
    ##   1.43667   1786       1    0.918 0.006211        0.906        0.930
    ##   1.44167   1785       1    0.917 0.006229        0.905        0.930
    ##   1.44500   1784       1    0.917 0.006246        0.905        0.929
    ##   1.45833   1783       1    0.916 0.006264        0.904        0.929
    ##   1.46083   1782       2    0.915 0.006299        0.903        0.928
    ##   1.46667   1779       1    0.915 0.006316        0.902        0.927
    ##   1.47500   1777       2    0.914 0.006351        0.901        0.926
    ##   1.48583   1775       1    0.913 0.006368        0.901        0.926
    ##   1.48833   1774       2    0.912 0.006403        0.900        0.925
    ##   1.49083   1772       2    0.911 0.006437        0.899        0.924
    ##   1.50750   1770       1    0.911 0.006454        0.898        0.923
    ##   1.51083   1769       1    0.910 0.006470        0.897        0.923
    ##   1.51833   1768       2    0.909 0.006504        0.896        0.922
    ##   1.52667   1766       2    0.908 0.006537        0.895        0.921
    ##   1.53750   1764       1    0.907 0.006554        0.895        0.920
    ##   1.54583   1763       1    0.907 0.006570        0.894        0.920
    ##   1.56000   1762       1    0.906 0.006587        0.894        0.919
    ##   1.56500   1760       1    0.906 0.006603        0.893        0.919
    ##   1.57083   1759       1    0.905 0.006619        0.893        0.918
    ##   1.57333   1758       1    0.905 0.006636        0.892        0.918
    ##   1.57583   1757       1    0.904 0.006652        0.891        0.917
    ##   1.58167   1756       1    0.904 0.006668        0.891        0.917
    ##   1.59000   1755       1    0.903 0.006684        0.890        0.917
    ##   1.60667   1754       1    0.903 0.006700        0.890        0.916
    ##   1.62250   1752       2    0.902 0.006732        0.889        0.915
    ##   1.62833   1749       2    0.901 0.006763        0.888        0.914
    ##   1.63083   1747       1    0.900 0.006779        0.887        0.914
    ##   1.64167   1746       2    0.899 0.006811        0.886        0.913
    ##   1.65000   1744       1    0.899 0.006826        0.885        0.912
    ##   1.66083   1743       1    0.898 0.006842        0.885        0.912
    ##   1.66667   1742       1    0.898 0.006857        0.884        0.911
    ##   1.66917   1740       1    0.897 0.006873        0.884        0.911
    ##   1.68000   1739       1    0.897 0.006888        0.883        0.910
    ##   1.68583   1738       1    0.896 0.006903        0.883        0.910
    ##   1.68833   1737       1    0.896 0.006919        0.882        0.909
    ##   1.69917   1736       2    0.895 0.006949        0.881        0.908
    ##   1.71333   1734       1    0.894 0.006964        0.881        0.908
    ##   1.71583   1733       1    0.894 0.006979        0.880        0.907
    ##   1.73250   1732       1    0.893 0.006994        0.879        0.907
    ##   1.74583   1731       1    0.893 0.007009        0.879        0.906
    ##   1.74917   1730       1    0.892 0.007024        0.878        0.906
    ##   1.75167   1729       1    0.891 0.007039        0.878        0.905
    ##   1.76000   1727       1    0.891 0.007054        0.877        0.905
    ##   1.76500   1726       1    0.890 0.007068        0.877        0.904
    ##   1.79000   1724       1    0.890 0.007083        0.876        0.904
    ##   1.79583   1723       1    0.889 0.007098        0.876        0.903
    ##   1.79833   1722       1    0.889 0.007113        0.875        0.903
    ##   1.80917   1721       2    0.888 0.007142        0.874        0.902
    ##   1.81167   1719       1    0.887 0.007156        0.873        0.901
    ##   1.82000   1718       1    0.887 0.007171        0.873        0.901
    ##   1.82583   1717       1    0.886 0.007185        0.872        0.901
    ##   1.83667   1714       2    0.885 0.007214        0.871        0.900
    ##   1.84250   1712       2    0.884 0.007242        0.870        0.899
    ##   1.86167   1710       2    0.883 0.007271        0.869        0.898
    ##   1.86667   1708       1    0.883 0.007285        0.869        0.897
    ##   1.87500   1707       2    0.882 0.007313        0.867        0.896
    ##   1.88583   1705       2    0.881 0.007341        0.866        0.895
    ##   1.89167   1703       1    0.880 0.007355        0.866        0.895
    ##   1.91333   1702       1    0.880 0.007368        0.865        0.894
    ##   1.91917   1701       2    0.879 0.007396        0.864        0.893
    ##   1.92417   1699       1    0.878 0.007410        0.864        0.893
    ##   1.93833   1698       2    0.877 0.007437        0.863        0.892
    ##   1.96000   1694       1    0.876 0.007451        0.862        0.891
    ##   1.97083   1691       1    0.876 0.007464        0.861        0.891
    ##   1.97917   1690       1    0.875 0.007478        0.861        0.890
    ##   1.99250   1689       1    0.875 0.007491        0.860        0.890
    ##   2.00083   1688       1    0.874 0.007505        0.860        0.889
    ##   2.00417   1687       2    0.873 0.007532        0.859        0.888
    ##   2.03417   1683       1    0.873 0.007545        0.858        0.888
    ##   2.03917   1682       1    0.872 0.007558        0.858        0.887
    ##   2.04500   1681       1    0.872 0.007572        0.857        0.887
    ##   2.04750   1680       1    0.871 0.007585        0.857        0.886
    ##   2.05333   1679       1    0.871 0.007598        0.856        0.886
    ##   2.06167   1677       1    0.870 0.007611        0.855        0.885
    ##   2.07000   1676       1    0.870 0.007624        0.855        0.885
    ##   2.08083   1675       1    0.869 0.007637        0.854        0.884
    ##   2.08917   1673       1    0.869 0.007651        0.854        0.884
    ##   2.09417   1672       1    0.868 0.007664        0.853        0.883
    ##   2.10250   1670       1    0.868 0.007677        0.853        0.883
    ##   2.10833   1669       1    0.867 0.007690        0.852        0.882
    ##   2.11083   1668       1    0.867 0.007703        0.852        0.882
    ##   2.13000   1667       1    0.866 0.007715        0.851        0.881
    ##   2.13250   1666       1    0.866 0.007728        0.851        0.881
    ##   2.15167   1664       1    0.865 0.007741        0.850        0.880
    ##   2.15500   1663       1    0.865 0.007754        0.849        0.880
    ##   2.16000   1662       1    0.864 0.007767        0.849        0.879
    ##   2.16833   1661       1    0.863 0.007779        0.848        0.879
    ##   2.17083   1660       1    0.863 0.007792        0.848        0.878
    ##   2.17917   1659       1    0.862 0.007805        0.847        0.878
    ##   2.18500   1658       1    0.862 0.007817        0.847        0.877
    ##   2.19000   1657       2    0.861 0.007843        0.846        0.876
    ##   2.20083   1654       1    0.860 0.007855        0.845        0.876
    ##   2.20417   1653       1    0.860 0.007867        0.845        0.875
    ##   2.20667   1652       1    0.859 0.007880        0.844        0.875
    ##   2.20917   1651       1    0.859 0.007892        0.843        0.874
    ##   2.22000   1650       1    0.858 0.007905        0.843        0.874
    ##   2.23417   1649       2    0.857 0.007929        0.842        0.873
    ##   2.23667   1647       1    0.857 0.007942        0.841        0.872
    ##   2.25583   1645       1    0.856 0.007954        0.841        0.872
    ##   2.25917   1644       3    0.855 0.007990        0.839        0.870
    ##   2.29417   1641       1    0.854 0.008002        0.839        0.870
    ##   2.30250   1640       1    0.854 0.008014        0.838        0.869
    ##   2.30500   1638       2    0.853 0.008038        0.837        0.868
    ##   2.32167   1635       1    0.852 0.008050        0.836        0.868
    ##   2.33000   1634       1    0.852 0.008062        0.836        0.867
    ##   2.33833   1633       1    0.851 0.008074        0.835        0.867
    ##   2.34417   1632       1    0.850 0.008086        0.835        0.866
    ##   2.34667   1631       1    0.850 0.008098        0.834        0.866
    ##   2.35750   1630       1    0.849 0.008110        0.834        0.865
    ##   2.37667   1629       1    0.849 0.008122        0.833        0.865
    ##   2.39000   1627       2    0.848 0.008145        0.832        0.864
    ##   2.39333   1625       2    0.847 0.008168        0.831        0.863
    ##   2.39583   1623       2    0.846 0.008192        0.830        0.862
    ##   2.40917   1620       1    0.845 0.008203        0.829        0.861
    ##   2.41250   1619       1    0.845 0.008215        0.829        0.861
    ##   2.42083   1618       1    0.844 0.008226        0.828        0.860
    ##   2.44000   1617       1    0.844 0.008238        0.828        0.860
    ##   2.45583   1616       1    0.843 0.008249        0.827        0.860
    ##   2.47250   1614       1    0.843 0.008260        0.827        0.859
    ##   2.48083   1613       1    0.842 0.008272        0.826        0.859
    ##   2.48667   1612       1    0.842 0.008283        0.826        0.858
    ##   2.49750   1611       1    0.841 0.008294        0.825        0.858
    ##   2.51667   1609       3    0.840 0.008328        0.823        0.856
    ##   2.54417   1604       1    0.839 0.008340        0.823        0.856
    ##   2.56333   1602       2    0.838 0.008362        0.822        0.854
    ##   2.57917   1598       1    0.837 0.008373        0.821        0.854
    ##   2.59083   1597       1    0.837 0.008384        0.821        0.853
    ##   2.60417   1596       1    0.836 0.008395        0.820        0.853
    ##   2.61500   1595       1    0.836 0.008407        0.820        0.852
    ##   2.62083   1594       1    0.835 0.008418        0.819        0.852
    ##   2.62583   1593       1    0.835 0.008429        0.818        0.851
    ##   2.64500   1592       1    0.834 0.008440        0.818        0.851
    ##   2.64833   1591       1    0.834 0.008451        0.817        0.850
    ##   2.66417   1590       1    0.833 0.008462        0.817        0.850
    ##   2.67583   1589       4    0.831 0.008505        0.815        0.848
    ##   2.67833   1585       2    0.830 0.008526        0.814        0.847
    ##   2.68333   1583       1    0.830 0.008537        0.813        0.846
    ##   2.69167   1582       1    0.829 0.008548        0.812        0.846
    ##   2.70000   1580       1    0.829 0.008559        0.812        0.845
    ##   2.71667   1577       1    0.828 0.008569        0.811        0.845
    ##   2.73000   1576       1    0.827 0.008580        0.811        0.844
    ##   2.73583   1575       1    0.827 0.008591        0.810        0.844
    ##   2.74667   1574       1    0.826 0.008601        0.810        0.843
    ##   2.75500   1573       1    0.826 0.008612        0.809        0.843
    ##   2.76083   1572       1    0.825 0.008622        0.809        0.842
    ##   2.77417   1570       1    0.825 0.008633        0.808        0.842
    ##   2.78500   1568       1    0.824 0.008643        0.808        0.841
    ##   2.78750   1567       1    0.824 0.008654        0.807        0.841
    ##   2.79333   1566       1    0.823 0.008664        0.806        0.840
    ##   2.80667   1564       2    0.822 0.008685        0.805        0.839
    ##   2.81000   1562       1    0.822 0.008695        0.805        0.839
    ##   2.81500   1561       1    0.821 0.008706        0.804        0.838
    ##   2.82083   1560       1    0.821 0.008716        0.804        0.838
    ##   2.83167   1559       1    0.820 0.008726        0.803        0.837
    ##   2.83750   1557       2    0.819 0.008747        0.802        0.836
    ##   2.85667   1554       1    0.819 0.008757        0.802        0.836
    ##   2.85917   1553       1    0.818 0.008767        0.801        0.835
    ##   2.87583   1551       1    0.817 0.008778        0.800        0.835
    ##   2.90000   1550       1    0.817 0.008788        0.800        0.834
    ##   2.92250   1548       2    0.816 0.008808        0.799        0.833
    ##   2.92500   1546       1    0.815 0.008818        0.798        0.833
    ##   2.93333   1544       1    0.815 0.008828        0.798        0.832
    ##   2.97667   1543       1    0.814 0.008838        0.797        0.832
    ##   2.98000   1542       1    0.814 0.008848        0.797        0.831
    ##   2.98250   1541       1    0.813 0.008858        0.796        0.831
    ##   3.01250   1539       1    0.813 0.008868        0.796        0.830
    ##   3.01500   1538       1    0.812 0.008878        0.795        0.830
    ##   3.04833   1536       1    0.812 0.008888        0.794        0.829
    ##   3.05083   1535       1    0.811 0.008898        0.794        0.829
    ##   3.05917   1534       1    0.811 0.008908        0.793        0.828
    ##   3.08083   1533       3    0.809 0.008937        0.792        0.827
    ##   3.08417   1530       1    0.808 0.008947        0.791        0.826
    ##   3.08917   1529       1    0.808 0.008957        0.791        0.826
    ##   3.10000   1528       1    0.807 0.008967        0.790        0.825
    ##   3.11417   1526       1    0.807 0.008976        0.789        0.825
    ##   3.11917   1525       2    0.806 0.008996        0.788        0.824
    ##   3.12500   1523       1    0.805 0.009005        0.788        0.823
    ##   3.12750   1522       2    0.804 0.009025        0.787        0.822
    ##   3.13083   1519       1    0.804 0.009034        0.786        0.822
    ##   3.13833   1518       1    0.803 0.009044        0.786        0.821
    ##   3.14417   1517       1    0.803 0.009053        0.785        0.821
    ##   3.15250   1516       1    0.802 0.009063        0.785        0.820
    ##   3.16583   1515       1    0.802 0.009072        0.784        0.820
    ##   3.17167   1514       1    0.801 0.009082        0.783        0.819
    ##   3.22333   1512       2    0.800 0.009101        0.782        0.818
    ##   3.26500   1509       1    0.799 0.009110        0.782        0.818
    ##   3.27583   1508       2    0.798 0.009129        0.781        0.817
    ##   3.30833   1506       1    0.798 0.009138        0.780        0.816
    ##   3.32750   1504       1    0.797 0.009147        0.780        0.815
    ##   3.33333   1503       1    0.797 0.009157        0.779        0.815
    ##   3.34167   1502       1    0.796 0.009166        0.779        0.814
    ##   3.35000   1501       1    0.796 0.009175        0.778        0.814
    ##   3.35833   1500       1    0.795 0.009184        0.777        0.813
    ##   3.36917   1499       1    0.795 0.009194        0.777        0.813
    ##   3.37167   1498       1    0.794 0.009203        0.776        0.812
    ##   3.37417   1497       1    0.794 0.009212        0.776        0.812
    ##   3.38000   1496       2    0.793 0.009230        0.775        0.811
    ##   3.41583   1492       1    0.792 0.009239        0.774        0.810
    ##   3.42417   1491       1    0.792 0.009248        0.774        0.810
    ##   3.43167   1490       1    0.791 0.009257        0.773        0.809
    ##   3.43500   1489       1    0.790 0.009266        0.773        0.809
    ##   3.44000   1488       1    0.790 0.009275        0.772        0.808
    ##   3.46500   1486       1    0.789 0.009284        0.771        0.808
    ##   3.47583   1485       1    0.789 0.009293        0.771        0.807
    ##   3.48417   1482       1    0.788 0.009302        0.770        0.807
    ##   3.51667   1479       1    0.788 0.009311        0.770        0.806
    ##   3.52000   1478       1    0.787 0.009320        0.769        0.806
    ##   3.52250   1477       2    0.786 0.009338        0.768        0.805
    ##   3.54417   1475       1    0.786 0.009347        0.768        0.804
    ##   3.55000   1473       1    0.785 0.009356        0.767        0.804
    ##   3.56917   1469       1    0.785 0.009364        0.766        0.803
    ##   3.57167   1468       1    0.784 0.009373        0.766        0.803
    ##   3.58250   1467       1    0.784 0.009382        0.765        0.802
    ##   3.60167   1466       1    0.783 0.009391        0.765        0.802
    ##   3.60500   1465       1    0.782 0.009400        0.764        0.801
    ##   3.63750   1463       1    0.782 0.009408        0.764        0.801
    ##   3.64333   1461       1    0.781 0.009417        0.763        0.800
    ##   3.67333   1460       1    0.781 0.009426        0.763        0.800
    ##   3.68417   1459       2    0.780 0.009443        0.761        0.799
    ##   3.71417   1456       1    0.779 0.009452        0.761        0.798
    ##   3.72250   1455       1    0.779 0.009461        0.760        0.797
    ##   3.73667   1453       1    0.778 0.009469        0.760        0.797
    ##   3.74167   1452       1    0.778 0.009478        0.759        0.796
    ##   3.74417   1450       1    0.777 0.009487        0.759        0.796
    ##   3.75250   1448       1    0.777 0.009495        0.758        0.795
    ##   3.77500   1446       1    0.776 0.009504        0.758        0.795
    ##   3.77750   1445       2    0.775 0.009521        0.757        0.794
    ##   3.78833   1443       1    0.774 0.009530        0.756        0.793
    ##   3.81000   1442       1    0.774 0.009538        0.755        0.793
    ##   3.81583   1441       1    0.773 0.009547        0.755        0.792
    ##   3.83500   1439       1    0.773 0.009555        0.754        0.792
    ##   3.84333   1438       1    0.772 0.009564        0.754        0.791
    ##   3.85667   1436       1    0.772 0.009572        0.753        0.791
    ##   3.86750   1435       1    0.771 0.009580        0.753        0.790
    ##   3.88417   1434       1    0.771 0.009589        0.752        0.790
    ##   3.88667   1433       1    0.770 0.009597        0.752        0.789
    ##   3.89000   1432       1    0.770 0.009606        0.751        0.789
    ##   3.92000   1431       1    0.769 0.009614        0.750        0.788
    ##   3.93083   1430       1    0.769 0.009622        0.750        0.788
    ##   3.95000   1428       1    0.768 0.009630        0.749        0.787
    ##   3.96917   1427       1    0.767 0.009639        0.749        0.787
    ##   3.98333   1425       1    0.767 0.009647        0.748        0.786
    ##   3.99083   1424       1    0.766 0.009655        0.748        0.786
    ##   3.99667   1423       1    0.766 0.009663        0.747        0.785
    ##   3.99917   1422       1    0.765 0.009672        0.747        0.784
    ##   4.01083   1421       1    0.765 0.009680        0.746        0.784
    ##   4.01583   1419       1    0.764 0.009688        0.745        0.783
    ##   4.02417   1418       2    0.763 0.009704        0.744        0.782
    ##   4.03000   1416       1    0.763 0.009712        0.744        0.782
    ##   4.04583   1415       1    0.762 0.009720        0.743        0.781
    ##   4.08167   1411       1    0.762 0.009729        0.743        0.781
    ##   4.09833   1408       1    0.761 0.009737        0.742        0.780
    ##   4.10083   1407       1    0.760 0.009745        0.742        0.780
    ##   4.16417   1403       1    0.760 0.009753        0.741        0.779
    ##   4.21583   1401       2    0.759 0.009769        0.740        0.778
    ##   4.22667   1399       1    0.758 0.009777        0.739        0.778
    ##   4.24333   1397       1    0.758 0.009785        0.739        0.777
    ##   4.27083   1395       1    0.757 0.009793        0.738        0.777
    ##   4.27333   1394       1    0.757 0.009801        0.738        0.776
    ##   4.33917   1392       1    0.756 0.009809        0.737        0.776
    ##   4.40500   1390       1    0.756 0.009817        0.737        0.775
    ##   4.41917   1388       1    0.755 0.009825        0.736        0.774
    ##   4.42167   1387       1    0.754 0.009833        0.735        0.774
    ##   4.43000   1386       1    0.754 0.009841        0.735        0.773
    ##   4.44083   1385       1    0.753 0.009849        0.734        0.773
    ##   4.45167   1384       1    0.753 0.009857        0.734        0.772
    ##   4.46833   1382       1    0.752 0.009865        0.733        0.772
    ##   4.47917   1380       1    0.752 0.009873        0.733        0.771
    ##   4.48167   1379       1    0.751 0.009881        0.732        0.771
    ##   4.50083   1378       1    0.751 0.009889        0.732        0.770
    ##   4.52000   1376       1    0.750 0.009897        0.731        0.770
    ##   4.56667   1373       1    0.750 0.009904        0.730        0.769
    ##   4.60500   1369       2    0.748 0.009920        0.729        0.768
    ##   4.62750   1367       1    0.748 0.009928        0.729        0.768
    ##   4.64667   1366       1    0.747 0.009936        0.728        0.767
    ##   4.72583   1362       1    0.747 0.009944        0.728        0.767
    ##   4.74000   1361       1    0.746 0.009951        0.727        0.766
    ##   4.76667   1357       1    0.746 0.009959        0.726        0.765
    ##   4.79417   1355       1    0.745 0.009967        0.726        0.765
    ##   4.80833   1353       1    0.745 0.009975        0.725        0.764
    ##   4.83000   1350       1    0.744 0.009983        0.725        0.764
    ##   4.83250   1349       1    0.744 0.009991        0.724        0.763
    ##   4.84917   1347       1    0.743 0.009998        0.724        0.763
    ##   4.89333   1345       1    0.742 0.010006        0.723        0.762
    ##   4.92833   1341       1    0.742 0.010014        0.722        0.762
    ##   5.00833   1336       1    0.741 0.010022        0.722        0.761
    ##   5.04083   1335       1    0.741 0.010030        0.721        0.761
    ##   5.08250   1330       1    0.740 0.010038        0.721        0.760
    ##   5.09583   1328       1    0.740 0.010046        0.720        0.760
    ##   5.14250   1326       1    0.739 0.010054        0.720        0.759
    ##   5.15083   1325       1    0.739 0.010061        0.719        0.758
    ##   5.18917   1319       1    0.738 0.010069        0.718        0.758
    ##   5.20583   1318       1    0.737 0.010077        0.718        0.757
    ##   5.21083   1317       1    0.737 0.010085        0.717        0.757
    ##   5.22167   1316       1    0.736 0.010093        0.717        0.756
    ##   5.23000   1312       1    0.736 0.010101        0.716        0.756
    ##   5.24667   1310       1    0.735 0.010109        0.716        0.755
    ##   5.26333   1307       1    0.735 0.010117        0.715        0.755
    ##   5.27417   1305       1    0.734 0.010125        0.714        0.754
    ##   5.28750   1302       1    0.733 0.010133        0.714        0.754
    ##   5.29583   1299       1    0.733 0.010140        0.713        0.753
    ##   5.29917   1298       1    0.732 0.010148        0.713        0.752
    ##   5.32917   1296       1    0.732 0.010156        0.712        0.752
    ##   5.33750   1295       1    0.731 0.010164        0.712        0.751
    ##   5.35083   1294       2    0.730 0.010180        0.710        0.750
    ##   5.37000   1291       1    0.729 0.010188        0.710        0.750
    ##   5.37250   1290       1    0.729 0.010195        0.709        0.749
    ##   5.41417   1287       1    0.728 0.010203        0.709        0.749
    ##   5.41667   1286       1    0.728 0.010211        0.708        0.748
    ##   5.44167   1284       1    0.727 0.010219        0.707        0.748
    ##   5.51500   1282       1    0.727 0.010226        0.707        0.747
    ##   5.54583   1281       1    0.726 0.010234        0.706        0.746
    ##   5.56167   1279       1    0.726 0.010242        0.706        0.746
    ##   5.56500   1278       2    0.724 0.010257        0.705        0.745
    ##   5.56750   1276       1    0.724 0.010265        0.704        0.744
    ##   5.60833   1275       1    0.723 0.010273        0.703        0.744
    ##   5.66083   1273       1    0.723 0.010280        0.703        0.743
    ##   5.70167   1272       1    0.722 0.010288        0.702        0.743
    ##   5.75083   1268       1    0.722 0.010296        0.702        0.742
    ##   5.75917   1267       1    0.721 0.010303        0.701        0.741
    ##   5.77583   1264       1    0.720 0.010311        0.700        0.741
    ##   5.79250   1261       2    0.719 0.010326        0.699        0.740
    ##   5.81667   1258       1    0.719 0.010334        0.699        0.739
    ##   5.85000   1254       1    0.718 0.010341        0.698        0.739
    ##   5.88250   1250       1    0.718 0.010349        0.698        0.738
    ##   5.90750   1247       1    0.717 0.010357        0.697        0.738
    ##   5.92667   1245       1    0.716 0.010364        0.696        0.737
    ##   5.98417   1237       1    0.716 0.010372        0.696        0.736
    ##   6.00083   1234       1    0.715 0.010380        0.695        0.736
    ##   6.00917   1233       1    0.715 0.010388        0.695        0.735
    ##   6.01417   1232       1    0.714 0.010395        0.694        0.735
    ##   6.03083   1231       1    0.714 0.010403        0.693        0.734
    ##   6.08000   1228       1    0.713 0.010411        0.693        0.734
    ##   6.08833   1227       2    0.712 0.010426        0.692        0.732
    ##   6.09083   1224       1    0.711 0.010434        0.691        0.732
    ##   6.10167   1222       1    0.711 0.010442        0.690        0.731
    ##   6.10500   1221       1    0.710 0.010449        0.690        0.731
    ##   6.10750   1220       1    0.709 0.010457        0.689        0.730
    ##   6.12083   1219       2    0.708 0.010472        0.688        0.729
    ##   6.13250   1216       1    0.708 0.010480        0.687        0.729
    ##   6.14000   1214       1    0.707 0.010487        0.687        0.728
    ##   6.15667   1213       1    0.707 0.010495        0.686        0.727
    ##   6.15917   1212       1    0.706 0.010502        0.686        0.727
    ##   6.16500   1210       1    0.705 0.010510        0.685        0.726
    ##   6.18167   1208       1    0.705 0.010517        0.684        0.726
    ##   6.20333   1204       1    0.704 0.010525        0.684        0.725
    ##   6.22000   1202       1    0.704 0.010532        0.683        0.725
    ##   6.25583   1198       1    0.703 0.010540        0.683        0.724
    ##   6.27500   1196       1    0.702 0.010548        0.682        0.723
    ##   6.30250   1195       1    0.702 0.010555        0.681        0.723
    ##   6.31000   1192       1    0.701 0.010563        0.681        0.722
    ##   6.41750   1186       1    0.701 0.010570        0.680        0.722
    ##   6.46083   1184       1    0.700 0.010578        0.680        0.721
    ##   6.48583   1181       1    0.699 0.010586        0.679        0.721
    ##   6.49083   1179       1    0.699 0.010593        0.678        0.720
    ##   6.57333   1174       1    0.698 0.010601        0.678        0.719
    ##   6.60667   1171       1    0.698 0.010609        0.677        0.719
    ##   6.65833   1164       1    0.697 0.010616        0.677        0.718
    ##   6.66083   1163       3    0.695 0.010640        0.675        0.716
    ##   6.70250   1157       1    0.695 0.010647        0.674        0.716
    ##   6.72417   1154       1    0.694 0.010655        0.674        0.715
    ##   6.79250   1151       1    0.693 0.010663        0.673        0.715
    ##   6.80333   1149       1    0.693 0.010671        0.672        0.714
    ##   6.80917   1148       1    0.692 0.010679        0.672        0.714
    ##   6.88583   1144       1    0.692 0.010686        0.671        0.713
    ##   6.92417   1143       1    0.691 0.010694        0.670        0.712
    ##   6.94333   1141       1    0.690 0.010702        0.670        0.712
    ##   6.96583   1139       1    0.690 0.010710        0.669        0.711
    ##   7.03667   1130       1    0.689 0.010718        0.669        0.711
    ##   7.04750   1129       1    0.689 0.010725        0.668        0.710
    ##   7.05083   1128       1    0.688 0.010733        0.667        0.709
    ##   7.07750   1125       1    0.687 0.010741        0.667        0.709
    ##   7.09167   1122       1    0.687 0.010749        0.666        0.708
    ##   7.09667   1120       1    0.686 0.010757        0.665        0.708
    ##   7.10500   1119       1    0.686 0.010765        0.665        0.707
    ##   7.11917   1117       1    0.685 0.010773        0.664        0.706
    ##   7.13250   1115       1    0.684 0.010780        0.664        0.706
    ##   7.16583   1110       1    0.684 0.010788        0.663        0.705
    ##   7.17083   1109       1    0.683 0.010796        0.662        0.705
    ##   7.17417   1108       1    0.682 0.010804        0.662        0.704
    ##   7.18750   1107       1    0.682 0.010812        0.661        0.703
    ##   7.21750   1104       1    0.681 0.010820        0.660        0.703
    ##   7.22000   1103       1    0.681 0.010827        0.660        0.702
    ##   7.28917   1095       1    0.680 0.010835        0.659        0.702
    ##   7.34917   1091       1    0.679 0.010843        0.658        0.701
    ##   7.37083   1090       1    0.679 0.010851        0.658        0.700
    ##   7.38250   1089       1    0.678 0.010859        0.657        0.700
    ##   7.39333   1086       1    0.678 0.010867        0.657        0.699
    ##   7.45333   1081       1    0.677 0.010875        0.656        0.699
    ##   7.50000   1076       1    0.676 0.010883        0.655        0.698
    ##   7.58500   1069       1    0.676 0.010891        0.655        0.697
    ##   7.64833   1065       1    0.675 0.010900        0.654        0.697
    ##   7.65917   1063       1    0.674 0.010908        0.653        0.696
    ##   7.68083   1060       1    0.674 0.010916        0.653        0.695
    ##   7.70250   1058       1    0.673 0.010924        0.652        0.695
    ##   7.71917   1057       1    0.672 0.010933        0.651        0.694
    ##   7.75750   1054       1    0.672 0.010941        0.651        0.694
    ##   7.85667   1050       1    0.671 0.010949        0.650        0.693
    ##   7.88417   1048       2    0.670 0.010966        0.649        0.692
    ##   7.92750   1044       1    0.669 0.010974        0.648        0.691
    ##   7.94667   1043       1    0.669 0.010982        0.647        0.690
    ##   7.98250   1039       1    0.668 0.010990        0.647        0.690
    ##   7.98500   1038       1    0.667 0.010999        0.646        0.689
    ##   8.00167   1036       1    0.667 0.011007        0.645        0.689
    ##   8.07583   1029       1    0.666 0.011015        0.645        0.688
    ##   8.08917   1027       1    0.665 0.011024        0.644        0.687
    ##   8.13333   1021       1    0.665 0.011032        0.643        0.687
    ##   8.14417   1019       1    0.664 0.011040        0.643        0.686
    ##   8.14667   1018       1    0.663 0.011049        0.642        0.685
    ##   8.17417   1013       1    0.663 0.011057        0.641        0.685
    ##   8.24000   1007       1    0.662 0.011066        0.641        0.684
    ##   8.27583   1006       1    0.661 0.011075        0.640        0.684
    ##   8.38833    994       3    0.659 0.011101        0.638        0.682
    ##   8.39917    986       1    0.659 0.011110        0.637        0.681
    ##   8.42083    985       1    0.658 0.011119        0.637        0.680
    ##   8.42917    984       2    0.657 0.011136        0.635        0.679
    ##   8.46750    978       1    0.656 0.011145        0.635        0.678
    ##   8.47833    977       1    0.655 0.011154        0.634        0.678
    ##   8.50917    975       1    0.655 0.011163        0.633        0.677
    ##   8.55500    968       2    0.653 0.011180        0.632        0.676
    ##   8.56333    964       1    0.653 0.011189        0.631        0.675
    ##   8.57417    963       1    0.652 0.011198        0.630        0.674
    ##   8.59083    960       1    0.651 0.011207        0.630        0.674
    ##   8.71167    953       1    0.651 0.011216        0.629        0.673
    ##   8.75000    950       1    0.650 0.011225        0.628        0.672
    ##   8.78250    949       1    0.649 0.011234        0.628        0.672
    ##   8.81000    946       1    0.649 0.011243        0.627        0.671
    ##   8.81583    945       1    0.648 0.011253        0.626        0.670
    ##   8.83250    943       1    0.647 0.011262        0.626        0.670
    ##   8.90083    937       1    0.647 0.011271        0.625        0.669
    ##   8.91167    936       1    0.646 0.011280        0.624        0.668
    ##   8.96417    930       2    0.645 0.011298        0.623        0.667
    ##   9.05167    922       1    0.644 0.011308        0.622        0.666
    ##   9.05417    921       1    0.643 0.011317        0.621        0.666
    ##   9.11167    915       1    0.642 0.011326        0.621        0.665
    ##   9.17250    906       1    0.642 0.011336        0.620        0.664
    ##   9.24917    896       1    0.641 0.011346        0.619        0.664
    ##   9.25750    895       1    0.640 0.011356        0.618        0.663
    ##   9.32833    887       1    0.640 0.011366        0.618        0.662
    ##   9.36417    883       1    0.639 0.011376        0.617        0.662
    ##   9.41333    881       1    0.638 0.011386        0.616        0.661
    ##   9.57000    866       1    0.637 0.011397        0.615        0.660
    ##   9.58583    862       1    0.637 0.011408        0.615        0.659
    ##   9.60500    860       1    0.636 0.011418        0.614        0.659
    ##   9.63833    857       1    0.635 0.011429        0.613        0.658
    ##   9.64667    856       1    0.634 0.011440        0.612        0.657
    ##   9.68500    851       1    0.634 0.011451        0.612        0.656
    ##   9.69833    849       1    0.633 0.011462        0.611        0.656
    ##   9.75333    843       1    0.632 0.011472        0.610        0.655
    ##   9.80000    841       1    0.631 0.011483        0.609        0.654
    ##   9.81083    840       1    0.631 0.011494        0.609        0.654
    ##   9.82750    836       2    0.629 0.011516        0.607        0.652
    ##   9.89833    832       1    0.628 0.011527        0.606        0.651
    ##   9.91500    830       1    0.628 0.011538        0.605        0.651
    ##   9.92583    829       1    0.627 0.011549        0.605        0.650
    ##   9.98667    828       1    0.626 0.011560        0.604        0.649
    ##  10.03250    823       1    0.625 0.011571        0.603        0.648
    ##  10.04417    822       1    0.625 0.011582        0.602        0.648
    ##  10.07417    815       1    0.624 0.011593        0.602        0.647
    ##  10.09083    813       1    0.623 0.011604        0.601        0.646
    ##  10.09833    809       1    0.622 0.011615        0.600        0.645
    ##  10.12083    805       1    0.622 0.011626        0.599        0.645
    ##  10.12583    804       1    0.621 0.011638        0.598        0.644
    ##  10.19500    796       1    0.620 0.011649        0.598        0.643
    ##  10.27667    787       1    0.619 0.011661        0.597        0.642
    ##  10.28250    786       1    0.618 0.011673        0.596        0.642
    ##  10.30667    784       2    0.617 0.011696        0.594        0.640
    ##  10.31250    782       1    0.616 0.011708        0.593        0.639
    ##  10.32333    781       1    0.615 0.011719        0.593        0.639
    ##  10.32583    780       1    0.614 0.011731        0.592        0.638
    ##  10.32917    779       1    0.614 0.011742        0.591        0.637
    ##  10.34250    776       1    0.613 0.011754        0.590        0.636
    ##  10.43000    770       1    0.612 0.011765        0.589        0.636
    ##  10.48833    767       1    0.611 0.011777        0.589        0.635
    ##  10.50167    765       1    0.610 0.011789        0.588        0.634
    ##  10.52667    762       1    0.610 0.011800        0.587        0.633
    ##  10.55333    759       1    0.609 0.011812        0.586        0.632
    ##  10.58083    754       1    0.608 0.011824        0.585        0.632
    ##  10.62250    752       1    0.607 0.011836        0.584        0.631
    ##  10.65750    749       1    0.606 0.011848        0.584        0.630
    ##  10.76167    742       1    0.606 0.011860        0.583        0.629
    ##  10.78167    738       1    0.605 0.011872        0.582        0.629
    ##  10.81667    732       1    0.604 0.011885        0.581        0.628
    ##  10.82250    731       1    0.603 0.011897        0.580        0.627
    ##  10.85250    727       1    0.602 0.011910        0.579        0.626
    ##  10.90167    723       1    0.601 0.011922        0.579        0.625
    ##  10.92917    720       1    0.601 0.011935        0.578        0.624
    ##  10.97583    719       1    0.600 0.011948        0.577        0.624
    ##  10.99000    718       1    0.599 0.011960        0.576        0.623
    ##  11.24167    703       1    0.598 0.011973        0.575        0.622
    ##  11.31833    700       1    0.597 0.011987        0.574        0.621
    ##  11.33250    698       1    0.596 0.012000        0.573        0.620
    ##  11.38167    691       1    0.596 0.012014        0.572        0.620
    ##  11.48333    683       1    0.595 0.012028        0.572        0.619
    ##  11.62583    668       1    0.594 0.012043        0.571        0.618
    ##  11.63667    667       1    0.593 0.012057        0.570        0.617
    ##  11.65333    665       1    0.592 0.012072        0.569        0.616
    ##  11.65833    663       1    0.591 0.012087        0.568        0.615
    ##  11.67750    662       1    0.590 0.012102        0.567        0.614
    ##  11.68000    661       1    0.589 0.012116        0.566        0.614
    ##  11.77333    654       1    0.588 0.012131        0.565        0.613
    ##  11.83417    650       1    0.588 0.012146        0.564        0.612
    ##  11.91333    642       1    0.587 0.012162        0.563        0.611
    ##  11.97333    637       1    0.586 0.012178        0.562        0.610
    ##  12.24250    618       2    0.584 0.012212        0.560        0.608
    ##  12.24750    616       1    0.583 0.012229        0.559        0.607
    ##  12.31917    609       1    0.582 0.012246        0.558        0.606
    ##  12.38500    602       1    0.581 0.012264        0.557        0.605
    ##  12.43417    596       1    0.580 0.012282        0.556        0.605
    ##  12.60167    584       1    0.579 0.012301        0.555        0.604
    ##  12.60667    583       1    0.578 0.012320        0.554        0.603
    ##  12.86750    569       1    0.577 0.012340        0.553        0.602
    ##  13.05667    558       1    0.576 0.012361        0.552        0.601
    ##  13.17167    552       1    0.575 0.012383        0.551        0.600
    ##  13.27833    546       1    0.574 0.012405        0.550        0.599
    ##  13.31417    544       1    0.573 0.012426        0.549        0.598
    ##  13.35250    542       1    0.572 0.012448        0.548        0.597
    ##  13.43500    537       1    0.571 0.012471        0.547        0.596
    ##  13.46750    531       1    0.570 0.012493        0.546        0.595
    ##  13.49750    529       1    0.568 0.012516        0.544        0.594
    ##  13.56333    522       1    0.567 0.012539        0.543        0.593
    ##  13.56667    520       1    0.566 0.012563        0.542        0.591
    ##  13.63750    513       1    0.565 0.012587        0.541        0.590
    ##  13.75583    509       1    0.564 0.012611        0.540        0.589
    ##  13.83500    505       1    0.563 0.012635        0.539        0.588
    ##  13.83750    504       1    0.562 0.012659        0.538        0.587
    ##  13.89833    499       1    0.561 0.012684        0.536        0.586
    ##  13.91750    498       1    0.560 0.012708        0.535        0.585
    ##  13.98000    494       1    0.558 0.012733        0.534        0.584
    ##  14.13417    485       1    0.557 0.012759        0.533        0.583
    ##  14.18583    483       1    0.556 0.012784        0.532        0.582
    ##  14.21917    481       1    0.555 0.012810        0.530        0.581
    ##  14.22417    479       1    0.554 0.012836        0.529        0.580
    ##  14.30333    475       1    0.553 0.012861        0.528        0.578
    ##  14.32333    473       1    0.552 0.012887        0.527        0.577
    ##  14.35833    469       1    0.550 0.012913        0.526        0.576
    ##  14.50417    456       1    0.549 0.012941        0.524        0.575
    ##  14.53667    451       1    0.548 0.012970        0.523        0.574
    ##  14.58583    447       1    0.547 0.012998        0.522        0.573
    ##  14.60250    445       1    0.545 0.013027        0.521        0.572
    ##  14.86333    432       1    0.544 0.013058        0.519        0.570
    ##  14.90667    429       1    0.543 0.013089        0.518        0.569
    ##  14.99417    424       1    0.542 0.013121        0.517        0.568
    ##  15.20250    406       1    0.540 0.013156        0.515        0.567
    ##  15.23000    403       1    0.539 0.013191        0.514        0.565
    ##  15.23833    402       1    0.538 0.013227        0.512        0.564
    ##  15.24667    400       1    0.536 0.013262        0.511        0.563
    ##  15.26333    399       1    0.535 0.013296        0.510        0.562
    ##  15.34000    392       1    0.534 0.013332        0.508        0.560
    ##  15.36167    388       1    0.532 0.013369        0.507        0.559
    ##  15.62250    366       1    0.531 0.013411        0.505        0.558
    ##  15.75667    358       1    0.529 0.013455        0.504        0.556
    ##  16.02500    331       1    0.528 0.013509        0.502        0.555
    ##  16.19000    320       1    0.526 0.013567        0.500        0.553
    ##  16.26917    315       1    0.524 0.013627        0.498        0.552
    ##  16.36500    309       1    0.523 0.013688        0.497        0.550
    ##  16.59833    289       1    0.521 0.013759        0.495        0.549
    ##  16.79250    280       1    0.519 0.013835        0.493        0.547
    ##  16.98167    273       1    0.517 0.013915        0.491        0.545
    ##  16.98750    272       1    0.515 0.013993        0.488        0.543
    ##  17.18500    263       1    0.513 0.014076        0.486        0.542
    ##  17.36333    258       1    0.511 0.014161        0.484        0.540
    ##  17.53250    245       1    0.509 0.014256        0.482        0.538
    ##  17.76583    236       1    0.507 0.014358        0.480        0.536
    ##  17.98250    230       1    0.505 0.014464        0.477        0.534
    ##  18.40750    209       1    0.502 0.014595        0.475        0.532
    ##  18.49750    202       1    0.500 0.014733        0.472        0.530
    ##  18.76917    188       1    0.497 0.014893        0.469        0.527
    ##  18.85417    182       1    0.494 0.015060        0.466        0.525
    ##  20.07917    131       1    0.491 0.015410        0.461        0.522
    ##  20.74583    111       1    0.486 0.015893        0.456        0.518
    ##  21.12417     92       1    0.481 0.016576        0.450        0.515
    ##  22.77417     33       1    0.466 0.021550        0.426        0.511
    ##  23.49500     22       1    0.445 0.029192        0.392        0.506
    ##  24.24083     15       1    0.416 0.039556        0.345        0.501
    ##  24.72833     10       1    0.374 0.053118        0.283        0.494
    ##  24.90667      7       1    0.321 0.067229        0.213        0.484

``` r
km_curve <- ggsurvfit(s1, linewidth = 1) +
  labs(x = "Years", y = "Relapse-Free Probability") +
  add_confidence_interval() +
  add_risktable() +
  scale_ggsurvfit()

km_curve
```

![](Survival_Analysis_files/figure-gfm/km-curve-1.png)<!-- -->

``` r
summary(s1, times = c(1, 5, 10, 15))$surv
```

    ## [1] 0.9546327 0.7418440 0.6261042 0.5416456

``` r
km_curve +
  geom_vline(xintercept = 10, linetype = "dashed", colour = "blue", size = 1) +
  geom_hline(
    yintercept = summary(s1, times = 10)$surv,
    linetype = "dashed",
    colour = "blue",
    size = 1
  )
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](Survival_Analysis_files/figure-gfm/km-prob-1.png)<!-- -->

``` r
s1
```

    ## Call: survfit(formula = surv_obj ~ 1, data = df)
    ## 
    ##         n events median 0.95LCL 0.95UCL
    ## [1,] 1979    803   18.5    16.3    24.7

## Log-Rank Tests

``` r
table(df$Chemotherapy)
```

    ## 
    ##   No  Yes 
    ## 1567  412

``` r
s2 <- survfit(surv_obj ~ Chemotherapy, data = df)
ggsurvplot(
  s2,
  data = df,
  size = 1,
  palette = c("#D3F527", "#27D3F5"),
  censor.shape = "|",
  censor.size = 4,
  conf.int = TRUE,
  pval = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  legend.labs = list("No" = "No chemo", "Yes" = "Chemo"),
  risk.table.height = 0.25,
  ggtheme = theme_classic()
)
```

![](Survival_Analysis_files/figure-gfm/logrank-1.png)<!-- -->

``` r
logrank_chemo <- survdiff(Surv(years_to_relapse, relapse_event) ~ Chemotherapy, data = df)
logrank_chemo
```

    ## Call:
    ## survdiff(formula = Surv(years_to_relapse, relapse_event) ~ Chemotherapy, 
    ##     data = df)
    ## 
    ##                     N Observed Expected (O-E)^2/E (O-E)^2/V
    ## Chemotherapy=No  1567      581      664      10.4      60.2
    ## Chemotherapy=Yes  412      222      139      49.6      60.2
    ## 
    ##  Chisq= 60.2  on 1 degrees of freedom, p= 0.000000000000009

``` r
logrank_hor <- survdiff(Surv(years_to_relapse, relapse_event) ~ Hormone.Therapy, data = df)
logrank_hor
```

    ## Call:
    ## survdiff(formula = Surv(years_to_relapse, relapse_event) ~ Hormone.Therapy, 
    ##     data = df)
    ## 
    ##                        N Observed Expected (O-E)^2/E (O-E)^2/V
    ## Hormone.Therapy=No   763      318      313    0.0753     0.125
    ## Hormone.Therapy=Yes 1216      485      490    0.0481     0.125
    ## 
    ##  Chisq= 0.1  on 1 degrees of freedom, p= 0.7

## Cox Proportional Hazards

``` r
cox_res <- coxph(
  Surv(years_to_relapse, relapse_event) ~
    Age.at.Diagnosis +
    Chemotherapy +
    Hormone.Therapy +
    Radio.Therapy +
    Tumor.Size +
    Tumor.Stage,
  data = df
)

cox_res
```

    ## Call:
    ## coxph(formula = Surv(years_to_relapse, relapse_event) ~ Age.at.Diagnosis + 
    ##     Chemotherapy + Hormone.Therapy + Radio.Therapy + Tumor.Size + 
    ##     Tumor.Stage, data = df)
    ## 
    ##                         coef exp(coef)  se(coef)      z              p
    ## Age.at.Diagnosis   -0.002212  0.997790  0.003858 -0.573       0.566363
    ## ChemotherapyYes     0.222573  1.249287  0.116789  1.906       0.056679
    ## Hormone.TherapyYes -0.237410  0.788668  0.089590 -2.650       0.008050
    ## Radio.TherapyYes   -0.148391  0.862094  0.090357 -1.642       0.100533
    ## Tumor.Size          0.009426  1.009471  0.002654  3.552       0.000383
    ## Tumor.Stage         0.511184  1.667265  0.081126  6.301 0.000000000296
    ## 
    ## Likelihood ratio test=120  on 6 df, p=< 0.00000000000000022
    ## n= 1458, number of events= 604 
    ##    (521 observations deleted due to missingness)

``` r
summary(cox_res)
```

    ## Call:
    ## coxph(formula = Surv(years_to_relapse, relapse_event) ~ Age.at.Diagnosis + 
    ##     Chemotherapy + Hormone.Therapy + Radio.Therapy + Tumor.Size + 
    ##     Tumor.Stage, data = df)
    ## 
    ##   n= 1458, number of events= 604 
    ##    (521 observations deleted due to missingness)
    ## 
    ##                         coef exp(coef)  se(coef)      z       Pr(>|z|)    
    ## Age.at.Diagnosis   -0.002212  0.997790  0.003858 -0.573       0.566363    
    ## ChemotherapyYes     0.222573  1.249287  0.116789  1.906       0.056679 .  
    ## Hormone.TherapyYes -0.237410  0.788668  0.089590 -2.650       0.008050 ** 
    ## Radio.TherapyYes   -0.148391  0.862094  0.090357 -1.642       0.100533    
    ## Tumor.Size          0.009426  1.009471  0.002654  3.552       0.000383 ***
    ## Tumor.Stage         0.511184  1.667265  0.081126  6.301 0.000000000296 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ##                    exp(coef) exp(-coef) lower .95 upper .95
    ## Age.at.Diagnosis      0.9978     1.0022    0.9903    1.0054
    ## ChemotherapyYes       1.2493     0.8005    0.9937    1.5706
    ## Hormone.TherapyYes    0.7887     1.2680    0.6617    0.9401
    ## Radio.TherapyYes      0.8621     1.1600    0.7222    1.0291
    ## Tumor.Size            1.0095     0.9906    1.0042    1.0147
    ## Tumor.Stage           1.6673     0.5998    1.4222    1.9546
    ## 
    ## Concordance= 0.637  (se = 0.012 )
    ## Likelihood ratio test= 120  on 6 df,   p=<0.0000000000000002
    ## Wald test            = 133.7  on 6 df,   p=<0.0000000000000002
    ## Score (logrank) test = 135.9  on 6 df,   p=<0.0000000000000002

``` r
test <- survival::cox.zph(cox_res)
test
```

    ##                   chisq df              p
    ## Age.at.Diagnosis  7.314  1        0.00684
    ## Chemotherapy     13.676  1        0.00022
    ## Hormone.Therapy  37.770  1 0.000000000796
    ## Radio.Therapy     0.379  1        0.53802
    ## Tumor.Size        2.062  1        0.15099
    ## Tumor.Stage       7.583  1        0.00589
    ## GLOBAL           58.880  6 0.000000000076

``` r
survminer::ggcoxzph(test, point.size = 0.1)
```

    ## Warning in regularize.values(x, y, ties, missing(ties), na.rm = na.rm):
    ## collapsing to unique 'x' values

![](Survival_Analysis_files/figure-gfm/cox-assumptions-1.png)<!-- -->

``` r
ggforest(cox_res, data = df)
```

![](Survival_Analysis_files/figure-gfm/cox-visualize-1.png)<!-- -->

## Session Info

``` r
sessionInfo()
```

    ## R version 4.5.1 (2025-06-13)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS Sequoia 15.6.1
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US/en_US/en_US/C/en_US/en_US
    ## 
    ## time zone: America/Los_Angeles
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] survminer_0.5.1 ggpubr_0.6.2    ggsurvfit_1.2.0 survival_3.8-3 
    ##  [5] lubridate_1.9.4 forcats_1.0.1   stringr_1.5.1   dplyr_1.1.4    
    ##  [9] purrr_1.1.0     readr_2.1.5     tidyr_1.3.1     tibble_3.3.0   
    ## [13] ggplot2_4.0.0   tidyverse_2.0.0
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.6       xfun_0.55          rstatix_0.7.3      lattice_0.22-7    
    ##  [5] tzdb_0.5.0         vctrs_0.6.5        tools_4.5.1        generics_0.1.4    
    ##  [9] pkgconfig_2.0.3    Matrix_1.7-3       data.table_1.17.8  RColorBrewer_1.1-3
    ## [13] S7_0.2.0           lifecycle_1.0.4    compiler_4.5.1     farver_2.1.2      
    ## [17] carData_3.0-5      litedown_0.9       htmltools_0.5.8.1  yaml_2.3.10       
    ## [21] Formula_1.2-5      pillar_1.11.0      car_3.1-3          crayon_1.5.3      
    ## [25] abind_1.4-8        km.ci_0.5-6        commonmark_2.0.0   tidyselect_1.2.1  
    ## [29] digest_0.6.37      stringi_1.8.7      labeling_0.4.3     splines_4.5.1     
    ## [33] cowplot_1.2.0      fastmap_1.2.0      grid_4.5.1         cli_3.6.5         
    ## [37] magrittr_2.0.3     patchwork_1.3.2    broom_1.0.10       withr_3.0.2       
    ## [41] scales_1.4.0       backports_1.5.0    timechange_0.3.0   rmarkdown_2.30    
    ## [45] ggtext_0.1.2       gridExtra_2.3      ggsignif_0.6.4     zoo_1.8-14        
    ## [49] hms_1.1.3          evaluate_1.0.5     knitr_1.50         KMsurv_0.1-6      
    ## [53] markdown_2.0       survMisc_0.5.6     rlang_1.1.6        Rcpp_1.1.0        
    ## [57] gridtext_0.1.5     xtable_1.8-4       glue_1.8.0         xml2_1.4.1        
    ## [61] R6_2.6.1

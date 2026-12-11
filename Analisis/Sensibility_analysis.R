library(lavaan)
library(tidyverse)


# Ejecutar con la raíz del repositorio como directorio de trabajo
# (en RStudio: Session > Set Working Directory, o abrir el proyecto en la raíz).

# 1. Cargar base de datos ----
# Generada por fooof/processing.py
data <- read.csv("Analisis/df.csv")

# Carpeta de salida para las tablas
dir_tablas <- file.path("Analisis", "Tablas")
dir.create(dir_tablas, showWarnings = FALSE, recursive = TRUE)

# 2. Seleccionar variables ----

df <- na.omit(data[, c(
  "MAIA_Autorregulacion_DIRd",
  "Exponent__Global",
  "PSS_DIRt",
  "GHQ_DIRt",
  "Condicion",
  "Edad_x",
  "Sex",
  "años_estudio"
)])     

# 3. Modelo ----
modelo_cov <- '
  # Modelo del mediador
  PSS_DIRt ~ a1*MAIA_Autorregulacion_DIRd + a2*Exponent__Global +
             Condicion + Edad_x + Sex + años_estudio

  # Modelo del outcome
  GHQ_DIRt ~ b*PSS_DIRt + c1*MAIA_Autorregulacion_DIRd + c2*Exponent__Global +
             Condicion + Edad_x + Sex + años_estudio

  # Efectos indirectos
  ind_MAIA := a1*b
  ind_Exponent := a2*b

  # Efectos totales
  total_MAIA := c1 + (a1*b)
  total_Exponent := c2 + (a2*b)
'

set.seed(1234)

# fixed.x = TRUE: con fixed.x = FALSE ~6% de los remuestreos bootstrap no convergen
# en este modelo. Las estimaciones puntuales de los caminos son idénticas.
fit_cov <- sem(
  modelo_cov,
  data = df,
  se = "bootstrap",
  bootstrap = 5000,
  fixed.x = TRUE
)

res_cov <- parameterEstimates(
  fit_cov,
  standardized = TRUE,
  ci = TRUE,
  boot.ci.type = "bca.simple"
)

### SEGUNDA PARTE: GENERAR TABLA DE RESULTADOS----
library(flextable)
library(officer)
library(pagedown)

tabla_modelo_cov <- res_cov %>%
  filter(op %in% c("~", ":=")) %>%
  mutate(
    # Translate variable names for regression paths
    predictor_name = case_when(
      rhs == "MAIA_Autorregulacion_DIRd" ~ "MAIA Self-regulation",
      rhs == "Exponent__Global" ~ "1/f exponent",
      rhs == "PSS_DIRt" ~ "Perceived stress",
      rhs == "Condicion" ~ "Condition",
      rhs == "Edad_x" ~ "Age",
      rhs == "Sex" ~ "Sex",
      rhs == "años_estudio" ~ "Years of education",
      TRUE ~ rhs
    ),
    
    outcome_name = case_when(
      lhs == "PSS_DIRt" ~ "Perceived stress",
      lhs == "GHQ_DIRt" ~ "Psychological distress",
      TRUE ~ lhs
    ),
    
    # Label regression paths and defined effects
    Effect = case_when(
      op == "~" ~ paste(predictor_name, "→", outcome_name),
      
      label == "ind_MAIA" ~
        "Indirect effect: MAIA Self-regulation → PSS → GHQ-12",
      
      label == "ind_Exponent" ~
        "Indirect effect: 1/f exponent → PSS → GHQ-12",
      
      label == "total_MAIA" ~
        "Total effect: MAIA Self-regulation → GHQ-12",
      
      label == "total_Exponent" ~
        "Total effect: 1/f exponent → GHQ-12",
      
      TRUE ~ paste(lhs, op, rhs)
    ),
    
    B = est,
    SE = se,
    
    sig = case_when(
      is.na(pvalue) ~ "",
      pvalue < .001 ~ "***",
      pvalue < .01 ~ "**",
      pvalue < .05 ~ "*",
      TRUE ~ ""
    ),
    
    p = case_when(
      is.na(pvalue) ~ "",
      pvalue < .001 ~ "< .001***",
      TRUE ~ paste0(sprintf("%.3f", pvalue), sig)
    ),
    
    `95% BC CI` = case_when(
      is.na(ci.lower) | is.na(ci.upper) ~ "",
      TRUE ~ sprintf("[%.3f, %.3f]", ci.lower, ci.upper)
    ),
    
    beta = std.all
  ) %>%
  select(Effect, B, SE, z, p, `95% BC CI`, beta)

# 2. Create and format the flextable ----

ft_cov <- flextable(tabla_modelo_cov) %>%
  set_header_labels(
    Effect = "Effect",
    B = "B",
    SE = "SE",
    z = "z",
    p = "p",
    `95% BC CI` = "95% BC CI",
    beta = "β"
  ) %>%
  theme_booktabs() %>%
  colformat_double(
    j = c("B", "SE", "z", "beta"),
    digits = 3,
    decimal.mark = ".",
    big.mark = "",
    na_str = ""
  ) %>%
  add_footer_lines(
    values = c(
      paste(
        "Note. B = unstandardized coefficient;",
        "SE = bootstrap standard error;",
        "β = standardized coefficient."
      ),
      paste(
        "95% BC CI = bias-corrected bootstrap confidence interval",
        "for B, requested with 5,000 resamples (bca.simple)."
      ),
      paste(
        "p-values and significance symbols are based on",
        "normal-approximation z tests, not on the BC intervals."
      ),
      "* p < .05; ** p < .01; *** p < .001."
    )
  ) %>%
  align(align = "center", part = "all") %>%
  align(j = "Effect", align = "left", part = "all") %>%
  align(align = "left", part = "footer") %>%
  fontsize(size = 9, part = "all") %>%
  fontsize(size = 8, part = "footer") %>%
  bold(part = "header") %>%
  autofit() %>%
  set_table_properties(layout = "autofit", width = 1)

# 3. Export to Word ----

save_as_docx(
  ft_cov,
  path = file.path(
    dir_tablas,
    "tabla_modelo_mediacion_covariables.docx"
  )
)

# 4. Export to HTML ----

save_as_html(
  ft_cov,
  path = file.path(
    dir_tablas,
    "tabla_modelo_mediacion_covariables.html"
  )
)

# 5. Export to PDF ----
# Requires Google Chrome or Chromium.

pagedown::chrome_print(
  input = file.path(
    dir_tablas,
    "tabla_modelo_mediacion_covariables.html"
  ),
  output = file.path(
    dir_tablas,
    "tabla_modelo_mediacion_covariables.pdf"
  )
)

# Display the table
ft_cov

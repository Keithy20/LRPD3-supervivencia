
# =====================================================================
# LRPD 3: ANALISIS DE SUPERVIVENCIA Y REGRESION
# Asignatura: Sistematizacion y Metodos Estadisticos (UPSJB)
#
# Metodos:
# Kaplan-Meier | Log-Rank | Regresion de Cox
# Regresion logistica univariada y multivariada
#
# Base de datos:
# Base_datos_examen_supervivencia_laboratorio.csv
#
# Muestra esperada: 160 pacientes
# Software: R >= 4.2
# Paquetes: survival, survminer, ggplot2
# =====================================================================

# ---------------------------------------------------------------------
# 0. INSTALACION Y CARGA DE PAQUETES
# ---------------------------------------------------------------------

paquetes <- c("survival", "survminer", "ggplot2")

for (paquete in paquetes) {
  if (!requireNamespace(paquete, quietly = TRUE)) {
    install.packages(paquete)
  }
}

invisible(
  lapply(paquetes, library, character.only = TRUE)
)

# Crear carpeta para guardar los resultados
dir.create("resultados", showWarnings = FALSE)


# ---------------------------------------------------------------------
# 1. IMPORTACION Y EXPLORACION DE DATOS
# ---------------------------------------------------------------------

archivo <- "Base_datos_examen_supervivencia_laboratorio.csv"

if (!file.exists(archivo)) {
  stop(
    "No se encontro el archivo CSV. ",
    "Coloque la base de datos en la misma carpeta que este script."
  )
}

datos <- read.csv(
  archivo,
  fileEncoding = "UTF-8-BOM"
)

# Revisar estructura y resumen
str(datos)
summary(datos)

# Verificar las variables necesarias
variables <- c(
  "tiempo_dias",
  "evento",
  "edad_anos",
  "pct_ng_ml",
  "lactato_mmol_l",
  "leucocitos_10e9_l",
  "albumina_g_dl",
  "mdr"
)

faltantes_variables <- setdiff(variables, names(datos))

if (length(faltantes_variables) > 0) {
  stop(
    "Faltan estas variables en la base de datos: ",
    paste(faltantes_variables, collapse = ", ")
  )
}

# Verificar datos faltantes
faltantes <- colSums(is.na(datos))
print(faltantes)

if (any(faltantes > 0)) {
  stop(
    "Hay datos faltantes. Se debe revisar su tratamiento ",
    "antes de continuar con los modelos."
  )
}

# Tamaño de muestra y eventos
n <- nrow(datos)
n_eventos <- sum(datos$evento == 1)
n_censurados <- sum(datos$evento == 0)

cat("Numero de pacientes:", n, "\n")
cat("Eventos:", n_eventos, "\n")
cat("Censurados:", n_censurados, "\n")

cat(
  sprintf(
    "Porcentaje de eventos: %.1f%%\n",
    100 * n_eventos / n
  )
)

cat(
  sprintf(
    "Porcentaje de censurados: %.1f%%\n",
    100 * n_censurados / n
  )
)

# Verificar codificacion del evento
if (!all(datos$evento %in% c(0, 1))) {
  stop("La variable evento debe estar codificada como 0 y 1.")
}

# Revisar rango de seguimiento
print(range(datos$tiempo_dias))

if (any(datos$tiempo_dias < 0 | datos$tiempo_dias > 30)) {
  stop("Existen tiempos fuera del rango esperado de 0 a 30 dias.")
}

# Revisar censura al dia 30
print(
  table(
    evento = datos$evento,
    censura_en_30 = datos$tiempo_dias == 30
  )
)

# Verificar valores necesarios para las transformaciones
if (any(datos$pct_ng_ml <= 0)) {
  stop("La variable PCT debe tener valores mayores que cero.")
}

if (any(datos$leucocitos_10e9_l < 0)) {
  stop("Existen valores negativos en leucocitos.")
}

if (!all(datos$mdr %in% c(0, 1))) {
  stop("La variable MDR debe estar codificada como 0 y 1.")
}


# ---------------------------------------------------------------------
# 2. PREPARACION DE VARIABLES
# ---------------------------------------------------------------------

# Grupo de procalcitonina
datos$pct_grupo <- factor(
  ifelse(datos$pct_ng_ml >= 4, "PCT >= 4", "PCT < 4"),
  levels = c("PCT < 4", "PCT >= 4")
)

# Transformaciones solicitadas
datos$edad10 <- datos$edad_anos / 10

datos$log2pct <- log2(datos$pct_ng_ml)

datos$leu5 <- datos$leucocitos_10e9_l / 5

# Variable MDR como factor
datos$mdr_f <- factor(
  datos$mdr,
  levels = c(0, 1),
  labels = c("No", "Si")
)

# Revisar distribucion de grupos
print(table(datos$pct_grupo))
print(table(datos$mdr_f))


# ---------------------------------------------------------------------
# 3. ANALISIS DE SUPERVIVENCIA: KAPLAN-MEIER
# ---------------------------------------------------------------------

# Crear objeto de supervivencia
surv_obj <- Surv(
  time = datos$tiempo_dias,
  event = datos$evento
)

# Curva global
km_global <- survfit(
  surv_obj ~ 1,
  data = datos
)

# Curvas por grupo de PCT
km_grupo <- survfit(
  surv_obj ~ pct_grupo,
  data = datos
)

# Grafico global
p_global <- ggsurvplot(
  km_global,
  data = datos,
  conf.int = TRUE,
  risk.table = TRUE,
  break.time.by = 5,
  xlim = c(0, 30),
  xlab = "Dias desde el hemocultivo",
  ylab = "Probabilidad libre de evento",
  title = "Kaplan-Meier global",
  legend = "none",
  ggtheme = theme_bw()
)

# Grafico por grupo de PCT
p_grupo <- ggsurvplot(
  km_grupo,
  data = datos,
  conf.int = TRUE,
  risk.table = TRUE,
  pval = TRUE,
  pval.method = TRUE,
  break.time.by = 5,
  xlim = c(0, 30),
  legend.labs = c("PCT < 4 ng/mL", "PCT >= 4 ng/mL"),
  xlab = "Dias desde el hemocultivo",
  ylab = "Probabilidad libre de evento",
  title = "Kaplan-Meier por grupo de PCT",
  palette = c("#1f77b4", "#d62728"),
  ggtheme = theme_bw()
)

# Guardar graficos
png(
  "resultados/km_global.png",
  width = 2000,
  height = 1700,
  res = 250
)
print(p_global)
dev.off()

png(
  "resultados/km_por_pct.png",
  width = 2000,
  height = 1800,
  res = 250
)
print(p_grupo)
dev.off()

# Mostrar graficos
print(p_global)
print(p_grupo)

# Medianas e intervalos de confianza
print(km_global)
print(km_grupo)

# Supervivencia estimada a los 30 dias
print(summary(km_global, times = 30))
print(summary(km_grupo, times = 30))

# Nota:
# La supervivencia representa la probabilidad de permanecer
# libre del evento durante el periodo de seguimiento.


# ---------------------------------------------------------------------
# 4. PRUEBA DE LOG-RANK
# ---------------------------------------------------------------------

# Hipotesis:
# H0: Las curvas de supervivencia son iguales.
# H1: Las curvas de supervivencia son diferentes.

lr <- survdiff(
  surv_obj ~ pct_grupo,
  data = datos
)

print(lr)

chi2_lr <- lr$chisq
gl_lr <- length(lr$n) - 1

p_lr <- pchisq(
  chi2_lr,
  df = gl_lr,
  lower.tail = FALSE
)

cat(
  sprintf(
    "Log-rank: chi2 = %.3f, gl = %d, p = %.4f\n",
    chi2_lr,
    gl_lr,
    p_lr
  )
)

if (p_lr < 0.05) {
  cat("Se rechaza la hipotesis nula.\n")
} else {
  cat("No se rechaza la hipotesis nula.\n")
}


# ---------------------------------------------------------------------
# 5. REGRESION DE COX MULTIVARIADA
# ---------------------------------------------------------------------

# Modelo con seis predictores
cox_mv <- coxph(
  surv_obj ~ edad10 + log2pct + lactato_mmol_l +
    leu5 + albumina_g_dl + mdr_f,
  data = datos,
  ties = "efron"
)

# Resumen del modelo
print(summary(cox_mv))

# Nombres de las variables
etiquetas <- c(
  "Edad (por 10 anos)",
  "PCT (por duplicacion)",
  "Lactato (por 1 mmol/L)",
  "Leucocitos (por 5 unidades)",
  "Albumina (por 1 g/dL)",
  "MDR (Si vs No)"
)

# Extraer resultados
resumen_cox <- summary(cox_mv)

ci <- resumen_cox$conf.int

tabla_cox <- data.frame(
  Variable = etiquetas,
  HR = round(ci[, "exp(coef)"], 2),
  IC95_inf = round(ci[, "lower .95"], 2),
  IC95_sup = round(ci[, "upper .95"], 2),
  p = signif(
    resumen_cox$coefficients[, "Pr(>|z|)"],
    3
  )
)

print(tabla_cox)

write.csv(
  tabla_cox,
  "resultados/tabla_cox.csv",
  row.names = FALSE
)

# Indice de concordancia
cat(
  "Indice C de concordancia:",
  round(resumen_cox$concordance[1], 3),
  "\n"
)


# ---------------------------------------------------------------------
# 6. EVALUACION DEL SUPUESTO DE RIESGOS PROPORCIONALES
# ---------------------------------------------------------------------

zph <- cox.zph(cox_mv)

print(zph)

# Guardar graficos de Schoenfeld
png(
  "resultados/cox_zph.png",
  width = 2200,
  height = 1600,
  res = 200
)

par(mfrow = c(2, 3))
plot(zph)

dev.off()

# Interpretacion:
# Un valor p mayor que 0.05 no aporta evidencia suficiente
# para rechazar el supuesto de riesgos proporcionales.


# ---------------------------------------------------------------------
# 7. REGRESION LOGISTICA UNIVARIADA Y MULTIVARIADA
# ---------------------------------------------------------------------

# Predictores
predictores <- c(
  "edad10",
  "log2pct",
  "lactato_mmol_l",
  "leu5",
  "albumina_g_dl",
  "mdr_f"
)

# Funcion para obtener OR e intervalos de confianza
tabla_or <- function(modelo) {

  co <- summary(modelo)$coefficients

  co <- co[-1, , drop = FALSE]

  ic <- confint.default(modelo)

  ic <- ic[-1, , drop = FALSE]

  data.frame(
    OR = round(exp(co[, 1]), 2),
    IC95_inf = round(exp(ic[, 1]), 2),
    IC95_sup = round(exp(ic[, 2]), 2),
    p = signif(co[, 4], 3),
    row.names = NULL
  )
}


# 7.1 Modelos univariados

uni <- do.call(
  rbind,
  lapply(seq_along(predictores), function(i) {

    formula_uni <- as.formula(
      paste("evento ~", predictores[i])
    )

    modelo_uni <- glm(
      formula_uni,
      data = datos,
      family = binomial
    )

    cbind(
      Variable = etiquetas[i],
      tabla_or(modelo_uni)
    )
  })
)

print(uni)

write.csv(
  uni,
  "resultados/tabla_logistica_univariada.csv",
  row.names = FALSE
)


# 7.2 Modelo multivariado

log_mv <- glm(
  evento ~ edad10 + log2pct + lactato_mmol_l +
    leu5 + albumina_g_dl + mdr_f,
  data = datos,
  family = binomial
)

print(summary(log_mv))

multi <- cbind(
  Variable = etiquetas,
  tabla_or(log_mv)
)

print(multi)

write.csv(
  multi,
  "resultados/tabla_logistica_multivariada.csv",
  row.names = FALSE
)

# Interpretacion:
# OR > 1: mayores odds del evento.
# OR < 1: menores odds del evento.
# p < 0.05: evidencia estadistica de asociacion.


# ---------------------------------------------------------------------
# 8. GUARDAR INFORMACION DEL ANALISIS
# ---------------------------------------------------------------------

capture.output(
  sessionInfo(),
  file = "resultados/informacion_sesion.txt"
)

cat("\n========================================\n")
cat("ANALISIS FINALIZADO\n")
cat("Revise la carpeta resultados/\n")
cat("========================================\n")


# ============================================================
# DATASET BRCA
# ============================================================

######## EXTRACCIÓN DATOS #########
# Cargamos el dataset
brca = read.delim("C:/Users/karol/OneDrive/Documentos/Cuarto/TFG/CÓDIGO/brca_tcga_pan_can_atlas_2018_clinical_data.tsv",
                  sep = "\t", header = TRUE, stringsAsFactors = FALSE, na.strings = c("NA","","[Not Available]","[Unknown]"))

# Dimensiones y estructura
dim(brca)
names(brca)
str(brca)


######## MISSING #########
missing_pct = sort(colSums(is.na(brca))/nrow(brca)*100, decreasing = TRUE)
missing_pct

######## SELECCIÓN VARIABLES #########
# Nos quedamos con las variables que tienen sentido para nuestro estudio, pocos missings y relación
brca_sel = brca[, c(
  
  # VARIABLE RESPUESTA
  "Disease.Free..Months.",        # Tiempo en meses hasta recurrencia o 
                                  # fin de seguimiento
                                  # Continua, 13.2% missings
  
  "Disease.Free.Status",          # Indicador de evento
                                  # - 1: Recurred/Progressed = recurrencia (evento)
                                  # - 0: DiseaseFree = censurado (no se observó evento)
                                  # Binaria (aunque está en formato texto), 13.1% missings
  
  # COVARIABLE DEMOGRÁFICA
  "Diagnosis.Age",                # Edad al diagnóstico (años)
                                  # Continua, 0% missings
  
  # COVARIABLES CLÍNICAS Y PATOLÓGICAS
  "Neoplasm.Disease.Stage.American.Joint.Committee.on.Cancer.Code", # Estadio clínico (X, I, II, III, IV)
                                                                    # Categórica ordinal, 0.46% missings
  
  "Subtype",                      # Subtipo molecular (LumA, LumB, Her2, Basal, Normal)
                                  # Categórica, 9.5% missings
  
  "Tumor.Type",                   # Tipo histológico (Ductal, Lobular, Mixed...)
                                  # Categórica, 0% missings
  
  "Radiation.Therapy"             # Radioterapia recibida (Yes/No) 
                                  # Categórica, 9.3% missings
)]

# Renombramos la variable del estadio que tiene un nombre largo
colnames(brca_sel)[4] = "Stage"

# Vemos porcentaje missings
# Las variables tienen 13.2% como máximo de missings
round(colSums(is.na(brca_sel))/nrow(brca_sel)*100, 1)


# ============================================================
# TRATAMIENTO VARIABLES
# ============================================================

######## CAMBIOS CATEGORÍAS #########
# Comprobamos categorías 
table(brca_sel$Stage)
table(brca_sel$Subtype)
table(brca_sel$Tumor.Type)
table(brca_sel$Radiation.Therapy)

# Agrupamos los estadios para simplificar el modelo (quitamos letras A,B,C)
# Eliminamos el estadio STAGE X (estadios desconocido, no aporta info, hay pocos casos)
brca_sel$Stage = gsub("STAGE IIIA|STAGE IIIB|STAGE IIIC", "STAGE III", brca_sel$Stage)
brca_sel$Stage = gsub("STAGE IIA|STAGE IIB", "STAGE II", brca_sel$Stage)
brca_sel$Stage = gsub("STAGE IA|STAGE IB", "STAGE I", brca_sel$Stage)
brca_sel = brca_sel[!brca_sel$Stage %in% c("STAGE X"), ]
table(brca_sel$Stage)

# En Tumor.Type agrupamos las categorías con pocos casos
categ = c("Infiltrating Ductal Carcinoma", "Infiltrating Lobular Carcinoma")
brca_sel$Tumor.Type[!brca_sel$Tumor.Type %in% categ] = "Other"
table(brca_sel$Tumor.Type)

# Convertimos a factor las variables correspondientes (categóricas)
brca_sel$Stage = as.factor(brca_sel$Stage)
brca_sel$Subtype = as.factor(brca_sel$Subtype)
brca_sel$Tumor.Type = as.factor(brca_sel$Tumor.Type)
brca_sel$Radiation.Therapy = as.factor(brca_sel$Radiation.Therapy)


########  ELIMINACIÓN NAS #########
# Eliminamos pacientes con valores perdidos por tres razones:
# - Hay cómo máximo 12.7% missings (no es tanto)
# - La imputación de variables clínico-patológicas categóricas introduce mucho sesgo
# - El objetivo es el estudio de los modelos GAMLSS los cuales son muy sensibles al sesgo y nos podría alterar la estructura 
round(colSums(is.na(brca_sel))/nrow(brca_sel)*100, 1)
brca_clean = na.omit(brca_sel)

# Dimensiones
dim(brca_clean)

# Comprobamos categorías 
table(brca_clean$Stage)
table(brca_clean$Subtype)
table(brca_clean$Tumor.Type)
table(brca_clean$Radiation.Therapy)

# Eliminamos STAGE IV pues tenemos 0 casos
brca_clean$Stage = droplevels(brca_clean$Stage)
table(brca_clean$Stage)

# Resumen 
summary(brca_clean)


# ============================================================
# PREPARACIÓN ANÁLISIS DE SUPERVIVENCIA
# ============================================================

# Creamos la variable de evento binaria
# - 1: recurrencia (evento observado)
# - 0: censurado (no se observó evento durante el seguimiento)
# Hacemos esto porque Disase.Free.Status es una variable de texto
brca_clean$event = ifelse(brca_clean$Disease.Free.Status == "1:Recurred/Progressed", 1, 0)

# Comprobamos
table(brca_clean$event)

# Estadísticos 
summary(brca_clean$Disease.Free..Months.)
summary(brca_clean)
dim(brca_clean)

# Paquetes
# install.packages("mpr")
library(mpr)
library(survival)


######## EXPLORACIÓN GRÁFICA #########
# Curva de Kaplan-Meier global
# La curva desciende gradualmente hasta los 130 meses y luego se estabiliza
# Esto indica que las recurrencias ocurren en los primeros años
# Las bandas de confianza se ensanchan a partir de los 150 meses
# Esto refleja que hay pocos pacientes en seguimiento tan largo y por tanto más incertidumbre
km_fit = survfit(Surv(Disease.Free..Months., event)~1, data = brca_clean)
plot(km_fit,
     main = "Kaplan-Meier global",
     xlab = "Tiempo (meses)",
     ylab = "Probabilidad supervivencia libre de enfermedad",
     col = "#E67E22",
     lwd = 2,
     conf.int = TRUE)

# Stage
# Curva azul (STAGE I): supervivencia más alta, por encima del 80% todo el tiempo
# Curva roja (STAGE II): desciende de forma más pronunciada
# Curva verde (STAGE III): supervivencia peor, cae hasta el 50% antes de los 100 meses, efecto no proporcional con el tiempo (cae más rápido)
# La diferencia entre las tres indica que el estadio tiene gran efecto sobre el tiempo de recurrencia
km_stage = survfit(Surv(Disease.Free..Months., event)~Stage, data = brca_clean)
plot(km_stage,
     main = "Kaplan-Meier por estadio clínico",
     xlab = "Tiempo (meses)",
     ylab = "Probabilidad supervivencia libre de enfermedad",
     col = c("#2A6496", "#E67E22", "#27AE60"),
     lwd = 2, 
     conf.int = FALSE)
legend("bottomright", 
       legend = c("Estadio I", "Estadio II", "Estadio III"),
       col = c("#2A6496", "#E67E22", "#27AE60"),
       lwd = 2)

# Subtype
# Las curvas están entrelazadas, por lo que tiene menos efecto sobre la supervivencia
# BRCA_Normal tiene muy pocos casos (26) por lo que su curva es poco fiable
km_subtype = survfit(Surv(Disease.Free..Months., event)~Subtype, data = brca_clean)
plot(km_subtype,
     main = "Kaplan-Meier por subtipo molecular",
     xlab = "Tiempo (meses)",
     ylab = "Probabilidad supervivencia libre de enfermedad",
     col = c("#2A6496", "#E67E22", "#27AE60","#d69e2e", "#6b46c1"),
     lwd = 2, 
     conf.int=FALSE)
legend("bottomright", 
       legend = c("Basal", "Her2", "Luminal A", "Luminal B", "Normal"),
       col = c("#2A6496", "#E67E22", "#27AE60","#d69e2e", "#6b46c1"),
       lwd = 2, 
       cex = 0.8)

# Tumor.Type
# Other cae hasta el 60% antes de los 100 meses (tiene sentido hemos unificado en esta variable varias)
# Infiltrating Lobular Carcinoma se mantiene por encima del 80%
# Infiltrating Ductal Carcinoma tiene una supervivencia intermedia
# Las curvas están claramente separadas, lo que justifica incluir esta variable
km_tumor = survfit(Surv(Disease.Free..Months., event)~Tumor.Type, data = brca_clean)
plot(km_tumor,
     main = "Kaplan-Meier por tipo de tumor",
     xlab = "Tiempo (meses)",
     ylab = "Probabilidad supervivencia libre de enfermedad",
     col = c("#2A6496", "#E67E22", "#27AE60"),
     lwd = 2,
     conf.int = FALSE)
legend("bottomright", 
       legend = c("Carcinoma ductal invasivo", "Carcinoma lobular invasivo", "Otros"),
       col = c("#2A6496", "#E67E22", "#27AE60"),
       lwd = 2, 
       cex = 0.8)

# Radiation.Therapy
# Las curvas de los grupos con y sin radioterapia son prácticamente indistinguibles
# Esto sugiere que la radioterapia no tiene un efecto claro sobre el tiempo hasta la recurrencia 
km_radio = survfit(Surv(Disease.Free..Months., event)~Radiation.Therapy, data = brca_clean)
plot(km_radio,
     main = "Kaplan-Meier por radioterapia",
     xlab = "Tiempo (meses)",
     ylab = "Probabilidad supervivencia libre de enfermedad",
     col = c("#E67E22", "#2A6496"),
     lwd = 2, 
     conf.int=FALSE)
legend("bottomright", 
       legend = c("No", "Si"),
       col = c("#E67E22", "#2A6496"), 
       lwd = 2)


# ============================================================
# MODELADO
# ============================================================

# Recordatorio: en Weibull 
# - Coeficiente negativo -> menor riesgo -> mayor supervivencia
# - Coeficiente positivo -> mayor riesgo -> peor supervivencia

######## MODELO WEIBULL PH  #########
# Primera componente (escala): covariables
# Segunda componente (forma): constante (por eso 1)
fit_ph = mpr(Surv(Disease.Free..Months., event) ~ 
               list(~ Diagnosis.Age + Stage + Subtype + Tumor.Type + Radiation.Therapy,~ 1),
             data = brca_clean,
             family = "Weibull")

# Resumen del modelo
# Las variables significativas son:
# - StageSTAGE III (β=1.659, p<0.001): pacientes estadio III mayor riesgo de recurrencia las pacientes en estadio III tienen un mayor riesgo de recurrencia en compración con etsadio I (consistente con lo visto en la gráfica)
# - Radiation.TherapyYes (β=-0.552, p=0.040):  pacientes con radioterapia tienen menor riesgo de recurrencia
# - SubtypeBRCA_LumA (β=-0.615, p=0.058): subtipo LumA tiene tendencia a mejor supervivencia respecto a Basal (consistente con la literatura clínica)
summary(fit_ph)

# Resultados
log_vero_ph = fit_ph$model$loglike
AIC_ph = fit_ph$model$aic
BIC_ph = fit_ph$model$bic
num_params_ph = fit_ph$model$npar

log_vero_ph
AIC_ph
BIC_ph
num_params_ph # 11 coeficientes en escala + 1 intercepto en forma (constante)


######## MODELO WEIBULL MPR #########
# IMPORTANTE
# Al añadir la componente de forma, los errores de los coeficientes aumentan
# Esto se debe a lo que menciona el artículo: existe correlación entre ambos estimadores de la misma covariable,
# lo que aumenta la incertidumbre individual de cada componente
# Por eso mejor mirar columna Overall (te dice si la covariable aporta al modelo, ya sea por escala o forma)

# Primera componente (escala): covariables
# Segunda componente (forma): covariables
fit_mpr = mpr(Surv(Disease.Free..Months., event) ~
                list(~ Diagnosis.Age + Stage + Subtype + Tumor.Type + Radiation.Therapy,
                     ~ Diagnosis.Age + Stage + Subtype + Tumor.Type + Radiation.Therapy),
              data = brca_clean,
              family = "Weibull")

# Resumen del modelo
# Las variables significativas son:
# - StageSTAGE III (p=0.0003): única variable significativa
# - Radiation.TherapyYes (p=0.087): en ph era significatica pero en mpr pierde significancia al repartir el efecto
# - Tumor.TypeInfiltrating Lobular Carcinoma (p=0.166): no significante en conjunto, pero su coeficiente en a tiene valor  α=0.486 con p=0.069 por lo que puede tener efecto sobre la forma
summary(fit_mpr)

# Resultados
log_vero_mpr = fit_mpr$model$loglike
AIC_mpr = fit_mpr$model$aic
BIC_mpr = fit_mpr$model$bic
num_params_mpr = fit_mpr$model$npar

log_vero_mpr
AIC_mpr
BIC_mpr
num_params_mpr


######## TEST RAZÓN VEROSIMILITUD #########
# El test de razón de verosimilitud (ni la comparacion entre loglike, AIC, BIC) no muestra mejora del MPR al PH
# Esto se debe a que está sobreparametrizado, pues los parámetros están correlacionados
# Esto se debe a que el MPR tiene el doble de parámetros que PH
# Por eso, se va a realizar un análisis univariante por componentes para identificar
# qué variables específicas afectan a la escala, forma o ambas, para construir un modelo mejor
lrt = 2*(log_vero_mpr - log_vero_ph)
df  = num_params_mpr - num_params_ph
pval = pchisq(lrt, df = df, lower.tail = FALSE)

# Indica cantidad de info extra que el modelo complejo ha logrado capturar respecto al simple
# Nos da un valor bastante bajo, debería ser más alto para indicar más ganancia
lrt

# Grados de libertad
df

# Pvalor alto, indicándonos que no es significativo
pval


######## COMPARACIÓN UNIVARIANTE #########
# Función general: calcula modelo nulo, solo con beta, solo con alfa y con ambas
# ΔAIC = AIC_nulo - AIC_modelo
# Un valor positivo indica que el modelo es mejor que el nulo
model =  function(nombre_var, data) {
  
  form_beta  = paste("list(~", nombre_var, ", ~ 1)")
  form_alpha = paste("list(~ 1, ~", nombre_var, ")")
  form_ambas = paste("list(~", nombre_var, ", ~", nombre_var, ")")
  
  f_nulo = mpr(Surv(Disease.Free..Months., event) ~ list(~ 1, ~ 1),
               data = data, family = "Weibull")
  
  f_beta = mpr(as.formula(paste("Surv(Disease.Free..Months., event) ~", form_beta)),
               data = data, family = "Weibull")
  
  f_alpha = mpr(as.formula(paste("Surv(Disease.Free..Months., event) ~", form_alpha)),
                data = data, family = "Weibull")
  
  f_ambas = mpr(as.formula(paste("Surv(Disease.Free..Months., event) ~", form_ambas)),
                data = data, family = "Weibull")
  
  cat("=== Variable:", nombre_var, "===\n")
  cat("AIC nulo: ", round(f_nulo$model$aic, 2), "\n")
  
  cat("AIC solo β:", round(f_beta$model$aic, 2),  
      "| ΔAIC:", round(f_nulo$model$aic - f_beta$model$aic, 2), "\n")
  
  cat("AIC solo α:", round(f_alpha$model$aic, 2), 
      "| ΔAIC:", round(f_nulo$model$aic - f_alpha$model$aic, 2), "\n")
  
  cat("AIC ambas: ", round(f_ambas$model$aic, 2),  
      "| ΔAIC:", round(f_nulo$model$aic - f_ambas$model$aic, 2), "\n")
  cat("\n")
}

# Aplicamos a cada covariable
# Modelo es un poco mejor que el nulo en todas las variables
# En especial, alfa
model("Diagnosis.Age", brca_clean)

# Modelo mejor en todas las variables
# En especial, en beta
model("Stage", brca_clean)

# No hay mejora
model("Subtype", brca_clean)

# No hay mejora
model("Tumor.Type", brca_clean)

# No hay mejora
model("Radiation.Therapy", brca_clean)


######## COMPARACIÓN MULTIVARIANTE #########
# Descartamos Tumor.Type y Subtype pues nos habian dado que no mejoraban de forma univariante
# Incluimos Radioterapy, a pesar de su valor negativo, por la relevancia clínica
# Puede mejorar combinada con otras
AIC_ph
BIC_ph

# Modelo 1: Stage solo en β 
# Modelo base, conforma que el estadio afecta 
fit_1 = mpr(Surv(Disease.Free..Months., event) ~
              list(~ Stage,
                   ~ 1),
            data = brca_clean, 
            family = "Weibull")
fit_1$model$aic
fit_1$model$bic

# Modelo 2: Stage en β + Age en α
# AIC alto
# Edad por si sola en alfa no afecta
fit_2 = mpr(Surv(Disease.Free..Months., event) ~
              list(~ Stage,
                   ~ Diagnosis.Age),
            data = brca_clean, 
            family = "Weibull")
fit_2$model$aic
fit_2$model$bic

# Modelo 3: Stage en β + Stage en α 
# Peor que el Modelo 1 (980.73 vs 976.93)
# El efecto del estadio es sobre la magnitud del riesgo, no sobre su evolución temporal
fit_3 = mpr(Surv(Disease.Free..Months., event) ~
              list(~ Stage,
                   ~ Stage),
            data = brca_clean, 
            family = "Weibull")
fit_3$model$aic
fit_3$model$bic

# Modelo 4: Stage en β + Radiation.Therapy en β
# Mejora al Modelo 1 (975.29 vs 976.93)
# La radioterapia sí aporta ajustando por estadio
# Su efecto era real pero solo visible en presencia de otras variables
fit_4 = mpr(Surv(Disease.Free..Months., event) ~
              list(~ Stage + Radiation.Therapy,
                   ~ 1),
            data = brca_clean, 
            family = "Weibull")
fit_4$model$aic
fit_4$model$bic

# Modelo 5: Stage en β + Radiation.Therapy en β + Age en α
# Mejor AIC
# La edad afecta a la evolución temporal del riesgo más que a su magnitud 
# Tiene sentido: pacientes más jóvenes pueden tener una dinámica de recurrencia diferente a lo largo del tiempo
fit_5 = mpr(Surv(Disease.Free..Months., event) ~
              list(~ Stage + Radiation.Therapy,
                   ~ Diagnosis.Age),
            data = brca_clean, 
            family = "Weibull")
fit_5$model$aic
fit_5$model$bic

# Elegimos el modelo 5, menor AIC (se reduce con respecto a PH también)
# Nos fijamos en el AIC pues el BIC busca el modelo más sencillo, mientras que el AIC busca el modelo más informativo


######## MODELO FINAL #########
# Resumen
# Componentes de escala
# - StageSTAGE III(β=1.638, p<0.001): Factor de riesgo más fuerte. Estadio III aumenta la probabilidad de recaer respecto a estadio I.
# - Radiation.TherapyYes(β=-0.584, p=0.02): Radioterapia reduce el riesgo de recaída
# Componentes de forma
# - Diagnosis.Age(α=-0.03, p=0.07): Aunque no llega al 0.05, sugiere que a medida que aumenta la edad de diagnóstico, la forma de la curva de riesgo cambia ligeramente
summary(fit_5)

# Comparación final con PH
# Vemos que hay una diferencia de AIC de 7.72 y para BIC de 35.74
AIC_5 = fit_5$model$aic
BIC_5 = fit_5$model$bic
AIC_ph - AIC_5
BIC_ph - BIC_5

# Nos damos cuenta que en realidad el modelo 5 no es el correcto 
# pues age sale no significativo, asi que elegimos el modelo 4
# Resumen
# Componentes de escala β
# - Intercept (β₀ = −6.869, p < 0.001): No tiene interpretación clínica, es el punto de partida del modelo
# - Stage II (β = 0.309, p = 0.437): No significativo
# - Stage III  (β = 1.656, p < 0.001): Factor de riesgo más fuerte. Estadio III aumenta la probabilidad de recaer respecto a estadio I.
# - Radiation Therapy Yes (β = −0.499, p = 0.054): Radioterapia reduce el riesgo de recaída
fit_final = fit_4
summary(fit_final)

# Comparación final con PH
# Vemos que hay una diferencia de AIC de 6.715446 y para BIC de 39.40193
AIC_final = fit_final$model$aic
BIC_final = fit_final$model$bic
AIC_ph - AIC_final
BIC_ph - BIC_final

# Concluimos que el modelo identifica el estadio clínico como el predictor dominante, 
# sobre todo el estadio III. Por otro lado, la radioterapia muestra un efecto protector relevante aunque
# bordea la significación estadística

# Extraemos los coeficientes 
beta0 = coef(fit_final)$beta[1]                      
beta_stageII = coef(fit_final)$beta[2]         
beta_stageIII = coef(fit_final)$beta[3]           
beta_radioyes = coef(fit_final)$beta[4]  
alpha0 = coef(fit_final)$alpha[1]  

# Extraemos los errores estándar
sum_final = summary(fit_final)
se_stageII = sum_final$coefmat["StageSTAGE II.b","SE"]
se_stageIII = sum_final$coefmat["StageSTAGE III.b", "SE"]
se_radioyes = sum_final$coefmat["Radiation.TherapyYes.b","SE"]


# ============================================================
# HAZARD RATIOS Y CURVAS DE SUPERVIVENCIA
# ============================================================

######## HAZARD RATIO #########
# Hazard ratio es una medida del efecto de una intervención sobre una determinada variable a través del tiempo
# Se expresa con un intervalo de confianza que es el rango de valores que probablemente incluya el valor poblacional real. Se usa para determinar su precisión
# Se calcula la exponencial de los coeficientes porque el modelo MPR utiliza una función de enlace logarítmica

# Coeficientes:
# 1: riesgo igual
# >1: factor riesgo
# <1: factor protector

# Se calcula el HR solo de los coefs de escala porque son los que miden cuánto sube/baja el riesgo total
# Los de forma solo miden cómo cambia ese riesgo a lo largo del tiempo
# Si hubiese una variable que estuviese tanto en escala como en forma, nos indicaría que el hazard ratio sería no proporcional
# En este caso intuimos que serán proporcionales, pues tenemos dos variables en escala y una distinta en forma (con un coef pequeño)

# Obtenemos los valores
vars = c("Stage II", "Stage III", "Radioterapy Yes")
coefs = c(beta_stageII, beta_stageIII, beta_radioyes)
ses = c(se_stageII, se_stageIII, se_radioyes)

# Calculamos los HR con la exponencial
hr = exp(coefs)

# Calculamos los IC 95%
ic_inf = exp(coefs - 1.96*ses)
ic_sup = exp(coefs + 1.96*ses)

# Visualizamos
hr
ic_inf
ic_sup

# Intepretación
# - Stage II: aparentemente stage II aumenta riesgo en 36% respecto stage I
#             pero intervalo si incluye al 1, entonces no es significativo -> no se puede asegurar que paciente estadio II tenga peor pronostico que estadio I
#             consistente con curvas K-M donde ambas curvas se solapaban
# - Stage III: pacientes tienen un riesgo 5.23 veces mayor de recaer que los pacientes de referencia (estadio I)
#              como el 1 está fuera del IC es significativo -> estadio III predictor potente y negativo
#              confirma lo visto con las curvas, estadio III cae mucho más rápido
# - Radioterapy Yes: radioterapia reduce el riesgo un 39% (100-61=39)
#                    aunque el pvalor no es menor que 0.05 de forma estricta y roza la inclusión del 1, es evidente que aporta un efecto protector
#                    tratamiento funciona y tiene impacto real y significativo


######## FIGURAS #########

# FIGURA 1: Hazard Ratios en el tiempo con PH y MPR

# Secuencia de tiempos: 200 puntos equiespacaiados entre 0 y 150 meses
# Es decir los valores de x donde se ajusta la curva
t_seq = seq(1, 150, length.out = 200)

# Función para dibujar los gráficos
plot_hr = function(beta, se, label, ymax, col) {
  
  # Calculamos HR y sus límites del IC 95%
  # Exp pues estábamos en escala log
  hr = exp(beta)
  ic_inf = exp(beta - 1.96*se)
  ic_sup = exp(beta + 1.96*se)
  
  # Linea principal del HR del MPR
  plot(t_seq, rep(hr, length(t_seq)),
       type = "l", 
       lwd = 2, 
       col = col,
       ylim = c(0, ymax), 
       xlim = c(0, 150),
       xlab = "Tiempo (meses)", 
       ylab = "Hazard Ratio",
       main = label)
  
  # IC sombreado
  polygon(c(t_seq, rev(t_seq)),
          c(rep(ic_sup, length(t_seq)), rep(ic_inf, length(t_seq))),
          col = adjustcolor(col, alpha.f = 0.15), 
          border = NA)
  
  # Linea discontinua del HR del PH (idéntica a las del MPR)
  lines(t_seq, 
        rep(hr, length(t_seq)),
        lwd = 1.5, 
        lty = 2, 
        col = col)
  
  # Línea de referencia HR = 1
  abline(h = 1, 
         lty = 3, 
         col = "gray50")
  
  # Leyenda
  legend("topright",
         legend = c("MPR", "PH", "HR = 1"),
         lty = c(1, 2, 3), 
         lwd = c(2, 1.5, 1),
         col = c(col, col, "gray50"),
         cex = 0.8, 
         bty = "n")
}

# Para ajustar el gráfico
par(mfrow = c(1, 3))

# Dibujamos para los tres
plot_hr(beta_stageII, se_stageII, "Estadio II vs Estadio I", ymax = 5, col = "#2A6496")
plot_hr(beta_stageIII, se_stageIII, "Estadio III vs Estadio I", ymax = 15, col = "#E67E22")
plot_hr(beta_radioyes, se_radioyes, "Radioterapia (Si vs No)", ymax = 2.5,col = "#27AE60")

# Esta figura nos muestra el HR de cada variable respecto su categoría de referencia
# Tanto del PH como del MPR y dibujando el IC y HR = 1 pues no interesaba saber si era mayor o menor que ese valor

# Las líneas de MPR y PH se solapan porque en el modelo final
# ninguna covariable entra en el componente de forma (alpha constante)
# Por tanto ambos modelos producen hazard ratios constantes e idénticos en el tiempo
# Esto nos indica que el supuesto de proporcionalidad no se viola

# Stage II vs Stage I (HR = 1.36): estadio II 36% más de riesgo de recurrencia que estadio I
# pero no es estadísitcamente sifnificativo asi que no podemos afirmar nada

# Stage III vs Stage I (HR = 5.23): pacientes estadio III 5 veces más riesgo de recaer que los del estadio I
# es significativo pues IC no incluye al 1, mayor que 1 indicando factor riesgo

# Radioterapía Si vs No (HR = 0.61): efecto protector (<1), la radioterapia reduce el riesgo de recurrencia aprorx 39%
# el IC queda rozando al 1, lo que confirma su significatividad estadística


# FIGURA 2: Curvas de supervivencia KM vs MPR vs PH por estadio

# Parámetros modelo PH
beta0_ph = coef(fit_ph)$beta[1]
alpha0_ph = coef(fit_ph)$alpha[1]

# Betas por estadio
betas_mpr = c(0, beta_stageII, beta_stageIII)
betas_ph = c(0, coef(fit_ph)$beta[2], coef(fit_ph)$beta[3])

# Funciones de supervivencia
surv_mpr = function(t, beta_extra) {
  lambda = exp(beta0 + beta_extra)
  gamma  = exp(alpha0)
  exp(-lambda * t^gamma)
}

surv_ph_func = function(t, beta_extra) {
  lambda = exp(beta0_ph + beta_extra)
  gamma  = exp(alpha0_ph)
  exp(-lambda * t^gamma)
}

# Configuración
t_seq = seq(0.1, 150, length.out = 300)
stages_labels = c("Estadio I", "Estadio II", "Estadio III")
stage_levels = c("STAGE I", "STAGE II", "STAGE III")
col_estadio = c("#2A6496", "#E67E22", "#27AE60")

# 3 paneles: uno por estadio
par(mfrow = c(1, 3))

for (i in 1:3) {
  
  # KM para este estadio
  km_i = survfit(Surv(Disease.Free..Months., event) ~ 1,
                 data = brca_clean[brca_clean$Stage == stage_levels[i], ])
  
  # Dibujamos KM
  plot(km_i,
       col = col_estadio[i],
       lwd = 2,
       lty = 1,
       conf.int = FALSE,
       xlim = c(0, 150),
       ylim = c(0, 1),
       xlab = "Tiempo (meses)",
       ylab = "S(t)",
       main = stages_labels[i])
  
  # Curva MPR
  lines(t_seq, surv_mpr(t_seq, betas_mpr[i]),
        col = col_estadio[i], lwd = 2, lty = 2)
  
  # Curva PH
  lines(t_seq, surv_ph_func(t_seq, betas_ph[i]),
        col = col_estadio[i], lwd = 2, lty = 3)
  
  # Leyenda
  legend("bottomleft",
         legend = c("Kaplan-Meier", "MPR", "PH"),
         col = rep(col_estadio[i], 3),
         lty = c(1, 2, 3),
         lwd = 2,
         cex = 0.8,
         bty = "n")
}

par(mfrow = c(1, 1))

# En los tres estadios se puede ver que el MPR se ajusta mejor a la KM que el PH
# Esto confirma que el MPR ofrece un ajuste mejor al haber seleccionado de forma
# rigurosa las variables que actúan en cada componente


# CONCLUSIÓN
# De las dos figuras destacamos que el estadio clínico es el predictor dominante, 
# que la radioterapia tiene un efecto protector significativo y que el supuesto de proporcionalidad 
# es válido en estos datos

# Resultado tiene sentido pues:
# - El artículo nos ayuda a detectar desvicaciones de la proporcionalidad cuando las hay
#  Si no las hay como es el caso MPR te ayuda a confirmarlo de forma más rigurosa
# - Mejor AIC. Aunque los HR sean casi constantes, el modelo es mejor que el PH completo porque seleccionó las variables correctas para cada componente 
# - Hemos detectados qué variables concretas afectan a la escala, lo q no es posible con PH


# ============================================================
# COMPARACIÓN MODELO FINAL CON GAMLSS
# ============================================================

# Instalamos paquete gamlss.cens (definido en la teoría) y librerías necesarias
# install.packages("gamlss.cens")
library(gamlss)
library(gamlss.cens)
library(survival)

# Creamos la variable respuesta de supervivencia
brca_clean$Y = with(brca_clean, Surv(Disease.Free..Months., event))

# Generamos la versión censurada de la distribución de Weibull
# Esto crea la familia WEIrc en R
gen.cens(WEI, type = "right")

# Ajustamos el modelo GAMLSS  equivalente al modelo final de MPR para compararlo
# Los modelos GAMLSS se calculan de forma iterativa hasta que converge,
# ponemos FALSE para que muestre el resultado final
fit_gamlss_4 = gamlss(Y ~ Stage + Radiation.Therapy,
                      sigma.formula = ~ 1,
                      data = brca_clean,
                      family = WEIrc,
                      trace = FALSE)

# Ajustamos el modelo 5 en GAMLSS para ver mejora
# Escala con estadio y radioterapia
# Forma con edad (de forma lineal)
# Es decir, asume que el efecto de la edad sobre la forma del riesgo es una línea recta
fit_gamlss_5_lineal = gamlss(Y ~ Stage + Radiation.Therapy,
                             sigma.formula = ~ Diagnosis.Age,
                             data = brca_clean,
                             family = WEIrc,
                             trace = FALSE)

# Modelo igual que el anterior pero introducimos la edad con pb() 
# en ambas componentes para ver si hay relaciones curvas
# pb() significa penalized beta spline, es una función de suavizado que permite capturar relaciones no lineales entre la edad y la supervivencia
fit_gamlss_flexible = gamlss(Y ~ Stage + Radiation.Therapy + pb(Diagnosis.Age),
                             sigma.formula = ~ pb(Diagnosis.Age),
                             data = brca_clean,
                             family = WEIrc,
                             trace = FALSE)

# Vemos los resultados
# MPR final
AIC_final
BIC_final

# GAMLSS fit_4
# Resultados prácticamente iguales al MPR, confirmando que el MPR es un caso particular del GAMLSS
AIC(fit_gamlss_4)
BIC(fit_gamlss_4)

# GAMLSS fit_5 lineal
# AIC y BIC peores que el modelo final
# Esto confirma que la edad no afecta a la forma ni en el modelo MPR ni en el GAMLSS
AIC(fit_gamlss_5_lineal)
BIC(fit_gamlss_5_lineal)

# GAMLSS fit_5 flexible
# AIC y BIC peores que los anteriores
# La flexibilidad extra de GAMLSS con suavizado no aporta nada en estos datos
# Confirma que la relación de la edad con la supervivencia no tiene una estructura no lineal relevante
AIC(fit_gamlss_flexible)
BIC(fit_gamlss_flexible)


######## INTENTO DE SELECCIÓN AUTOMÁTICA CON STEPGAIC #########
# Para asegurarse que ninguna covariable previamente descartada en la fase MPR tuviese un efecto predictivo en GAMLSS,
# se intentó implementar un procedimiento de selección automática stepwise
# Sin embargo, debido a la alta tasa de censura del dataset y a la complejidad de estimar de forma simultánea múltiples términos aditivos en las componentes de escala y forma, 
# el algoritmo iterativo no alcanzó la convergencia numérica
# No converge debido a la alta tasa de censura y al reducido número de eventos

# Modelo GAMLSS saturado con todas las variables en ambas componentes
# Se incluye pb() (splines penalizados) en la edad (única continua) para capturar posibles relaciones no lineales entre la edad y los parámetros de la distribución
fit_saturado = gamlss(
   Y ~ Stage + Subtype + Tumor.Type + Radiation.Therapy + pb(Diagnosis.Age),
   sigma.formula = ~ Stage + Subtype + Tumor.Type + 
                     Radiation.Therapy + pb(Diagnosis.Age),
   data = brca_clean,
   family = WEIrc,
   trace = FALSE
 )

# Selección automática de variables mediante stepGAIC con criterio BIC
# k = log(n) corresponde al criterio BIC, que penaliza más fuertemente la complejidad del modelo que el AIC
# Se aplica sobre el modelo saturado para determinar qué variables deben entrar en cada componente del modelo
fit_gamlss_step = stepGAIC(fit_saturado, 
                             k = log(nrow(brca_clean)), 
                             trace = FALSE)




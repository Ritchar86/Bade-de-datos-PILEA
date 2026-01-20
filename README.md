## Analisis facotrial Confirmatorio PILEA##


# Instalación de paquetes
install.packages("readxl")
install.packages("tidyverse")
install.packages("lavaanPlot")
install.packages("lavaan")
install.packages("semTools")
install.packages("semPlot")
install.packages("Matrix")

library(readxl)
library(tidyverse)
library(lavaan)
library(lavaanPlot)
library(semTools)
library(semPlot)
library(Matrix)

# Importación de Datos
Pilea <- read_excel("Base de datos PILEA GITHUB.xlsx")

#Supuesto Normalidad#

install.packages("rstatix")
install.packages("ggpubr")
install.packages("RVAideMemoire")

library(rstatix)
library(ggpubr)
library(RVAideMemoire)

Data_normalidad <- Pilea %>%
  select(Propo_Vida_1:Propo_Vida_4)

lapply(Data_normalidad, semTools:: skew) #Univariado#
semTools::mardiaSkew(Data_normalidad) #Multivariado#

lapply(Data_normalidad, semTools:: kurtosis) #Univariado#
semTools::mardiaKurtosis(Data_normalidad) #Multivariado#

# Análisis factorial Confirmatorio##


model_v_01 <- "Factor01 =~ Propo_Vida_1 + Propo_Vida_2 + Propo_Vida_3 + Propo_Vida_4"


#ESTIMADOR LINEAL#

fit_v_01 <- cfa(model     = model_v_01,
                data      = Pilea,
                estimator = "mlr")



summary(fit_v_01, fit.measures = TRUE, standardized = TRUE) 

#Matriz de Cargas factoriales

Lambda <- inspect(fit_v_01, "std")$lambda
Lambda

#Matriz de residuales#

Theta <- inspect(fit_v_01, "std")$theta
Theta


#Analisis CR (fiabilidad compuesta)/AVE,#   Confiabilidad compusta

CR_AVE <- function(fit){
  std <- standardizedSolution(fit)
  # solo cargas (lambdas) y varianzas de error (theta) de indicadores
  lam <- subset(std, op == "=~", select = c("lhs","rhs","est.std"))
  err <- subset(std, op == "~~" & lhs == rhs, select = c("lhs","est.std"))
  out <- do.call(rbind, lapply(split(lam, lam$lhs), function(df){
    l <- df$est.std
    # varianza de error de cada indicador
    e <- err$est.std[match(df$rhs, err$lhs)]
    CR  <- (sum(l))^2 / ((sum(l))^2 + sum(e))
    AVE <- sum(l^2) / (sum(l^2) + sum(e))
    data.frame(CR = CR, AVE = AVE)
  }))
  out
}

cr_ave <- CR_AVE(fit_v_01)
cr_ave   # CR >= .70; AVE >= .50 como guía


 ### Visualizar el modelo
semPlot::semPaths(fit_v_01, whatLabels = "std", 
                  layout = "tree2", intercepts = FALSE,
                  thresholds = FALSE, groups = "latents",
                  rotation = 2, mar = c(1, 15, 1, 15),
                  label.prop = 0.9, # Tamaño del nombre de los ítems y el factor
                  edge.label.cex = 0.9, # Tamaño de los valores de las cargas
                  nCharNodes = 0, # No usar abreviatura en el nombre del factor
                  sizeLat = 10, sizeLat2 = 8, # Tamaño del óvalo del factor
                  sizeMan = 6, sizeMan2 = 2.5, # Tamaño de los rectángulos de los ítems
                  pastel = TRUE, edge.color = "grey2",
                  # curvature = 3, curve = 1.1,
                  # Orden en el que aparecen los factores:
                  manifests = rev(fit_v_01@pta[["vnames"]][["ov"]][[1]]), 
                  # Orden en que aparecen los ítems
                  latents = rev(fit_v_01@pta[["vnames"]][["lv"]][[1]]))


plot_path_v_01 <- lavaanPlot(model = fit_v_01, coefs = TRUE, stand = TRUE, 
                             graph_options = list(
                               layout = "circo" # Otras opciones: dot, fdp
                             ))
save_png(plot_path_v_01, "plot_path_v_01.png",
         width = 2000)



reliability(fit_v_01)


#INVARIAVZA POR SEXO#


View(Pilea)

# Invarianza de Medición por SExo# ----

#install.packages("semTools")
library(semTools)

install.packages("lavaan.mi")
library(lavaan.mi)

## Invarianza configuracional ----
inva_configural <- measEq.syntax(
  configural.model = model_v_01,
  data             = Pilea,
  estimator        = "mlr",
  ID.cat           = "Wu.Estabrook.2016",
  group            = "Sexo",
  group.equal      = "configural",
  return.fit       = TRUE
)

summary(inva_configural, fit.measures = TRUE, standardize = TRUE)

## Invarianza métrica ----
inva_metrica <- measEq.syntax(
  configural.model = model_v_01,
  data             = Pilea,
  estimator        = "mlr",
  ID.cat           = "Wu.Estabrook.2016",
  group            = "Sexo",
  group.equal      = c("thresholds","loadings"),
  return.fit       = TRUE
)

summary(inva_metrica, fit.measures = TRUE, standardize = TRUE)


# Comparar los modelos:
summary(compareFit(inva_configural,inva_metrica))

## Invarianza escalar ----
inva_escalar <- measEq.syntax(
  configural.model = model_v_01,
  data             = Pilea,
  estimator        = "mlr",
  ID.cat           = "Wu.Estabrook.2016",
  group            = "Sexo",
  group.equal      = c("thresholds","loadings",
                       "intercepts"),
  return.fit       = TRUE
)

summary(inva_escalar, fit.measures = TRUE, standardize = TRUE)

# Comparar los modelos:
summary(compareFit(inva_configural,inva_metrica, inva_escalar))

### Invarianza estricta ----
inva_estricta <- measEq.syntax(
  configural.model = model_v_01,
  data             = Pilea,
  estimator        = "mlr",
  ID.cat           = "Wu.Estabrook.2016",
  group            = "Sexo",
  parameterization = "theta",
  group.equal      = c("thresholds","loadings",
                       "intercepts", "residuals"),
  return.fit       = TRUE
)

summary(inva_estricta, fit.measures = TRUE, standardize = TRUE)

summary(compareFit(inva_configural,inva_metrica, inva_escalar,
                   inva_estricta))


## Bucle de invarianza (HSQ) ----

test.seq <- c("thresholds","loadings","intercepts",
              "residuals")
name.test.seq <- c("thresholds", "metric (weak)",
                   "scalar (strong)",
                   "strict (residual)")
meq.list_hsq <- list()
for (i in 0:length(test.seq)) {
  if (i == 0L) {
    meq.label <- "configural"
    group.equal <- ""
  } else {
    meq.label <- name.test.seq[i]
    group.equal <- test.seq[1:i]
  }
  meq.list_hsq[[meq.label]] <- measEq.syntax(
    configural.model = model_v_01,
    data             = Pilea, 
    estimator        = "ml",
    ID.cat           = "Wu.Estabrook.2016",
    group            = "Sexo",
    parameterization = "theta",
    group.equal      = group.equal,
    return.fit       = TRUE
  )
}


invarianza_hsq <- compareFit(meq.list_hsq)
summary(invarianza_hsq)


#DIFERENCIA DE MEDIAS LATENTES#

# Definir el modelo de medición


model_v_02 <- "F1 =~ Propo_Vida_1 + Propo_Vida_2 + Propo_Vida_3 + Propo_Vida_4
               
#Establecer medias latentes  #F = femenino, M = masculino#

F1 ~ c(M_Ff1, M_Mf1)*1
              
# Fijar la media de referencia (ejemplo: Sexo Femenino)
              M_Ff1 == 0 # Fijar la media en 0
              
# calculo de diferencias
    dif.F_M.f1 := M_Ff1 - M_Mf1"


# Configuración de opciones


options(width = 120)

# Análisis factorial confirmatorio con comparación de medias latentes
fit_comp <- cfa(
  model = model_v_02,
  data = Pilea,
  estimator= "MLR",
  group.equal = c("thresholds", "loadings", "intercepts"),
  group = "Sexo",
  std.lv = TRUE,
  meanstructure = TRUE
)

# Resumen del ajuste del modelo con medidas estándar
summary(
  fit_comp, 
  fit.measures = TRUE, 
  standardized = TRUE
)

# Solución estandarizada para la comparación de medias
standardizedsolution(fit_comp) %>%
  filter(op == ":=")




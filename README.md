# Confirmatory Factor Analysis of the PILEA in RStudio #

# Package Installation #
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

# Data Import #
Pilea <- read_excel("Base de datos PILEA GITHUB.xlsx")

# Normality Assumption #

install.packages("rstatix")

install.packages("ggpubr")

install.packages("RVAideMemoire")

library(rstatix)

library(ggpubr)

library(RVAideMemoire)

Data_normalidad <- Pilea %>%
  select(Propo_Vida_1:Propo_Vida_4)

# Multivariate Normality Tests (Mardia’s Test) # 

semTools::mardiaSkew(Data_normalidad) 

semTools::mardiaKurtosis(Data_normalidad) #Multivariado#

# Modelling for CFA #

model_v_01 <- "Factor01 =~ Propo_Vida_1 + Propo_Vida_2 + Propo_Vida_3 + Propo_Vida_4"

# Robust Maximum Likelihood (MLR) Estimator #

fit_v_01 <- cfa(model     = model_v_01,
                data      = Pilea,
                estimator = "mlr")

summary(fit_v_01, fit.measures = TRUE, standardized = TRUE) 

# Factor Loadings Matrix #

Lambda <- inspect(fit_v_01, "std")$lambda

Lambda

# Residuals Matrix #

Theta <- inspect(fit_v_01, "std")$theta

Theta

# Composite Reliability (CR) and Average Variance Extracted (AVE) Analysis # 

CR_AVE <- function(fit){
  std <- standardizedSolution(fit)

# Factor Loadings (Lambdas) and Error Variances (Theta) of the Indicators #
  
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

 # Visualise the Model #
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

# Reliability Alpha and Omega #

reliability(fit_v_01)

# Measurement Invariance Analysis by Gender #

# Configural Invariance #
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

# Metric (Factor Loading) Invariance #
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

# Scalar (Intercept) Invariancer #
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

# Strict Measurement Invariance #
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

# Latent Mean Differences by Gender #

# Measurement Model Specification #

model_v_02 <- "F1 =~ Propo_Vida_1 + Propo_Vida_2 + Propo_Vida_3 + Propo_Vida_4
               
F1 ~ c(M_Ff1, M_Mf1)*1
              
# Fixing the Reference Mean in the Female Group #

M_Ff1 == 0               

# Calculation of Differences #

dif.F_M.f1 := M_Ff1 - M_Mf1"

# onfirmatory Factor Analysis with Latent Mean Differences#
fit_comp <- cfa(
  model = model_v_02,
  data = Pilea,
  estimator= "MLR",
  group.equal = c("thresholds", "loadings", "intercepts"),
  group = "Sexo",
  std.lv = TRUE,
  meanstructure = TRUE
)

# Summary of Model Fit with Standard Measures #
summary(
  fit_comp, 
  fit.measures = TRUE, 
  standardized = TRUE
)

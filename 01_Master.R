
# ---------------------------------------------------------------------------- #
#### 1. LOAD PACKAGES                                                       ####
# ---------------------------------------------------------------------------- #

library("plm")                     # for panel data regression
library("np")                      # for non-parametric regression
library("sfaR")                    # Stochastic Frontier Analysis Routines
library("micEcon")                 # Microeconomic Analysis and Modelling
library("tidyverse")               # Easily Install and Load the 'Tidyverse'
library("frontier")                # Stochastic Frontier Analysis
library("parallel")                # Support for Parallel computation in R
library("ggplot2")                 # Create Elegant Data Visualisations Using the Grammar of Graphics 
library("knitr")                   # A General-Purpose Package for Dynamic Report Generation in R
library("stringr")                 # Simple, Consistent Wrappers for Common String Operations 
library("xtable")                  # Export Tables to LaTeX or HTML
library("car")                     # Companion to Applied Regression
library("scales")                  # Scale Functions for Visualization
library("patchwork")               # The Composer of Plots
library("dplyr")                   # A Grammar of Data Manipulation 
library("gridExtra")               # Miscellaneous Functions for "Grid" Graphics
library("stargazer")               # Well-Formatted Regression and Summary Statistics Tables
library("tidyr")                   # Tidy Messy Data 
library("dunn.test")               # Dunn's Test of Multiple Comparisons Using Rank Sums
library("car")                     # For linear hypothesis testing
library("ggtext")                  # Improved Text Rendering Support for 'ggplot2' 
library("CerioliOutlierDetection") # Outlier Detection Using the Iterated RMCD Method of Cerioli (2010) 
library("robustbase")              # Basic Robust Statistics

rm(list = ls())

## Fill in your directory
setwd("")

## set the bandwidth option to load in the saved bandwidth (TRUE) or not (FALSE)
load.bandwidth.setting <- TRUE
run.random.forest <- FALSE

spatial.setting <- c("excl.east") # c("north", "east", "west", "south", "all", "excl.east")

# ---------------------------------------------------------------------------- #
#### 2. Source pre-processing part & TESTS                                  ####
# ---------------------------------------------------------------------------- #
  
## LOAD DATA AND PROCESS
source("01_Code/02_PRE_PROCESSING.R")

# ---------------------------------------------------------------------------- #
#### 3. Estimate LKA (2018)                                                 ####
# ---------------------------------------------------------------------------- #
# ---------------------------------------------------------------------------- #
##### S1 - NORM + COND + TransLog                                          #####
# ---------------------------------------------------------------------------- #

## NORMALIZE AND SQUARE TERMS
source("01_Code/01_Functions/normalize_and_square.R")

## prepare panel structure
FADN.SFA.log.panel <- plm::pdata.frame(FADN.SFA.log, c("ID", "TREND"))

# ---------------------------------------------------------------------------- #
###### np-conditional means                                                 ####
# ---------------------------------------------------------------------------- #

conditional.z.vars <- c(extreme_events, policy_variables, subsidies_variables, "air_temperature_max_lag_0", "sunshine_duration_lag_0", "precipitation_lag_0")

tasks <- c("Output", "Capital", "Labor", "Materials", "TREND", "GDD_Temperature", "Precipitation",
           "Capital.2", "Labor.2", "Materials.2", "TREND.2", "GDD_Temperature.2", "Precipitation.2",
           "Capital.Labor", "Capital.Materials", "Capital.TREND", "Labor.Materials", "Labor.TREND", "Materials.TREND")

sample.size.bw <- 10 # nrow(FADN.SFA.log.panel)
source("01_Code/01_Functions/np_conditional_means.R")

# ---------------------------------------------------------------------------- #
###### Generate Mundlak (1978) terms                                        ####
# ---------------------------------------------------------------------------- #

source("01_Code/01_Functions/calculate_mundlak_terms.R")

# ---------------------------------------------------------------------------- #
###### Estimate production function                                         ####
# ---------------------------------------------------------------------------- #

source("01_Code/01_Functions/production_function.R")

texreg::screenreg(
  list(RE, CRE, RE.ext, CRE.ext, CRE.ext.policy, Within.ext),
  digits = 3,
  custom.model.names = c("RE", "CRE", "RE ext", "CRE ext", "CRE.ext.policy", "Within ext"),
  omit.coef = "factor\\(ID\\)|m_capital|m_labor|m_materials|m_temperature_mean|m_trend|m_capital.2|m_gdd|m_labor.2|m_materials.2|m_trend.2|m_capital.materials|m_capital.labor|m_capital.trend|m_labor.materials|m_labor.trend|m_materials.trend|m_health|m_ciolos|m_fischler|m_subsidies|m_black_frost|m_heat|m_spring_drought|m_summer_drought|m_spring_waterlogging|m_summer_waterlogging|m_temperature_max|m_sunshine|m_precipitation"
)

# ---------------------------------------------------------------------------- #
##### S2 - PTE                                                             #####
# ---------------------------------------------------------------------------- #

## load jondrow estimator function
source("01_Code/01_Functions/jondrow_estimator.R")

persistent.list <- list()

for (model.name in c("RE", "CRE", "RE.ext", "CRE.ext", "CRE.ext.policy")) {

  if(model.name %in% c("RE", "CRE", "CRE.ext", "CRE.ext.subsidies", "CRE.ext.policy","RE.ext", "Within.ext")){
    ## Obtain prediction of alpha_i: (random) effects
    alpha.i <- plm::ranef(get(model.name))
    PTE.SFA <- frontier::sfa(log1p(alpha.i) ~ 1)
  }

  ## Estimate alpha_i = alpha (intercept) - b_i - η_i (b_i : N(0, sigma^2_b) & η_i N+(0, sigma^2_η))
  ## and calculate persistent technical efficiency as exp(-η_i)

  persistent.list[[model.name]] <- calculate_jondrow_efficiency(sfa_model = PTE.SFA)
  print(paste0("Persistent Efficiency Model ", model.name, ": ", round(mean(calculate_jondrow_efficiency(PTE.SFA)),4)))
}

# ---------------------------------------------------------------------------- #
##### S2 - TTE                                                         #####
# ---------------------------------------------------------------------------- #

FADN.SFA.log.panel.policy <- data.frame(FADN.SFA.log.panel)

## Calculate err1
FADN.SFA.log.panel.policy$RE.PANEL.residuals <- CRE.ext.policy$residuals + coef(CRE.ext.policy)["(Intercept)"]
FADN.SFA.log.panel$RE.PANEL.residuals <- CRE.ext$residuals + coef(CRE.ext)["(Intercept)"]

## Variable set up for models
policy.formula <- c("Fischler + Health + Ciolos + Subsidies")
extremes.formula <- c("Black_Frost + Heat + Spring_Drought + Summer_Drought + Spring_Waterlogging + Summer_Waterlogging")
weather.formula <- c("Sunshine_Duration + Temperature_max_3_avg + Temperature_mean_3_avg + Temperature_min_3_avg + Precipitation")

## Estimate models
TTE.SFA.1 <- npsf::sf(RE.PANEL.residuals ~ 1,
                      ln.var.u.0i = as.formula(paste0(" ~ ", policy.formula)),
                      data = FADN.SFA.log.panel.policy,
                      model = "BC1992",
                      marg.eff = TRUE)

TTE.SFA.5 <- npsf::sf(RE.PANEL.residuals ~ 1,
                      ln.var.u.0i = as.formula(paste0(" ~ + ", policy.formula, " + ", extremes.formula, " + ", weather.formula)),
                      data = FADN.SFA.log.panel,
                      model = "BC1992",
                      marg.eff = TRUE)

TTE.SFA.6 <- npsf::sf(RE.PANEL.residuals ~ 1,
                      ln.var.u.0i = as.formula(paste0(" ~ - 1 + ", policy.formula, " + ", extremes.formula, " + ", weather.formula)),
                      data = FADN.SFA.log.panel,
                      model = "BC1992",
                      marg.eff = TRUE)

policy.vars <- c("Fischler", "Health", "Ciolos", "Subsidies")
extremes.vars <- c("Black_Frost", "Heat", "Spring_Drought", "Summer_Drought", "Spring_Waterlogging", "Summer_Waterlogging")
weather.vars <- c("Temperature_max_3_avg", "Temperature_mean_3_avg", "sunshine_duration_lag_0", "precipitation_lag_0")

# ---------------------------------------------------------------------------- #
#### 4: SAVE AND PLOT RESULTS                                              #####
# ---------------------------------------------------------------------------- #

TTE.list <- list()
for(model.numbers in c(1,5,6)){
  TTE.model <- get(paste0("TTE.SFA.", model.numbers))
  TTE.list[[model.numbers]] <- TTE.model$efficiencies$JLMS
  print(mean(TTE.list[[model.numbers]]))
}

source("01_Code/01_Functions/03_PLOT_TTE_PTE_ME.R")

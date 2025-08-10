# Step by step guide for missing data imputation


# Polynomials curves fitting
#   Linear equation
#   Quadratic equation

# Concave curves fitting
#   Exponential equation
#   Power equation 
#   Logarithmic equation

# Sygmoidal curves fitting
#   Logistic curve equation

# Log based sygmoidal curves
#   Hill curve equation
#   Weibull type 1 curve equation
#   Weibull type 2 curve equation



# install packages if required
requiredPackages <- c("statforbiology, drc, nlme, readxl, tidyverse,
                      lubridate, ggplot2, data.table, remotes")
for (package in requiredPackages) { #Installs packages if not yet installed
  if (!requireNamespace(package, quietly = TRUE))
    install.packages(package)
}
remotes::install_github("OnofriAndreaPG/aomisc")


# upload packges
library(readxl)
library(tidyverse) # get for tibble
library(lubridate)
library(ggplot2)
library(data.table)
library(tidyr)
library(ggplot2)
library(dplyr)
library(statforbiology)
library(drc)
library(nlme)
library(aomisc)
library(ggplot2)

# temporarily turn off warnings
options(warn=0)

# store scores for model fitting criteria
# Akaike Information Criterion (AIC)
AIC_scores = vector(mode = 'list')
# Bayesian Information Criterion (BIC)
BIC_scores = vector(mode = 'list')

# Data sample, simulated dissolution data
x <- seq(0, 45, 5)
y <- c(0, 35, 60, 80, 90, 95, 100, 100, 100, 100)

# Combine x and y into a data frame
data <- data.frame(x, y)
data$x2 <- data$x ^ 2

# visualising the given dissolution curve
plot(x, y, main = "Dissolution curve (raw data)", xlab = "Time, min", 
     ylab = "Dissolved,per cent", type="l",col="blue", lwd = 4)

# Linear equation
model_linear <- lm(formula = y ~ x, 
                   data = data)
AIC_scores[['model_linear']] <- AIC(model_linear) 
BIC_scores[['model_linear']] <- BIC(model_linear) 

# Quadratic equation
model_quadratic <- lm(formula = y ~ x + x2, 
                      data = data)
AIC_scores[['model_quadratic']] <- AIC(model_quadratic)
BIC_scores[['model_quadratic']] <- BIC(model_quadratic)

# Exponential equation
model_exponential <- drm(y ~ x, fct = DRC.expoGrowth(),
                 data = data)
AIC_scores[['model_exponential']] <- AIC(model_exponential)
BIC_scores[['model_exponential']] <- BIC(model_exponential)

# Power equation 
data_no_zeroes <- data[-1,]
model_power <- drm(y ~ x, fct = DRC.powerCurve(),
                   data = data_no_zeroes)
AIC_scores[['model_power']] <- AIC(model_power)
BIC_scores[['model_power']] <- BIC(model_power)

# Logarithmic equation
model_logarithmic <- drm(y ~ x, fct = DRC.logCurve(), data = data_no_zeroes)
AIC_scores[['model_logarithmic']] <- AIC(model_logarithmic)
BIC_scores[['model_logarithmic']] <- BIC(model_logarithmic)

# Logistic curve equation
model_logistic <- drm(y ~ x, fct = L.3(), data = data)
AIC_scores[['model_logistic']] <- AIC(model_logistic)
BIC_scores[['model_logistic']] <- BIC(model_logistic)

# Hill curve equation
# The four-parameter logistic is available as ‘LL.4()’ in the ‘drc’ package 
model_Hill <- drm(y ~ x, fct = LL.4(), data = data)
AIC_scores[['model_Hill']] <- AIC(model_Hill)
BIC_scores[['model_Hill']] <- BIC(model_Hill)

# Weibull type 1 curve equation
model_Weibull_1 <- drm(y ~ x, fct = W1.4(), data = data)
AIC_scores[['model_Weibull_1']] <- AIC(model_Weibull_1)
BIC_scores[['model_Weibull_1']] <- BIC(model_Weibull_1)

# Weibull type 1 curve equation
model_Weibull_2 <- drm(y ~ x, fct = W2.4(), data = data)
AIC_scores[['model_Weibull_2']] <- AIC(model_Weibull_2)
BIC_scores[['model_Weibull_2']] <- BIC(model_Weibull_2)

# Print AIC/BIC of Models
AIC_results <- names(AIC_scores)
BIC_results <- names(BIC_scores)

# get values from the list for each of the model
AIC_scores <- unname(unlist(AIC_scores))
BIC_scores <- unname(unlist(BIC_scores))

# store results in the dataframe
df_AIC_scores <- data.frame(AIC_results,AIC_scores)
df_BIC_scores <- data.frame(BIC_results,BIC_scores)

# sort dataframe based on the decreasing score
df_AIC_scores_sorted <- df_AIC_scores[order(df_AIC_scores$AIC_scores,decreasing = TRUE),]
df_BIC_scores_sorted <- df_BIC_scores[order(df_BIC_scores$BIC_scores,decreasing = TRUE),]

df_AIC_scores_sorted[which(df_AIC_scores_sorted$AIC_scores == 
                         min(df_AIC_scores_sorted$AIC_scores)),]['AIC_results']
df_AIC_scores_sorted$flag = "No"

df_AIC_scores_sorted[which(df_AIC_scores_sorted$AIC_scores  == 
                         min(df_AIC_scores_sorted$AIC_scores )),]['flag'] = "Yes"

df_BIC_scores_sorted[which(df_BIC_scores_sorted$BIC_scores == 
                             min(df_BIC_scores_sorted$BIC_scores)),]['BIC_results']
df_BIC_scores_sorted$flag = "No"
df_BIC_scores_sorted[which(df_BIC_scores_sorted$BIC_scores == 
                             min(df_BIC_scores_sorted$BIC_scores)),]['flag'] = "Yes"


# Plot the data AIC
diss_plot_AIC <- ggplot(df_AIC_scores_sorted, aes(x = reorder(AIC_results, -AIC_scores), 
                             y = AIC_scores, fill = flag ) ) +
  geom_bar( stat = "identity",width=0.5 ) +
  ylab("AIC score") +
  ggtitle("Comparison of different models using AIC score") + 
  scale_fill_manual( values = c("Yes"="forestgreen", "No"="gray" ), 
                     guide = FALSE ) +
  coord_flip() + theme(panel.background = element_blank())
plot(diss_plot_AIC)

# Plot the data BIC
diss_plot_BIC <- ggplot(df_BIC_scores_sorted, aes(x = reorder(BIC_results, -BIC_scores), 
                                          y = BIC_scores, fill = flag)) +
  geom_bar( stat = "identity",width=0.5 ) +
  ylab("BIC score") +
  ggtitle("Comparison of different models using BIC score") + 
  scale_fill_manual( values = c("Yes"="forestgreen", "No"="gray" ), 
                     guide = FALSE ) +
  coord_flip() + theme(panel.background = element_blank())
plot(diss_plot_BIC)

df_AIC <- df_AIC_scores_sorted[which(df_AIC_scores_sorted$AIC_scores == 
                             min(df_AIC_scores_sorted$AIC_scores)),]['AIC_results']
vec_AIC <- as.vector(df_AIC)
best_model_AIC <- vec_AIC$AIC_results

df_BIC <- df_BIC_scores_sorted[which(df_BIC_scores_sorted$BIC_scores == 
                                   min(df_BIC_scores_sorted$BIC_scores)),]['BIC_results']
vec_BIC <- as.vector(df_BIC)
best_model_BIC <- vec_BIC$BIC_results


#### Print AIC/BIC of Models ####
cat("----------------------",
    "\n Best AIC found for the model:",
    best_model_AIC,
    "\n Best BIC found for the model:",
    best_model_BIC,
    "\n----------------------")

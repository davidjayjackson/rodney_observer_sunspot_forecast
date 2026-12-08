
###########################################
#	DeepAR
###########################################

# Created 19 August 2022, Jamie D. Riggs, Ph.D.

# Installation (GitHub Version (Dancho:2022wi), https://business-science.github.io/modeltime.gluonts/)
# There are 2 key components to installing modeltime.gluonts:
# 1. Download the R-Package, modeltime.gluonts. This installs the R-Bindings which interfaces with GluonTS.
# 2. Set up the Python Environment so modeltime.gluonts can connect to the gluonts python package.

# remotes::install_github("business-science/modeltime.gluonts")
# citation("modeltime.gluonts")
library("modeltime.gluonts")

# Default Python Environment Setup
# A helper function, install_gluonts(), prepares and binds to a python environment containing gluonts and the required python packages.
# Run this one time only.
# Each time library(modeltime.gluonts), the package includes this environment in it’s search process.
# install_gluonts(fresh_install = TRUE, include_pytorch = TRUE)
# Now shutdown your R session and restart only if "install_gluonts" was the 1st-time run

# install.packages("tidymodels")
# citation("tidymodels")
library("tidymodels")
# install.packages("tidyverse")
# citation("tidyverse")
library("tidyverse")
# install.packages("timetk")
# citation("timetk")
library("timetk")


# https://business-science.github.io/modeltime.gluonts/articles/getting-started.html
# Use AAVSO Sunspot data from 2000-01 to 2022-08.

ssn <- read.csv("2000_obs.csv")
summary(ssn)
ssn$date <- as.Date(paste(as.character(ssn$YEAR), ifelse(nchar(as.character(ssn$MONTH))==1, paste0("0", as.character(ssn$MONTH)), as.character(ssn$MONTH)), "15", sep="-"))
head(ssn, n=10)
tail(ssn, n=10)


dat <- ssn %>%
  select(Obs, date, G) %>%
  set_names(c("id", "date", "value"))
str(dat)
table(dat$id)
obs <- as.data.frame(table(dat$id))
names(obs) <- c("id","n")
str(obs)
(A <- obs[obs[,2]>199,])
data <- dat[dat$id %in% A[,1],]
summary(data)
head(data, n=50)
X <- data[order(data[,2], data[,1]),]
head(X, n=50)
tail(X, n=10)


# Group by observer code
data %>%
  group_by(id) %>%
	plot_time_series(
		date, 
		value, 
		.facet_ncol = 3, 
		.interactive = FALSE
		)

# Set forecast region to 48 months

HORIZON <- 48    # Set to 13 for 1 quarter

new_data <- data %>%
  group_by(id) %>%
  future_frame(.length_out = HORIZON) %>%
  ungroup()
new_data


# Create a DeepAR model using the deep_ar() function.
# This is a univariate modeling algorithm that uses Deep Learning and Autoregression.

model_fit_deepar <- deep_ar(
  id                    = "id",
  freq                  = "M",
  prediction_length     = HORIZON,
  lookback_length       = 2*HORIZON,
  epochs                = 5
  ) %>%
  set_engine("gluonts_deepar") %>%
  fit(value ~ date + id, data)


# Generate a forecast for the multiple time series groups

modeltime_forecast_tbl <- modeltime_table(model_fit_deepar) %>%
  modeltime_forecast(
    new_data    = new_data,
    actual_data = data,
    keep_data   = TRUE
  ) %>%
  group_by(id) 


# Visualize and save the forecast with plot_modeltime_forecast().

png("../Plots/10_module/DeepARforecasts.png")
modeltime_forecast_tbl %>%
plot_modeltime_forecast(
    .conf_interval_show = TRUE, 
    .facet_ncol         = 3, 
    .facet_scales       = "fixed",
	.title              = "Group Number by Observer Code with 48-Month Forecast\n Black Actual Observations, Red DeepAR Forecasts",
	.y_lab              = "Group Number",
	.x_lab              = "Year (and Month)",
    .interactive        = FALSE
  )
dev.off()


# Forecast analysis

str(modeltime_forecast_tbl)
Y <- as.data.frame(modeltime_forecast_tbl[,c(2:6)])
str(Y)
hist(Y$.value[Y$.key=="prediction"])

# install.packages("npmv")
# citation("npmv")
library("npmv")
Yp <- Y[Y$.key=="prediction",]

nonpartest(.value ~ id, Yp, permreps=1000, plot=F)

png("../Plots/10_module/DeepARnp.png")
	bplt <- boxplot(.value ~ id, data = Yp, main="Group Counts vs. Observer", ylab="Group Count", xlab="Observer ID", notch=T, ylim=c(-1,8), sub="Median with upper and lower 95% CI (notch) for each observer")
	for (i in 1:ncol(bplt$conf)) {
	text(x=i, y=7.95, formatC(round(bplt$conf[2,i], 2), format='f', digits=2 ), cex=0.8)
	text(x=i, y=7.75, formatC(round(bplt$stats[3,i], 2), format='f', digits=2 ), cex=0.8)
	text(x=i, y=7.55, formatC(round(bplt$conf[1,i], 2), format='f', digits=2 ), cex=0.8)
	}
	grid(nx=NA,ny=NULL,col="gray")
	dev.off()

A <- data.frame(matrix(ncol = 0, nrow = 3))
for (i in 1:ncol(bplt$conf)) {
	a1 <- formatC(round(bplt$conf[2,i], 2), format='f', digits=2 )
	a2 <- formatC(round(bplt$stats[3,i], 2), format='f', digits=2 )
	a  <- rbind(a1,a2)
	a3 <- formatC(round(bplt$conf[1,i], 2), format='f', digits=2 )
	a  <- rbind(a,a3)
	A <- cbind(A,a)
	}
A
names(A) <- bplt$names
rownames(A) <- c("uci","med","lci")
A


# Saves all of the model files if desired. Choose path.
model_fit_deepar %>%
  save_gluonts_model(path = "deepar_model", overwrite = TRUE)

# Reload the model into R using load_gluonts_model().
model_fit_deepar <- load_gluonts_model("deepar_model")


########################################

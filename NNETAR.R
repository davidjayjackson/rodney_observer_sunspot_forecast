###########################################
#	NNETAR (pure-R replacement for DeepAR.R)
###########################################

# Forecasts monthly sunspot group counts (G) for each AAVSO observer with a
# neural-network autoregression (forecast::nnetar via modeltime). R packages
# only: no Python, reticulate or GluonTS.
#
# Based on DeepAR.R (Jamie D. Riggs, Ph.D., 19 August 2022).
#
# Differences from DeepAR.R:
# - DeepAR trained one global model across all observers. NNETAR trains one
#   small network per observer (modeltime nested forecasting).
# - DeepAR handled missing months internally. Here, missing months are filled
#   by linear interpolation before fitting.
# - Confidence intervals come from each observer's out-of-sample residuals on
#   a hold-out of the last TEST_MONTHS months.
#
# One-time install:
# install.packages(c("tidymodels", "tidyverse", "timetk", "modeltime", "npmv"))

library("tidymodels")
library("tidyverse")
library("timetk")
library("modeltime")
library("npmv")

set.seed(2022)                # nnetar starts from random weights

HORIZON     <- 48             # forecast months (3 = 1 quarter)
MIN_REPORTS <- 200            # minimum monthly reports to keep an observer
TEST_MONTHS <- 24             # hold-out used for accuracy and confidence intervals
dir.create("Plots",  showWarnings = FALSE)
dir.create("models", showWarnings = FALSE)


# Use AAVSO sunspot data from 2000-01 to 2022-08.

ssn <- read.csv("2000_obs.csv")
summary(ssn)
ssn$date <- as.Date(sprintf("%d-%02d-15", ssn$YEAR, ssn$MONTH))

dat <- ssn %>%
  select(id = Obs, date, value = G)

obs <- dat %>% count(id, name = "n")
(A <- obs %>% filter(n >= MIN_REPORTS))

# Keep qualifying observers. Fill missing months with linear interpolation.
data <- dat %>%
  filter(id %in% A$id) %>%
  group_by(id) %>%
  pad_by_time(date, .by = "month") %>%
  mutate(
    imputed = is.na(value),
    value   = ts_impute_vec(value, period = 1)
  ) %>%
  ungroup()

data %>% group_by(id) %>% summarise(months = n(), imputed = sum(imputed))
summary(data)


# Group by observer code

data %>%
  group_by(id) %>%
  plot_time_series(
    date,
    value,
    .facet_ncol  = 3,
    .smooth      = FALSE,
    .interactive = FALSE
  )


# Nested setup: one series per observer, with HORIZON future months
# appended and the last TEST_MONTHS held out.

nested_data <- data %>%
  select(id, date, value) %>%
  extend_timeseries(.id_var = id, .date_var = date, .length_future = HORIZON) %>%
  nest_timeseries(.id_var = id, .length_future = HORIZON) %>%
  split_nested_timeseries(.length_test = TEST_MONTHS)


# Neural-network autoregression: a feed-forward network on lagged values.
# The lag order is chosen automatically per observer (AIC of a linear AR).
# 20 networks are averaged per observer.

rec_nnetar <- recipe(value ~ date, extract_nested_train_split(nested_data))

wflw_nnetar <- workflow() %>%
  add_model(
    nnetar_reg(
      seasonal_period = 1,     # monthly data; the ~132-month solar cycle is
      hidden_units    = 10,    # longer than the series can resolve seasonally
      num_networks    = 20,
      penalty         = 0.1,
      epochs          = 100
    ) %>%
      set_engine("nnetar")
  ) %>%
  add_recipe(rec_nnetar)

nested_fit <- modeltime_nested_fit(
  nested_data = nested_data,
  wflw_nnetar,
  control = control_nested_fit(verbose = TRUE)
)

# Errors (if any) and hold-out accuracy per observer
extract_nested_error_report(nested_fit)
extract_nested_test_accuracy(nested_fit) %>%
  select(id, mae, rmse, mase, rsq) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
  print(n = Inf)


# Refit on the full history and forecast HORIZON months

nested_refit <- modeltime_nested_refit(
  nested_fit,
  control = control_nested_refit(verbose = TRUE)
)

modeltime_forecast_tbl <- extract_nested_future_forecast(nested_refit) %>%
  group_by(id)


# Visualize and save the forecast

p <- modeltime_forecast_tbl %>%
  plot_modeltime_forecast(
    .conf_interval_show = TRUE,
    .facet_ncol         = 3,
    .facet_scales       = "fixed",
    .title              = "Group Number by Observer Code with 48-Month Forecast\n Black Actual Observations, Red NNETAR Forecasts",
    .y_lab              = "Group Number",
    .x_lab              = "Year (and Month)",
    .interactive        = FALSE
  )
ggsave("Plots/NNETARforecasts.png", p, width = 10, height = 8, dpi = 120)


# Forecast analysis

str(modeltime_forecast_tbl)
Y <- modeltime_forecast_tbl %>%
  ungroup() %>%
  select(id, .key, .index, .value, .conf_lo, .conf_hi) %>%
  as.data.frame()
str(Y)
hist(Y$.value[Y$.key == "prediction"])

Yp <- Y[Y$.key == "prediction", ]
Yp$id <- factor(Yp$id)

nonpartest(.value ~ id, Yp, permreps = 1000, plot = FALSE)

ymax <- max(8, ceiling(max(Yp$.value)) + 1)
png("Plots/NNETARnp.png", width = 900, height = 600)
	bplt <- boxplot(.value ~ id, data = Yp, main="Group Counts vs. Observer", ylab="Group Count", xlab="Observer ID", notch=T, ylim=c(-1,ymax), sub="Median with upper and lower 95% CI (notch) for each observer")
	for (i in 1:ncol(bplt$conf)) {
	text(x=i, y=ymax-0.05, formatC(bplt$conf[2,i],  format='f', digits=2), cex=0.8)
	text(x=i, y=ymax-0.25, formatC(bplt$stats[3,i], format='f', digits=2), cex=0.8)
	text(x=i, y=ymax-0.45, formatC(bplt$conf[1,i],  format='f', digits=2), cex=0.8)
	}
	grid(nx=NA,ny=NULL,col="gray")
dev.off()

# Upper CI, median and lower CI of the forecast per observer
A <- data.frame(
  rbind(
    uci = bplt$conf[2, ],
    med = bplt$stats[3, ],
    lci = bplt$conf[1, ]
  )
)
names(A) <- bplt$names
round(A, 2)


# Save the fitted models and reload them

saveRDS(nested_refit, "models/nnetar_nested.rds")
nested_refit <- readRDS("models/nnetar_nested.rds")


########################################

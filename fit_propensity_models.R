#' Fit propensity models and add weights to data set
#' 
#' This function estimates TPT initiation probabilities and
#' right-censoring probabilities that are used to create weights
#' needed for the marginal structural model.
#' 
#' @param daily_records_data a \code{data.table} as outputted by
#'   \code{create_daily_records} function
#' @param grace_pd_days a \code{numeric} indicating the length of 
#'   the grace period
#' @param denom_model_formula a \code{string} with the right-hand side
#'   of the model formula used to estimate ART initiation probabilities
#'   used in the denominator of the probability weights
#' @param num_model_formula a \code{string} with the right-hand side
#'   of the model formula used to estimate ART initiation probabilities
#'   used in the numerator of the probability weights. Unless there is a
#'   good reason to, this should use the same model formula as the 
#'   denominator model
#' @param right_cens_model_formula a \code{string} with the right-hand side
#'   of the model formula used to estimate right-censoring probabilities
#' @param return_models a \code{boolean} indicating whether to return estimated
#'   model fits as part of the output
#' 
#' @return a named \code{list} with elements: \code{daily_records_data} = same
#'   as the input data but with estimated probabilities and weights added; 
#'   \code{models} = a \code{list} of model fits if \code{return_models};
#'   \code{grace_pd_days} = passed through from the input

fit_propensity_models <- function(
	daily_records_data,
	grace_pd_days = 7,
	denom_model_formula = "1",
	num_model_formula = denom_model_formula,
	right_cens_model_formula = "1",
	return_models = TRUE,
	skip_cens_for_tb = TRUE,
	...
){
	
	#----------------------------------------------
	# DENOMINATOR 
	#----------------------------------------------

	denom_model_data <- daily_records_data[
	  day <= art_start_day &
	  day <= death_day &
	  day <= right_cens_day &
	  day <= grace_pd_days
	]
	# not concerned with TB for right now
	# day <= tb_day &

	# create an outcome variable column
	denom_model_data[, art_outcome := as.numeric(day == art_start_day)]

	# regress the outcome variable against covariates
	denom_model_form <- paste0("art_outcome ~ ", denom_model_formula)
	denom_model <- glm(
		denom_model_form,
		family = stats::binomial(),
		data = denom_model_data
	)

	# strip glm immediately to avoid memory issues
	# denom_model <- strip_glm(denom_model)


    # add placeholder tpt_outcome variable to weekly records data for prediction from strip_glm obj
	# daily_records_data$tpt_outcome <- 0

	daily_records_data[, denom_model_prediction := predict(denom_model, newdata = daily_records_data, type = "response")]

	denom_model <- strip_glm(denom_model)

	# ART weights
	# weights for death outcome
	daily_records_data[, prob_wt_denom_same_day_art := -99999]
	# people who initiate ART on day 1
	daily_records_data[(day <= art_start_day) & (art_start_day == 1), prob_wt_denom_same_day_art := denom_model_prediction]
	daily_records_data[(day >  art_start_day) & (art_start_day == 1), prob_wt_denom_same_day_art := 1]

	# people who initiate ART in the 7-day grace period
	daily_records_data[, prob_wt_denom_late_art := -99999]

	daily_records_data[(day <  art_start_day) & (art_start_day <= grace_pd_days) & (art_start_day > 1), prob_wt_denom_late_art := 1 - denom_model_prediction]
	daily_records_data[(day == art_start_day) & (art_start_day <= grace_pd_days) & (art_start_day > 1), prob_wt_denom_late_art := denom_model_prediction]
	daily_records_data[(day >  art_start_day) & (art_start_day <= grace_pd_days) & (art_start_day > 1), prob_wt_denom_late_art := 1]

	# people who initiate ART outside the 7-day grace period or never initiate ART
	daily_records_data[(day <= grace_pd_days) & (art_start_day > grace_pd_days), prob_wt_denom_late_art := 1 - denom_model_prediction]


	#----------------------------------------------
	# NUMERATOR 
	#----------------------------------------------
	num_model_data <- denom_model_data[art_start_day > 1]

	num_model_form <- paste0("art_outcome ~ ", num_model_formula)
	num_model <- glm(
		num_model_form,
		family = stats::binomial(),
		data = num_model_data
	)

	# num_model <- strip_glm(num_model)

	daily_records_data[, num_model_prediction := predict(num_model, newdata = daily_records_data, type = "response")]

	num_model <- strip_glm(num_model)

	# if not initiated prior to the end of the grace period, prob of
	# initiating in last week of grace period = 1
	daily_records_data[day == grace_pd_days, num_model_prediction := 1]


	daily_records_data[, prob_wt_num_same_day_art := 1]


	daily_records_data[, prob_wt_num_late_art := -99999]
	daily_records_data[(day == 1), prob_wt_num_late_art := 1]
	daily_records_data[(day > grace_pd_days), prob_wt_num_late_art := 1]
	daily_records_data[(day > art_start_day), prob_wt_num_late_art := 1]

	daily_records_data[(day <= grace_pd_days & day <  art_start_day & day <= death_day & art_start_day > 1), prob_wt_num_late_art := 1 - num_model_prediction]
	daily_records_data[(day <= grace_pd_days & day == art_start_day & day <= death_day & art_start_day > 1), prob_wt_num_late_art := num_model_prediction]


  # RIGHT-CENSORING weights
	cens_model_data_death <- daily_records_data[day < admin_cens_day]

	cens_model_data_death[, cens_outcome := (day == right_cens_day) & (death_day == 99999)]

	# regress the outcome variable against covariates
	cens_model_form <- paste0("cens_outcome ~ ", right_cens_model_formula)
	cens_model_death <- glm(
		cens_model_form,
		family = stats::binomial(),
		data = cens_model_data_death
	)

	fitted_values <- predict(cens_model_death, newdata = daily_records_data, type = "response")

	cens_model_death <- strip_glm(cens_model_death)

	uncens_probs <- c(1, 1 - fitted_values[1:(length(fitted_values)-1)])
	uncens_probs[daily_records_data$day == 1] <- 1

	daily_records_data[, prob_wt_cens := uncens_probs]


	# 3) Turn calculated columns into appropriate weights to be used in the MSM
	
	# Add row index for safe joining later
	daily_records_data[, idx := .I]  
	
	# Select only necessary columns to reduce memory load
	sub_daily <- daily_records_data[, .(id, idx,  
	                                      prob_wt_num_late_art,
	                                      prob_wt_num_same_day_art,
	                                      prob_wt_denom_late_art,
	                                      prob_wt_denom_same_day_art,
	                                      prob_wt_cens)]
	
	# Avoid memory duplication by NOT splitting manually
	# setkey(sub_daily, id)  # Faster lookup
	
	ids <- unique(sub_daily$id)
	
	# Run parallel processing with **no large global object copies**
	# wts_by_id <- future_lapply(
	#   ids,  
	#   function(i) {
	#     data_chunk <- sub_daily[id == i]  # Filter instead of split
	    
	#     # Compute weights
	#     data_chunk[, wt_tpt_tb := cumprod(prob_wt_num_tpt_tb / (prob_wt_denom_tpt_tb * prob_wt_cens_tb))]
	#     data_chunk[, wt_tpt_death := cumprod(prob_wt_num_tpt_death / (prob_wt_denom_tpt_death * prob_wt_cens))]
	#     data_chunk[, wt_cntrl_tb := cumprod(1 / (prob_wt_denom_cntrl_tb * prob_wt_cens_tb))]
	#     data_chunk[, wt_cntrl_death := cumprod(1 / (prob_wt_denom_cntrl * prob_wt_cens))]
	    
	#     return(data_chunk[, .(idx, id, wt_tpt_tb, wt_tpt_death, wt_cntrl_tb, wt_cntrl_death)])
	#   },
	#   future.packages = "data.table",
	#   future.globals = "sub_daily"
	# )

	wts_by_id <- lapply(
	  ids,  
	  function(i, sub_daily) {
	    data_chunk <- sub_daily[id == i]  # Filter instead of split
	    
	    # Compute weights
	    data_chunk[, wt_same_day_art_death := cumprod(prob_wt_num_same_day_art / (prob_wt_denom_same_day_art * prob_wt_cens))]
	    data_chunk[, wt_same_day_art_retention := cumprod(prob_wt_num_same_day_art / (prob_wt_denom_same_day_art))]
	    data_chunk[, wt_late_art_death := cumprod(prob_wt_num_late_art / (prob_wt_denom_late_art * prob_wt_cens))]
	    data_chunk[, wt_late_art_retention := cumprod(prob_wt_num_late_art / (prob_wt_denom_late_art))]
	    
	    return(data_chunk[, .(idx, id, wt_same_day_art_death, wt_same_day_art_retention, wt_late_art_death, wt_late_art_retention)])
	  }, sub_daily = sub_daily)
	
	daily_records_data_wts <- rbindlist(wts_by_id)
	
	# remove temp tpt_outcome variable that was added for prediction
	# daily_records_data[,tpt_outcome:=NULL]

	daily_records_data_wts <- merge(
	  daily_records_data, 
	  daily_records_data_wts, 
	  by = c("idx", "id"), 
	  all.x = TRUE
	)

	out <- list()
	out$daily_records_data <- daily_records_data_wts
	out$models <- list(
		denom_model = NULL,
		num_model = NULL,
		cens_model_tb = NULL,
		cens_model_death = NULL
	)
	out$grace_pd_days <- grace_pd_days

	if(return_models){
		out$models$denom_model <- denom_model
		out$models$num_model <- num_model
		out$models$cens_model_death <- cens_model_death
	}

	return(out)
}


strip_glm <- function(model) {
  model$env <- NULL
  model$y = c()
  model$model = c()

  model$residuals = c()
  model$fitted.values = c()
  model$effects = c()
  model$linear.predictors = c()
  model$weights = c()
  model$prior.weights = c()
  model$data = c()

  model$family$variance = c()
  model$family$dev.resids = c()
  model$family$aic = c()
  model$family$validmu = c()
  model$family$simulate = c()

  attr(model$terms,".Environment") = c()
  attr(model$formula,".Environment") = c()
  model$qr = c()

  class(model) <- "strip_glm"
  return(model)
}

predict.strip_glm <- function(object, newdata, ...){
  coefs <- object$coefficients
  family <- object$family
  linkinv <- family$linkinv
  
  terms_obj <- delete.response(terms(object))
  model_vars <- all.vars(terms_obj)

  if (inherits(newdata, "data.table")) {
    newdata_filtered <- newdata[, intersect(names(newdata), model_vars), with = FALSE]
  } else {
    newdata_filtered <- newdata[, intersect(names(newdata), model_vars), drop = FALSE]
  }
  
  mf <- model.frame(terms_obj, data = newdata_filtered, xlev = object$xlevels)
  X <- model.matrix(terms_obj, data = mf)
  
  # Ensure compatibility between model coefficients and new design matrix
  missing_coefs <- setdiff(names(coefs), colnames(X))
  if (length(missing_coefs) > 0) {
    stop("Missing variables in newdata: ", paste(missing_coefs, collapse = ", "))
  }
  
  eta <- X %*% coefs
  predictions <- if (!is.null(linkinv)) linkinv(eta) else eta  # Identity link fallback
  
  return(as.numeric(predictions))
}

# ## test code
# n <- 1000
# x <- rnorm(n)
# y <- rbinom(n, 1, plogis(x^2 - x))
# fit_data <- data.frame(x, y)
# fit <- glm(
# 	paste0("y ~ ", "splines::ns(x, df = 3)"), 
# 	family = binomial(),
# 	data = fit_data
# )
# strip_fit <- strip_glm(fit)
# pred_data <- datatable::data.table(x = seq(-2, 2, length = n))

# pred_fit <- predict(fit, newdata = pred_data, type = "response")
# pred_strip_fit <- predict(strip_fit, newdata = pred_data, type = "response")

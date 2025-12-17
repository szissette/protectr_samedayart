#' Create cloned data sets used to fit marginal structural models
#' 
#' Given weekly data with probability weights added in, this function
#' creates "cloned" data sets that are used to fit MSMs.
#' 
#' Up to three data sets are created for the TB outcome, death outcome,
#' and death outcome where TB events are treated as censored (needed for
#' calculation of the cumulative incidence of TB treating death as a 
#' competing risk).
#' 
#' @param propensity_output
#' @param endpoint a \code{vector} of strings indicating which of the three
#'   outcomes to create a cloned data set for
#' 
#' @return a \code{list} with named elements for each of the possible \code{endpoint}
#'   values. If an endpoint is not included, then the element is \code{NULL} in the output

create_cloned_data_set <- function(
	propensity_output,
	endpoint = c("retention", "death", "death_for_retention"),
	...
){

	assertthat::assert_that(all(endpoint %in% c("retention", "death", "death_for_retention")))

	if("retention" %in% endpoint){
	  daily_records_retention_z1 <- propensity_output$daily_records_data[,
       .SD[(art_start_day == 1 & day <= right_cens_day)],
       by = id
	  ]
	  daily_records_retention_z1[, z := 1]

	  # truncating weights
	  daily_records_retention_z1 <- truncate_wts(daily_records_retention_z1, retention = "yes", art = "yes")
	}
	
	if("death" %in% endpoint){
		daily_records_death_z1 <- propensity_output$daily_records_data[,
       .SD[(art_start_day == 1 & ((death_day == 99999 & day <= right_cens_day) | (death_day < 99999 & day <= death_day)))],
       by = id
		]
		daily_records_death_z1[, z := 1]

	  # truncating weights
	  daily_records_death_z1 <- truncate_wts(daily_records_death_z1, retention = "no", art = "yes")
	}

	# for the "half" of the data set where z = 0
	if("retention" %in% endpoint){
		daily_records_retention_z0 <- propensity_output$daily_records_data[,
		  .SD[(art_start_day > 1 & art_start_day <= propensity_output$grace_pd_days & day <= right_cens_day) |
		  		(art_start_day > propensity_output$grace_pd_days & day <= propensity_output$grace_pd_days & day <= right_cens_day)],
		  by = id
		]
		daily_records_retention_z0[, z := 0]

		# truncating weights
	  	daily_records_retention_z0 <- truncate_wts(daily_records_retention_z0, retention = "yes", art = "no")
	}

	if("death" %in% endpoint){
		daily_records_death_z0 <- propensity_output$daily_records_data[,
		  .SD[(art_start_day > 1 & art_start_day <= propensity_output$grace_pd_days & day <= death_day) |
		  		(art_start_day > propensity_output$grace_pd_days & day <= propensity_output$grace_pd_days & day <= death_day)],
		  by = id
		]
		daily_records_death_z0[, z := 0]

		# truncating weights
	  	daily_records_death_z0 <- truncate_wts(daily_records_death_z0, retention = "no", art = "no")
	}

	# combining the z = 1 and z = 0 data
	if("retention" %in% endpoint){
		cloned_data_retention <- rbindlist(list(daily_records_retention_z1, daily_records_retention_z0))
		cloned_data_retention[, dN := (day == right_cens_day)]
		cloned_data_retention[, wt_k := ifelse(z == 1, wt_same_day_art_retention, wt_late_art_retention)]
	}else{
		cloned_data_retention <- NULL
	}

	# creating the death outcome
	if("death" %in% endpoint){
		cloned_data_death <- rbindlist(list(daily_records_death_z1, daily_records_death_z0))
		cloned_data_death[, dN := (day == death_day)]
		cloned_data_death[, wt_k := ifelse(z == 1, wt_same_day_art_death, wt_late_art_death)]
	}else{
		cloned_data_death <- NULL
	}

	out <- list(
		retention = cloned_data_retention,
		death = cloned_data_death
	)

	return(out)
}

# TODO: rename wt variables appropriately 
truncate_wts <- function(daily_records_data, retention, art){
  # Convert to data.table if not already
  setDT(daily_records_data)
  
  # Summarizing the data table - for each ID, counting weeks, censoring, etc.
  day_summary <- daily_records_data[, .(days = .N, 
                                        cens_day = min(first(death_day), 450)),
                                    by = id]
  
  # Calculate how many weeks to add
  day_summary[, days_to_add := cens_day - days]
  
  # Filter rows where days_to_add > 0
  day_summary <- day_summary[days_to_add > 0]
  
  # Creating new rows
  rows_add <- rbindlist(lapply(1:nrow(day_summary), function(i) {
    this_id <- day_summary$id[i]
    days_to_add <- day_summary$days_to_add[i]
    last_day <- day_summary$days[i]

    day <- seq(from = last_day + 1, by = 1, length.out = days_to_add)
    id <- rep(this_id, days_to_add)

    if(retention == "yes"){
      if(art == "yes"){
        wt_same_day_art_retention <- rep(0, days_to_add)
        data.table(id = id, day = day, wt_same_day_art_retention = wt_same_day_art_retention)
      } else {
        wt_late_art_retention <- rep(0, days_to_add)
        data.table(id = id, day = day, wt_late_art_retention = wt_late_art_retention)
      }
    } else {
      if(art == "yes"){
        wt_same_day_art_death <- rep(0, days_to_add)
        data.table(id = id, day = day, wt_same_day_art_death = wt_same_day_art_death)
      } else {
        wt_late_art_death <- rep(0, days_to_add)
        data.table(id = id, day = day, wt_late_art_death = wt_late_art_death)
      }
    }
  }))
  rm(day_summary)
  
  # Combine with original data and compute truncation limits
  if (art == "yes") {
    if (retention == "yes") {
      daily_wts <- daily_records_data[, .(id, day, wt_same_day_art_retention)]
    } else {
      daily_wts <- daily_records_data[, .(id, day, wt_same_day_art_death)]
    }
  } else {
    if (retention == "yes") {
      daily_wts <- daily_records_data[, .(id, day, wt_late_art_retention)]
    } else {
      daily_wts <- daily_records_data[, .(id, day, wt_late_art_death)]
    }
  }
  
  # Combine original data with new rows
  daily_wts <- rbindlist(list(daily_wts, rows_add))
  
  # Calculate 99th percentile
  daily_wts <- daily_wts[, .(wt_trunc = quantile(get(names(daily_wts)[3]), 0.99, na.rm = TRUE)), 
                           by = day]
  # if(tpt == "yes"){
  #   if(tb == "yes"){
  #     weekly_wts[, wt_tpt_tb := NULL]
  #   } else {
  #     weekly_wts[, wt_tpt_death := NULL]
  #   }
  # } else {
  #   if(tb == "yes"){
  #     weekly_wts[, wt_cntrl_tb := NULL]
  #   } else {
  #     weekly_wts[, wt_cntrl := NULL]
  #   }
  # }
  
  # Merge with original data
  daily_records_data <- merge(daily_records_data, daily_wts, by = "day", all.x = TRUE)
  
  # Truncate based on the quantiles
  if (art == "yes") {
    if (retention == "yes") {
      daily_records_data[, wt_same_day_art_retention := pmin(wt_same_day_art_retention, wt_trunc)]
    } else {
      daily_records_data[, wt_same_day_art_death := pmin(wt_same_day_art_death, wt_trunc)]
    }
  } else {
    if (retention == "yes") {
      daily_records_data[, wt_late_art_retention := pmin(wt_late_art_retention, wt_trunc)]
    } else {
      daily_records_data[, wt_late_art_death := pmin(wt_late_art_death, wt_trunc)]
    }
  }
  
  # Remove unnecessary column
  daily_records_data[, wt_trunc := NULL]

  return(daily_records_data)
}
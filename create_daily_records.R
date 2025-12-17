#' Function to create a data set with weekly records
#' 
#' @param dat a \code{data.table}. See function for variable name
#'   requirements
#' @param baseline_covariates a \code{string} of column names for 
#'   baseline covariates
#' @param k a \code{numeric} indicating the number of past encounters
#'   to summarize
#' @param admin_cens_days a \code{numeric} indicating the number of 
#'   weeks prior to administrative censoring
#' @return a \code{data.table}

create_daily_record_data <- function(
    dat,
    baseline_covariates,
    k = 3,
    admin_cens_days = 450, # 15 months
    ...
){
  
  assertthat::assert_that("id" %in% colnames(dat))
  assertthat::assert_that("visit_date" %in% colnames(dat))
  
  assertthat::assert_that("enroll_date" %in% colnames(dat))
  
  assertthat::assert_that("right_cens_date" %in% colnames(dat))
  assertthat::assert_that("right_cens_date_tb" %in% colnames(dat))
  
  assertthat::assert_that("art_start_date" %in% colnames(dat))
  
  assertthat::assert_that("retention_early" %in% colnames(dat))
  assertthat::assert_that("retention_mid" %in% colnames(dat))
  assertthat::assert_that("retention_long" %in% colnames(dat))
  assertthat::assert_that("retention_mid_cum" %in% colnames(dat))
  assertthat::assert_that("retention_long_cum" %in% colnames(dat))
  assertthat::assert_that("death_date" %in% colnames(dat))
  assertthat::assert_that("visit_count" %in% colnames(dat))
  assertthat::assert_that("tb_diagnosis_date" %in% colnames(dat))
  
  assertthat::assert_that(all(baseline_covariates %in% colnames(dat)))
  
  n_id <- length(unique(dat[,id]))
  
  obs_by_day <- with_progress({
    p <- progressor(steps = n_id)
    future.apply::future_lapply(dat[, unique(id)], function(this_id, k) {
      
      p()
      
      dat_id <- dat[id == this_id]
      dat_id[, admin_cens_date := enroll_date + admin_cens_days]
      
      fup_start <- as_date(dat_id$enroll_date[1])
      
      if(!is.na(dat_id$death_date[1])){
        fup_end <- min(
          dat_id$admin_cens_date, dat_id$death_date
        )
      }else{
        fup_end <- min(
          dat_id$admin_cens_date, dat_id$right_cens_date
        )
      }
      
      visit_days_all <- seq(fup_start, fup_end, by = "days")
      n_days <- length(visit_days_all)
      
      daily_records <- data.table(
        day = 1:(length(visit_days_all)),
        date = visit_days_all
      )
      
      uniq_art_init_date <- unique(dat_id$art_start_date)
      assertthat::assert_that(length(uniq_art_init_date) == 1)
      art_init_date <- as_date(uniq_art_init_date)
      if (!is.na(art_init_date)) {
        daily_records[,
                       art_init := art_init_date <= date
        ]
      }else{
        daily_records[, art_init := FALSE]
      }
      
      # find k closest clinic visits to day j 
      for (j in seq_len(n_days)) {
        
        if(!is.na(art_init_date)){
          art_init_day_j <- art_init_date == visit_days_all[j]
        }else{
          art_init_day_j <- FALSE
        }
        
        if(art_init_day_j){
          visits_before_date <- art_init_date
        }else{
          visits_before_date <- daily_records$date[j]
        }
        
        all_prior_visit_dates <- dat_id[visit_date <= visits_before_date, visit_date]
        if(length(all_prior_visit_dates) > 0){
          k_most_recent_visit_dates <- dat_id$visit_date[order(visits_before_date - all_prior_visit_dates)[1:k]]
          k_most_recent_visits <- dat_id[visit_date %in% k_most_recent_visit_dates]
          n_visits <- nrow(k_most_recent_visits) # n_visits <= k
        }else{
          k_most_recent_visits <- NULL
          n_visits <- 0
        }
        
        # variables indicating whether a visit is present
        have_visit_variables <- "have_visit_k"
        if(k > 1){
          have_visit_variables <- c(have_visit_variables, paste0("have_visit_kminus", 1:(k-1)))
        }
        visit_counter <- 0
        for(have_visit_variable in have_visit_variables){
          visit_counter <- visit_counter + 1
          daily_records[j, (have_visit_variable) := as.numeric(n_visits >= visit_counter)]
        }
        
        # variables summarizing tb symptom screen results adherence
        tb_symptoms_variables <- summarize_tb_symptoms(k_most_recent_visits)
        for(tb_symptoms_variable in names(tb_symptoms_variables)){
          daily_records[j, (tb_symptoms_variable) := tb_symptoms_variables[[tb_symptoms_variable]]]
        }
        
        # variables summarizing viral load
        viral_load_variables <- summarize_viral_load(k_most_recent_visits)
        for(viral_load_variable in names(viral_load_variables)){
          daily_records[j, (viral_load_variable) := viral_load_variables[[viral_load_variable]]]
        }
        
        # variables summarizing WHO stage
        if ("who_stage_visit" %in% colnames(dat)){
          who_stage_variables <- summarize_who_stage(k_most_recent_visits)
          for(who_stage_variable in names(who_stage_variables)){
            daily_records[j, (who_stage_variable) := who_stage_variables[[who_stage_variable]]]
          }
        }
        
        # variables summarizing weight
        if ("weight_visit" %in% colnames(dat)){
          weight_variables <- summarize_weight(k_most_recent_visits)
          for(weight_variable in names(weight_variables)){
            daily_records[j, (weight_variable) := weight_variables[[weight_variable]]]
          }
        }
        
        visit_times_variables <- summarize_visit_times(
          all_prior_visit_dates = all_prior_visit_dates,
          visits_before_date = visits_before_date,
          k_most_recent_visits = k_most_recent_visits
        )
        for(visit_times_variable in names(visit_times_variables)){
          daily_records[j, (visit_times_variable) := visit_times_variables[[visit_times_variable]]]
        }
      }
      
      
      enroll_date_this_id <- dat_id[1, enroll_date]
      
      art_start_date_this_id <- dat_id[1, art_start_date]
      art_start_day_this_id <- get_day_of_event(art_start_date_this_id, enroll_date_this_id)
      daily_records[, art_start_day := art_start_day_this_id]
      
      tb_diagnosis_date_this_id <- dat_id[1, tb_diagnosis_date]
      tb_day_this_id <- get_day_of_event(tb_diagnosis_date_this_id, enroll_date_this_id)
      daily_records[, tb_day := tb_day_this_id]
      
      death_date_this_id <- dat_id[1, death_date]
      death_day_this_id <- get_day_of_event(death_date_this_id, enroll_date_this_id)
      daily_records[, death_day := death_day_this_id]
      
      right_cens_date_this_id <- dat_id[1, right_cens_date]
      right_cens_day_this_id <- get_day_of_event(right_cens_date_this_id, enroll_date_this_id)
      daily_records[, right_cens_day := right_cens_day_this_id]
      
      right_cens_date_tb_this_id <- dat_id[1, right_cens_date_tb]
      right_cens_day_tb_this_id <- get_day_of_event(right_cens_date_tb_this_id, enroll_date_this_id)
      daily_records[, right_cens_day_tb := right_cens_day_tb_this_id]
      
      last_visit_date_this_id <- dat_id[1, last_visit_date]
      last_visit_day_this_id <- get_day_of_event(last_visit_date_this_id, enroll_date_this_id)
      daily_records[, last_visit_day := last_visit_day_this_id]
      
      admin_cens_date_this_id <- dat_id[1, admin_cens_date]
      admin_cens_day_this_id <- get_day_of_event(admin_cens_date_this_id, enroll_date_this_id)
      daily_records[, admin_cens_day := admin_cens_day_this_id]
      
      # output DT of weekly records for given study unit
      daily_records[, id := this_id]
      setcolorder(daily_records, "id")
      return(daily_records)
    }, k = k) # end lapply
  })
  
  daily_records_allids <- rbindlist(obs_by_day)
  
  # magic gpt code to get baseline only data
  # added potential filtering columns to ensure in data
  baseline_dat <- dat[, lapply(.SD, first), 
                      by = .(id), 
                      .SDcols = c(baseline_covariates, "tb_diagnosis_date", "enroll_date")]
  
  daily_data <- daily_records_allids[baseline_dat, on = .(id)]
  
  return(daily_data)
}

#' @param k_most_recent_visits A \code{data.table} of the most recent k encounters
#' with relevant ART adherence included. If \code{k_most_recent_visits} is \code{NULL}
#' then it is assumed that there were no encounters prior to a particular week.

summarize_visit_times <- function(
    all_prior_visit_dates,
    visits_before_date,
    k_most_recent_visits
){
  out <- list(
    number_encounters_last_8_weeks = 0,
    number_encounters_last_12_weeks = 0,
    days_between_week_date_and_visit_k = 0,
    days_between_week_date_and_visit_kminus1 = 0,
    days_between_week_date_and_visit_kminus2 = 0
  )
  if(length(all_prior_visit_dates) > 0){
    out$number_encounters_last_8_weeks <- sum(all_prior_visit_dates > (visits_before_date - 8 * 7))
    out$number_encounters_last_12_weeks <- sum(all_prior_visit_dates > (visits_before_date - 12 * 7))
  }
  
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$days_between_week_date_and_visit_k <- round(as.numeric(
      visits_before_date - max(k_most_recent_visits[,visit_date])
    ))
    if(n_visits > 1){
      out$days_between_week_date_and_visit_kminus1 <- round(as.numeric(
        visits_before_date - k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], visit_date]
      ))
    }else{
      out$days_between_week_date_and_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$days_between_week_date_and_visit_kminus2 <- round(as.numeric(
        visits_before_date - k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], visit_date]
      ))
    }else{
      out$days_between_week_date_and_visit_kminus2 <- 0
    }
  }
  return(out)
}



#' @param k_most_recent_visits A \code{data.table} of the most recent k encounters
#' If \code{k_most_recent_visits} is \code{NULL} then it is assumed that there
#' were no encounters prior to a particular week.

summarize_tb_symptoms <- function(
    k_most_recent_visits
){
  out <- list(
    tb_symptoms_measured_visit_k = 0, 
    tb_symptoms_measured_visit_kminus1 = 0,
    tb_symptoms_measured_visit_kminus2 = 0,
    tb_symptoms_visit_k = 0,
    tb_symptoms_visit_kminus1 = 0,
    tb_symptoms_visit_kminus2 = 0
  )
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$tb_symptoms_measured_visit_k <- as.numeric(!is.na(
      k_most_recent_visits[visit_date == max(visit_date), tb_sx]
    ))
    if(n_visits > 1){
      out$tb_symptoms_measured_visit_kminus1 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)][2], tb_sx]
      ))
    }else{
      out$tb_symptoms_measured_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$tb_symptoms_measured_visit_kminus2 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)][3], tb_sx]
      ))
    }else{
      out$tb_symptoms_measured_visit_kminus2 <- 0
    }
  }
  
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$tb_symptoms_visit_k <- zero_if_missing(
      k_most_recent_visits[visit_date == max(visit_date), tb_sx]
    )
    if(n_visits > 1){
      out$tb_symptoms_visit_kminus1 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], tb_sx]
      )
    }else{
      out$tb_symptoms_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$tb_symptoms_visit_kminus2 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], tb_sx]
      )
    }else{
      out$tb_symptoms_visit_kminus2 <- 0
    }
  }
  return(out)
}

summarize_viral_load <- function(
    k_most_recent_visits
){
  out <- list(
    viral_load_measured_visit_k = 0, 
    viral_load_measured_visit_kminus1 = 0,
    viral_load_measured_visit_kminus2 = 0,
    viral_load_visit_k = 0,
    viral_load_visit_kminus1 = 0,
    viral_load_visit_kminus2 = 0
  )
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$viral_load_measured_visit_k <- as.numeric(!is.na(
      k_most_recent_visits[visit_date == max(visit_date), viral_load]
    ))
    if(n_visits > 1){
      out$viral_load_measured_visit_kminus1 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], viral_load]
      ))
    }else{
      out$viral_load_measured_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$viral_load_measured_visit_kminus2 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], viral_load]
      ))
    }else{
      out$viral_load_measured_visit_kminus2 <- 0
    }
  }
  
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$viral_load_visit_k <- zero_if_missing(
      k_most_recent_visits[visit_date == max(visit_date), viral_load]
    )
    if(n_visits > 1){
      out$viral_load_visit_kminus1 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], viral_load]
      )
    }else{
      out$viral_load_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$viral_load_visit_kminus2 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], viral_load]
      )
    }else{
      out$viral_load_visit_kminus2 <- 0
    }
  }
  return(out)
}

summarize_who_stage <- function(
    k_most_recent_visits
){
  out <- list(
    who_stage_measured_visit_k = 0, 
    who_stage_measured_visit_kminus1 = 0,
    who_stage_measured_visit_kminus2 = 0,
    who_stage_visit_k = 0,
    who_stage_visit_kminus1 = 0,
    who_stage_visit_kminus2 = 0
  )
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$who_stage_measured_visit_k <- as.numeric(!is.na(
      k_most_recent_visits[visit_date == max(visit_date), who_stage_visit]
    ))
    if(n_visits > 1){
      out$who_stage_measured_visit_kminus1 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], who_stage_visit]
      ))
    }else{
      out$who_stage_measured_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$who_stage_measured_visit_kminus2 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], who_stage_visit]
      ))
    }else{
      out$who_stage_measured_visit_kminus2 <- 0
    }
  }
  
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$who_stage_visit_k <- zero_if_missing(
      k_most_recent_visits[visit_date == max(visit_date), who_stage_visit]
    )
    if(n_visits > 1){
      out$who_stage_visit_kminus1 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], who_stage_visit]
      )
    }else{
      out$who_stage_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$who_stage_visit_kminus2 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], who_stage_visit]
      )
    }else{
      out$who_stage_visit_kminus2 <- 0
    }
  }
  return(out)
}

summarize_weight <- function(
    k_most_recent_visits
){
  out <- list(
    weight_measured_visit_k = 0, 
    weight_measured_visit_kminus1 = 0,
    weight_measured_visit_kminus2 = 0,
    weight_visit_k = 0,
    weight_visit_kminus1 = 0,
    weight_visit_kminus2 = 0
  )
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$weight_measured_visit_k <- as.numeric(!is.na(
      k_most_recent_visits[visit_date == max(visit_date), weight_visit]
    ))
    if(n_visits > 1){
      out$weight_measured_visit_kminus1 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], weight_visit]
      ))
    }else{
      out$weight_measured_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$weight_measured_visit_kminus2 <- as.numeric(!is.na(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], weight_visit]
      ))
    }else{
      out$weight_measured_visit_kminus2 <- 0
    }
  }
  
  if(!is.null(k_most_recent_visits)){
    n_visits <- nrow(k_most_recent_visits)
    out$weight_visit_k <- zero_if_missing(
      k_most_recent_visits[visit_date == max(visit_date), weight_visit]
    )
    if(n_visits > 1){
      out$weight_visit_kminus1 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 1]], weight_visit]
      )
    }else{
      out$weight_visit_kminus1 <- 0
    }
    if(n_visits > 2){
      out$weight_visit_kminus2 <- zero_if_missing(
        k_most_recent_visits[visit_date == visit_date[order(visit_date)[n_visits - 2]], weight_visit]
      )
    }else{
      out$weight_visit_kminus2 <- 0
    }
  }
  return(out)
}

#' Return value if observed and replace with 0 otherwise
#' 
#' This function is used while summarizing encounter-level data
#' 
#' @param x A \code{numeric}
#' @return A \code{numeric} with NAs replaced with zeros

zero_if_missing <- function(x){
  return(ifelse(is.na(x), 0, x))
}

#' Convert event dates to weeks and replace missing values with
#' an arbitrary numeric
#' 
#' @param event_date a \code{Date} object
#' @param enroll_date a \code{Date} object
#' @param missing_value a \code{numeric} value that is used to fill
#'   in missing values
get_day_of_event <- function(event_date, enroll_date, missing_value = 99999){
  if(!is.na(event_date)){
    event_day <- event_date - enroll_date
    class(event_day) <- "numeric"
  }else{
    event_day <- missing_value
  }
  return(event_day)
}
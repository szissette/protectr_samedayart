compute_cuminc_ <- function(
	df_z1, df_z0, max_day,
	msm_fit_retention,
	msm_fit_death
){

	haz_retention_z1 <- predict(msm_fit_retention$msm_model, newdata = df_z1, type = "response")
	haz_retention_z0 <- predict(msm_fit_retention$msm_model, newdata = df_z0, type = "response")

	haz_death_z1 <- predict(msm_fit_death$msm_model, newdata = df_z1, type = "response")
	haz_death_z0 <- predict(msm_fit_death$msm_model, newdata = df_z0, type = "response")

	cif_retention_z1 <- 1 - cumprod(1 - haz_retention_z1)
	cif_retention_z0 <- 1 - cumprod(1 - haz_retention_z0)

	cif_death_z1 <- 1 - cumprod(1 - haz_death_z1)
	cif_death_z0 <- 1 - cumprod(1 - haz_death_z0)

	# add mdr to output, as appropriate
	out <- data.frame(
		day = seq_len(max_day),
		haz_retention_z1 = haz_retention_z1,
		haz_retention_z0 = haz_retention_z0,
		haz_death_z1 = haz_death_z1,
		haz_death_z0 = haz_death_z0,
		cif_retention_z1 = cif_retention_z1,	                  
		cif_retention_z0 = cif_retention_z0,
		cif_death_z1 = cif_death_z1,
		cif_death_z0 = cif_death_z0                  
	)
	return(out)
}

compute_cuminc <- function(
	msm_fit_retention,
	msm_fit_death,
	max_day
){

	if(!is.null(msm_fit_retention)){
		effect_hetero_variable_present <- !is.null(msm_fit_retention$effect_hetero_variable)
		effect_hetero_variable <- msm_fit_retention$effect_hetero_variable
	}else{
		effect_hetero_variable_present <- !is.null(msm_fit_retention$effect_hetero_variable)
		effect_hetero_variable <- msm_fit_retention$effect_hetero_variable
	}

	if(!effect_hetero_variable_present){
		df_z1 <- data.frame(z = 1, day = seq_len(max_day))
		df_z0 <- data.frame(z = 0, day = seq_len(max_day))
		out <- list(compute_cuminc_(df_z1 = df_z1, df_z0 = df_z0, max_day = max_day, 
			msm_fit_retention = msm_fit_retention,
			msm_fit_death = msm_fit_death)
		)
		if(!is.null(msm_fit_retention)){
		  names(out) <- paste0(msm_fit_retention$msm_model$formula[3])
		}else{
		  names(out) <- paste0(msm_fit_retention$msm_model$formula[3])
		}
	}else{
		out <- sapply(msm_fit_retetnion$effect_hetero_variable_vals, function(val, ...){
			df_z1 <- data.frame(z = 1, day = seq_len(max_day), tmp = val)
			df_z0 <- data.frame(z = 0, day = seq_len(max_day), tmp = val)
			colnames(df_z1)[3] <- colnames(df_z0)[3] <- effect_hetero_variable
			compute_cuminc_(df_z1, df_z0, max_day, ...)
		}, msm_fit_retention = msm_fit_retention,
			msm_fit_death = msm_fit_death,
	  	simplify = FALSE)
		for(i in seq_len(length(msm_fit_retention$effect_hetero_variable_vals))){
		  names(out)[i] <- paste0("splines::ns(wk, 3) + z", "*(", msm_fit_retention$effect_hetero_variable, "=", msm_fit_retention$effect_hetero_variable_vals[i], ")")
		}
	}
	return(out)
}

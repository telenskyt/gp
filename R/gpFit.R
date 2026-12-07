#' Fit a Gaussian process model
#'
#' @param gp GP model object.
#' @param h optional; a numeric vector of starting values of hyperparameters (untransformed, i.e. on their most natural scale). If \code{NULL},
#'   the starting values are taken from \code{gp} hyperparameter table - from the \code{gp$hyperpar[,"start"]} column when \code{opt.h = TRUE}, or from 
#'	 the \code{gp$hyperpar[,"value"]} column when \code{opt.h = FALSE}.
#' @param opt.h logical; should hyperparameters be optimised? Default TRUE; Only rarely you may want to say FALSE.
#' @param two.stage logical; if TRUE (the default), the two-stage optimization method will be applied (see Details below).
#' @param stages numerical vector - the optimization stages to be performed. Only relevant for \code{two.stage = TRUE}. Default is \code{1:2}, i.e. both stages.
#'			See details below. 
#'
#'	If you are running only stage 2 separately, which would make sense only in rare cases (perhaps \code{two.stage = FALSE} is what you need in most of those cases), 
#'	note that stage 2 doesn't start from \code{gp$hyperpar$start}, but from \code{gp$hyperpar$value}.
# !!! bacha ten text vyse (ty dva radky) je duplikovan zde
#' @param stage1low the low threshold for the sigma2 parameter of the components for which the two-stage fitting applies.
#' @param use.prior logical; if TRUE, likelihood + prior (posterior) is optimized; if FALSE, only likelihood is optimized.
#' @param hessian logical; compute and return the Hessian during the hyperparameter optimization. Warning: may be heavy on CPU time! Default FALSE.
#' @param opt.method the method used by \code{optim(method = )}
#' @param opt.control list of control parameters passed to the \code{optim(control = )}
#' @param verbose logical
#' @param method character; fitting method. Either \code{"Laplace"} (Laplace approximation), or \code{"Laplace-Fisher"} (Laplace-Fisher approximation).
#'		See \code{fisher.options} for the latter method.
#'		Laplace-Fisher approximation is the solution for when the hessian of the negative log likelihood is not positive semi-definite.
#'
#' @param fisher.options list of the following options specifying how to generate the Fisher information matrix (applies when \code{method = "Laplace-Fisher"}):
#' \describe{
#' \item{\code{sampling}}{should sampling be used to create the Fisher information matrix? If \code{FALSE} (the default), likelihood-specific method must be implemented.
#'							Sampling can be used when no such method is implemented (but it is slower).}
#' \item{\code{samples}}{how many samples should be generated for the sampling method?}
#' }
#' @param use_f_start logical; internal optimization - start each Laplace approximation from the optimized \code{f} vector from the previous hyperparameter iteration.
#' @param weights numeric or \code{NULL}; observation weights (not implemented).
#' @param grad.computation logical; compute gradients during the gaussian process optimization (required when
#'   \code{opt.h = TRUE}).
#' @param warn.exclude character vector; vector of codes of warnings that should be disabled. The codes are reported by some warnings. Default \code{NULL}.
#' @param save.every.iter optional filename, used only when \code{opt.h = TRUE}. If supplied, a packed \code{gp} object
#'   named \code{gpp} is saved to this file after every hyperparameter iteration, overwriting the previous checkpoint.
#'   Ignored when \code{opt.h = FALSE}.
#' @param recursive internal option; do not use.
#' @param ... further arguments to be passed to fitting method (e.g. \code{gpFitLaplace()})
#'
#' @return Returns the input \code{gp} object with the model fit (stored in \code{gp$fit}) and updated hyperparameters.
#'
#' *NOTE!!* The returned object is usually large, because it contains pre-calculated matrices that are used for predictions. If you need to save the model,
#' call \code{gpPack()} first to remove these; when you need to use the model again, call \code{gpUnpack()} to restore these matrices.
#'
#' @details
#' The two-stage fitting method (\code{two.stage = TRUE}) is a special optimization procedure (Telenský et al 2026) where the optimization is split into two stages:
#'
#' 1. In the first stage, sigma2 parameters are not allowed to go too close to zero (as per the \code{stage1low} parameter). This way, the other hyper-parameters in the same component have time
#'    to optimize themselves before the sigma2 parameter could shut the whole component down to zero. (This is only applied to components
#'    that have also other hyper-parameters apart from sigma2.)
#'
#' 2. In the second stage, the restriction applied in the first stage is lifted and all the sigma2 hyper-parameters are allowed to go further down to zero.
#'
#' In some cases, where user tries to optimize the CPU time by manually splitting the procedure in multiple steps, it might be a good idea to run both stages only in the last step,
#' and use only stage 1 in all the previous steps.
# (!!!see Vignette XXX)
#' 
#' If you are running only stage 2 separately, which would make sense only in rare cases (perhaps \code{two.stage = FALSE} is what you need in most of those cases), 
#' note that stage 2 doesn't start from \code{gp$hyperpar$start}, but from \code{gp$hyperpar$value}.
# !!! bacha ten text vyse je duplikovan zde
#'
#' @examples
#' \dontrun{
#' gp <- gp(...) # construct gp object
#' gp <- gpFit(gp)
#' }
#'
#' @export


# prior - mean function (obsolete now)

# l - vector of hyper-parameters (on the most natural hyper-parameter scale). Called "l" because originally it were squared length-scales
#		(and some of them still are :-)). Squared length-scales = square of the l defined by Rasmussen & Williams 2006, which are length-scales at the scale of the covariates
#		note that in the paper Golding & Purse 2016 is an opposite thing, the l is defined as a sqrt of the Rasmussen & Williams 2006 length-scale (super confusion there :))
#
# theta.link - function to convert hyper-parameters to the theta - to the optimization scale used by optim() function
#
# grad.computation - computation of gradients (quite time consuming) - can be set to FALSE for FIXED models (opt.h = FALSE)
#
# opt.control - option to pass to optim(control = )

gpFit <- function (gp, method = c('Laplace', 'Laplace-Fisher'), 
				  opt.h = TRUE,
				  two.stage = TRUE,
				  stages = 1:2,
				  stage1low = 1e-2,
				  h = NULL,
				  use.prior = TRUE,
				  hessian = FALSE,
#				  optim.low = -Inf, optim.up = Inf,
				  opt.method = 'L-BFGS-B',
				  opt.control = list(factr = 1e10, maxit = 190),
				  fisher.options = list(sampling = FALSE, samples = 1000),
				  verbose = FALSE, 
				  use_f_start = TRUE,
				  weights = NULL,
				  grad.computation = opt.h,
				  warn.exclude = NULL,
				  save.every.iter = NULL,
				  recursive = FALSE, #internal option only, don't use!
				  ...
				  )
{
	method <- match.arg(method)
		
	if (is.null(gp[["data"]]))
		stop("The gp object doesn't contain scaled data; perpahs you need to call gpUnpack() on it (you can use compute = FALSE to save CPU time)")	

	if (!recursive) { # top level call, from the outside (not an internal call) - will be called just once in the beginning
		if (opt.h && !is.null(save.every.iter) &&
			(!is.character(save.every.iter) || length(save.every.iter) != 1L || is.na(save.every.iter) || !nzchar(save.every.iter)))
			stop("`save.every.iter` must be NULL or a single non-empty filename.")

		if (grad.computation == FALSE && opt.h == TRUE)
			warning("grad.computation is set to FALSE when hyperparameters are optimized - hope you intended it!")
			
		if (opt.h && use_f_start && 
			any(gp$hyperpar$component == ".lik" & !gp$hyperpar$fixed) && # there are any non-fixed likelihood hyperparameters
			is.null(gp$lik$f_start) && !"warn.f_start_method" %in% warn.exclude
		)
			warning("the likelihood template is missing the f_start method; in many cases it is needed because gpFit(use_f_start = TRUE) and the likelihood has hyperparameters,\n",
				"and if it is not provided, the convergence might be slow or bad. Either:\n", 
				"(i) provide the f_start method in gp(lik=) argument, or\n", 
				"(ii) set gpFit(use_f_start = FALSE), at the expense of slower fit, or\n",
				"(iii) if you are sure you don't need it in your case, you might ignore this warning and disable it by warn.exclude = 'warn.f_start_method'."
			)

		# get all visible object as a list
		# (dela to moc slozite, stacilo by c(as.list(environment()), list(...))  viz https://stackoverflow.com/a/17244041
		# ale necham to bejt uz...)
		args <- capture.all()

		# get the expected objects
		expected_args <- names(formals(gpFit))

		# remove any unexpected arguments
		args <- args[names(args) %in% expected_args]
		
		# add the ...
		args <- c(args, list(...))

		cat("\n\n=====================\nABSOLUTE START\n\n")
		args2print <- args
		args2print$gp <- NULL
		args2print$h <- NULL
		args2print$recursive <- NULL # this is internal, should be hidden
		cat(sub("^list\\(", "gpFit(", deparse(args2print)))
		cat("\n(gp, h args deleted)\n\n")
		args2print <- NULL
		mstart(TRUE, id = "gpFit", mem_precise = TRUE) # start measuring time & memory
		cat("Fitting GP of dimension ", gp$GP_size, "x", gp$GP_size, "\n")
	}

	# optionally, do hyperparameter optimization (by recursively calling this function)
	if (opt.h) { # will be only set in the top level call; not in the optimise()'d ones
		stopifnot(!recursive) # so again, this will be executed just in the very beginning

		# initiate the starting value of h, if needed
		if (is.null(h)) {
			args$h <- gpHyperparExportVector(gp, "start")
		}

		fit.stage1 <- NULL
		if (!two.stage) {
			# pass this to optimiser
			fit <- optimise.gp(args)
			gp$hyperpar <- gpHyperparImportVector(gp, fit$h) # don't forget to import the resultant hyperparameter vector to the table
		} else {
			# two-stage fitting method!

			# determine the components to be staged (i.e. those that have also other hyper-parameters apart from sigma2)
			hy <- gp$hyperpar
			staged_components <- hy %>%
				filter(component != ".lik") %>% # this is not a kernel component, this is for likelihood hyperparameters, exclude it
				summarize(.by = component, nhyp = n_distinct(hyperpar), with_sigma2 = any(hyperpar == "sigma2")) %>%
				filter(nhyp > 1 & with_sigma2) %>%
				pull(component)

			cat("Two-stage fitting method\n")
			# fit stage 1
			if (1 %in% stages) {
				#warning("testing warning, remove this one!!!") # it will be in the log
				cat("Fitting stage 1\n")
				# set limits for STAGE 1
				old_low_limits <- gp$hyperpar$low[gp$hyperpar$hyperpar == "sigma2" & gp$hyperpar$component %in% staged_components]
				if (any(abs(old_low_limits - stage1low) < sqrt(.Machine$double.eps)))
					warning("gpFit(): some sigma2 hyperparameters seem already restricted to stage 1")
				if (any(old_low_limits > stage1low + sqrt(.Machine$double.eps)))
					stop("gpFit(): low limits for some sigma2 hyperparameters have higher value than the limit for stage 1 (which is stage1low = ", stage1low, ")")

				args$gp <- NULL # remove this duplicity now, to avoid any unnecessary copy-on-write
				gp$hyperpar$low[gp$hyperpar$hyperpar == "sigma2" & gp$hyperpar$component %in% staged_components] <- stage1low
				gpHyperparCheckAll(gp)

				# pass this to optimiser
				args$gp <- gp
				fit <- optimise.gp(args)
				args$gp <- NULL # remove this duplicity now, to avoid any unnecessary copy-on-write

				gp$hyperpar <- gpHyperparImportVector(gp, fit$h) # don't forget to import the resultant hyperparameter vector to the table

				# recover the previous limits
				gp$hyperpar$low[gp$hyperpar$hyperpar == "sigma2" & gp$hyperpar$component %in% staged_components] <- old_low_limits
				fit.stage1 <- gpPackFit(fit, maximum = TRUE)
			}

			if (2 %in% stages) {
				cat("Fitting stage 2\n")
				
				# stage 2 always starts from hyperpar$value, not hyperpar$start! No matter if stage 1 was run in this call or not. 
				# This is to make it somehow consistent.
				args$h <- gpHyperparExportVector(gp, "value")
				# But the user should possibly be warned about this, if he is running just stage 2 - just to make sure he understands
				if (!1 %in% stages && any(gp$hyperpar$start != gp$hyperpar$value) && !"warn.stage2.start" %in% warn.exclude)
					warning("!! note that stage 2 starts from hyperpar$value and not hyperpar$start! If you want to disable this particular warning, use warn.exclude = 'warn.stage2.start'.")

				if (any(gp$hyperpar$low[gp$hyperpar$hyperpar == "sigma2" & gp$hyperpar$component %in% staged_components] >= stage1low - sqrt(.Machine$double.eps)))
					warning("gpFit(): trying to proceed with stage 2, but low limits for some sigma2 components are at the level of stage 1 (which is stage1low = ", stage1low, ") or higher!")

				# pass this to optimiser
				args$gp <- gp
				fit <- optimise.gp(args)
				args$gp <- NULL # remove this duplicity now, to avoid any unnecessary copy-on-write

				gp$hyperpar <- gpHyperparImportVector(gp, fit$h) # don't forget to import the resultant hyperparameter vector to the table
			}
		}
		# right before return, when opt.h = TRUE finishes
		gp_fit_res <- mstop(TRUE, id = "gpFit")
		fit$opt.h <- TRUE
		fit$run <- run_info(gp_fit_res)
		fit$call <- match.call() # bacha duplicitni kod je nize!
		fit$args <- args
		fit$args$gp <- NULL # save space, at to tam neni 2x
		fit$f_start <- NULL # delete f_start information
		fit$.pkg.version <- pkg_build_info()
		#fit$my_args <- c(as.list(environment())) # c(as.list(environment()), list(...)) # simple. https://stackoverflow.com/a/17244041
		# skip out of this top-level function call and return the final result
		if (!is.null(fit.stage1) && 2 %in% stages) # fit object from stage 1 exists and it is not the current fit object
			fit$stage1 <- fit.stage1
		gp$fit <- fit
		if (!is.null(save.every.iter))
			gpFitSaveIteration(gp, save.every.iter)
		return (gp)
	} else if (!recursive) { # direct call, no optim
		# initiate the starting value of h, if needed
		if (is.null(h)) {
			h <- gpHyperparExportVector(gp, "value")
		}
		if (use_f_start) {
		#	warning("use_f_start works only for opt.h = TRUE")
			use_f_start <- FALSE
		}
	}

	if (!is.null(weights)) {
		stop("Weights are not implemented yet.")
	} else {
		weights = 1
	}

	stopifnot(!is.null(h))
	gpHyperparCheckAll(gp)
	gpHyperparCheck(gp, h)

	# fit model
	if (method == 'Laplace' || method == 'Laplace-Fisher') {
		# by Laplace approximation
		fit <- gpFitLaplace(gp, method = method, h = h, wt = weights, e = NULL, verbose = verbose, use_f_start = use_f_start,
			grad.computation = grad.computation, fisher.options = fisher.options, ...)
	} else {
		stop("Not implemented")
	}

	fit$hessian <- hessian
	#XXYY
	#if (is.function(model_report_AUC))
	#	fit$AUC <- model_report_AUC(fit$f, fit$y, hyperpar_decode(l))
	if (!recursive) { # case when opt.h = FALSE, called once at the top level before finishing.
		gp_fit_res <- mstop(TRUE, id = "gpFit")
		fit$opt.h <- FALSE
		fit$run <- run_info(gp_fit_res)
		fit$call <- match.call() # bacha duplicitni kod je vyse!
		fit$args <- args
		fit$args$gp <- NULL # save space, at to tam neni 2x
		fit$f_start <- NULL # delete f_start information
		#fit$my_args <- c(as.list(environment())) # c(as.list(environment()), list(...)) # simple. https://stackoverflow.com/a/17244041
		fit$.pkg.version <- pkg_build_info()
		gp$fit <- fit
		gp$hyperpar <- gpHyperparImportVector(gp, fit$h) # don't forget to import the resultant hyperparameter vector to the table
		return (gp)
	}
	if (!is.null(save.every.iter)) {
		gp$fit <- fit
		gp$hyperpar <- gpHyperparImportVector(gp, fit$h)
		
		# we should also save the previous iteration info, that normally optimise.gp does when the optimization is done; this way, we e.g. know which iteration was saved :-)
		gp$fit$iter_info <- iter_info
		gp$fit$iter_h <- iter_h
		gp$fit$iter_dmll_dh <- iter_dmll_dh
		gp$fit$iter_dP_dh <- iter_dP_dh
		gp$fit$iter_dp_dh <- iter_dp_dh
		
		gpFitSaveIteration(gp, save.every.iter)
	}
	return(fit)
}

gpFitSaveIteration <- function(gp, filename)
{
	gpp <- gpPack(gp)
	save(gpp, file = filename)
	invisible(NULL)
}

run_info <- function (gp_fit_res)
{
	si <- sessionInfo()
	list(
		time = gp_fit_res$timeSec,
		max_memory_usage_mb = gp_fit_res$maxMemMB,
		start_time = gp_fit_res$startTime,
		end_time = gp_fit_res$endTime,
		hostname = Sys.info()["nodename"],
		matlib = list(
			matrix_product = si[["matprod"]],
			BLAS = si[["BLAS"]],
			LAPACK = si[["LAPACK"]],
			LA_version = si[["LA_version"]]
		)
	)
	
}

capture.all <- function() {
	# capture all visible objects in the parent environment and pass to a list
	env <- parent.frame()
	object_names <- objects(env)
	objects <- lapply(object_names,
					  get,
					  envir = env)
	names(objects) <- object_names
	return (objects)
}


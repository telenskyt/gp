

# Calculate negative log predictive density using integrate()
#	this is my original non-vectorized version, which does for loop for f[i]!!!
# input:
# pred - GP dimension (gp$GP_size), not reindexed!!!
#			!!! now it doesn't work for true CV, because it doesn't use the CV terms, but the terms calculated from the gp model object hyperparameters!!!!
#			(?? plati to jeste tento komentar???)
# pred - predictions from LOO/LGO-CV approximation, or real fold CV
#		- to co vylezlo z __predictor casti templaty ("s" u cejek)
#		- s covariance matrix na urovni granularity W (tj. cov matrix marginalizovana na ty komponenty likelihood)
#			-> cili musi byt uz transformovana tim predictorem
#				- u cejek tam je to "A" identity matrix, takze to posune jenom meanem
#				- u q atlasu to neni linearni transformace ???
# N just for testing purposes, calculate it only over first N indices
#
# !!!! slo by udelat i multi-dimensional verzi pro W.type = "bdiag" s nejakou cubature()
#	- ??? ale jak pak pres to iterovat? Neresi to nekdo? podle me mask(.., W) je k tomu blizko
#
# I am keeping this for a test if the faster, vectorized version pred_dens__int() works correctly (use N argument to compare only sum across first N integrals for faster test)

pred_dens__int0 <- function(gp, data = gp[["data"]], pred, N = NULL, subdivisions = 10000L, ...)
{
	#### 
	#return(list(value = NA, err = NA)) # I think it doesn't work now!
	
	#vec <- gp$negLogLik$process(data, pred)
	# vec - vector for given likelihood
	# but now, for each factor of the likelihood / block of the W, we need to integrate over it
	# since here we use integrate() which is just 1-D integration, this function will thus only work if there is 1-1 correspondence,
	# which means W is diagonal
	if (gp$W.type != "diag")
		stop("W is not diagonal - please choose a different method for calculating predictive density (e.g. sampling)")
	
	if (is.list(pred)) {
		stopifnot(!is.null(pred[["f"]]))
		stopifnot(!is.null(pred[["cov"]]))
		stopifnot(inherits(pred[["cov"]], "sparseMatrix"))
		#stopifnot(isDiagonal(pred[["cov"]]))
		pred <- as.matrix(data.frame(f = pred$f, f_SE = sqrt(diag(pred[["cov"]]))))
	} else if (is.data.frame(pred)) {
		pred <- as.matrix(pred)
	} else {
		stopifnot(is.matrix(pred))
	}
	stopifnot(all(c("f", "f_SE") %in% colnames(pred)))
	# for now, we only support the case when each f[i] corresponds to one likelihood component
	#!!!! zde je jeste potreba nejaky typ checku,ze korespondence mezi in	dexy y a f je 1:1!!!!!
	#?? nejaky attribute te __process templaty?
	

	hyperpar <- gpHyperparList(gp)
	if (is.null(N))
		N <- gpDataSize(data, fact = gp$GP_factor)
	#N <- 1000
	cat("N is ", N, "\n")
	works_for_reindex_confirmed <- FALSE
	pd <- c()
	err <- c()
	N.calls <- 0
	for (i in 1:N) {
		#cat("i = ", i, "\n")
		data_i <- gpDataSubset(data, fact = gp$GP_factor, i)
		par_i <- gp:::gpGetParForLikTemplate(gp, pred[i, "f"], data_i, hyperpar)
		stopifnot(!is.null(par_i[["f"]]))
		if (length(par_i$f) > 1) {
			stopifnot(all(par_i$f == pred[i, "f"]))
			works_for_reindex_confirmed <- TRUE
		}
		qlo <- qnorm(1e-10, pred[i, "f"], pred[i, "f_SE"])
		qhi <- qnorm(1 - 1e-10, pred[i, "f"], pred[i, "f_SE"])
		int <- integrate(Vectorize(function (x) {
			N.calls <<- N.calls + 1
			#cat("\tfunction called with x of length ", length(x), "\n")
			if (length(x) != 1)
				stop("integrate() called my function with x of length ", length(x), "; the function is not ready for that!")
			par_i$f <- rep(x, length(par_i$f)) # needed for the case of reindexing
			prod(gp$lik$stages(data_i, par_i, stages = 1:4))*dnorm(x, pred[i, "f"], pred[i, "f_SE"])
				# prod() used for cases where stage 4 returns a vector of probabilities 
				# (might happen in some templates with more complex process stage - this has nothing to do with the reindexing)
		}), qlo, qhi, subdivisions = subdivisions, ...)
		pd[i] <- int$value
		err[i] <- int$abs.error/int$value
	}
	if (works_for_reindex_confirmed)
		cat("!!! it was confirmed that it works for reindexing! CONF-123\n")
	cat("For ", N, " calls of integrate(), the function was called ", N.calls, " times\n")
	list(value = -sum(log(pd)), err = sum(log1p(err)))
}


#' Vectorized one-dimensional predictive-density integration
#'
#' Computes one independent 1-D predictive-density integral per latent GP
#' element in a single call to `cubature::hcubature()`.
#'
#' @param gp GP model. Requires `gp$W.type == "diag"`.
#' @param data Data for the likelihood template; defaults to `gp[["data"]]`.
#' @param pred Predictions: a matrix or data frame with columns `f` and
#'   `f_SE`, or a list containing `f` and a sparse covariance matrix `cov`.
#'   There must be one prediction per latent GP element.
#'
#' !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#' so it must be of GP dimension (gp$GP_size), not reindexed!!!
#'			!!! now it doesn't work for true CV, because it doesn't use the CV terms, but the terms calculated from the gp model object hyperparameters!!!!
#'			(?? plati to jeste tento komentar???)
#'
#'
#' @param tol Relative integration tolerance passed to `hcubature()`.
#' @param absError Absolute integration tolerance passed to `hcubature()`.
#' @param maxEval Maximum number of integrand evaluations for `hcubature()`;
#'   `0` means no explicit limit.
#' @param vectorInterface Whether to batch quadrature nodes in the integration
#'   callback. Default `FALSE`. Both settings work without matrix support in
#'   the likelihood template. `TRUE` was not faster in initial testing;
#'   benchmark both on your workload.
#' @param N For testing purposes, calculate only the first `N` integrals.
#'   The full prediction and data objects are still passed through the
#'   likelihood template.
#'
#' @details
#' The likelihood template must accept the full dataset and a vector of
#' `f` values. Each elementwise likelihood contribution must depend on
#' exactly one latent GP element. Multiple contributions may depend on the
#' same latent element; their log likelihoods are summed before integration.
#' Filtering, duplication, and reordering by the likelihood template are
#' handled through `likIncidenceMatrix()`. Matrix-valued `f` is **not** required.
#'
#' @return A list with `value` (negative sum of log predictive densities)
#'   and `err` (aggregated relative quadrature-error measure).
#'
#' @importFrom cubature hcubature

# Implementation notes:
# - hcubature() performs N scalar (1-D) integrals via a vector-valued
#   integrand, NOT a single N-dimensional integral.
# - Standardize each integral using x_i = mu_i + sigma_i * z; all integrals
#   then share the same z limits and quadrature nodes, with
#   dnorm(x_i, mu_i, sigma_i) * dx_i = dnorm(z) * dz.
# - The stage-5 incidence matrix is calculated and converted to numeric once.
#   It then aggregates log-likelihood contributions at every node by sparse
#   multiplication.
# - With vectorInterface = FALSE, hcubature calls our callback node by node.
#   With TRUE, hcubature batches nodes, but our vapply() evaluates them
#   individually because stages() does not support matrix-valued f.
# - The integrals share an adaptive quadrature grid (and convergence work).
#
# MY NOTES:
# Created in cooperation with GPT & Codex as a vectorized optimization of pred_dens__int0()
# Unlike pred_dens__int0(), this function calls my likelihood template in a vectorized way - the whole vector f at the same time - it just loops over the quadrature nodes
# Next step could be to vectorize also over the quadrature nodes, but that would require change in the likelihood template and wouldn't speed it up that much

pred_dens__int <- function(gp, data = gp[["data"]], pred, tol = 1e-5, absError = 0, maxEval = 0L, vectorInterface = FALSE, N = NULL)
{
	if (gp$W.type != "diag")
		stop("W is not diagonal - only independent 1-D integrals are supported")

	# Same pred formats as the original implementation.
	if (is.data.frame(pred)) {
		pred <- as.matrix(pred)
	} else if (is.list(pred)) {
		stopifnot(!is.null(pred[["f"]]))
		stopifnot(!is.null(pred[["cov"]]))
		stopifnot(inherits(pred[["cov"]], "sparseMatrix"))
		pred <- as.matrix(data.frame(f = pred$f, f_SE = sqrt(diag(pred[["cov"]]))))
	} else {
		stopifnot(is.matrix(pred))
	}
	stopifnot(all(c("f", "f_SE") %in% colnames(pred)))

	n <- gpDataSize(data, fact = gp$GP_factor)
	if (n < 1L || nrow(pred) != n)
		stop("nrow(pred) must equal the number of latent GP elements")
	if (is.null(N))
		N <- n
	if (!is.numeric(N) || length(N) != 1L || !is.finite(N) || N != floor(N) || N < 1L || N > n)
		stop("N must be a single integer between 1 and nrow(pred)")
	N <- as.integer(N)
	integral.idx <- seq_len(N)

	mu <- as.numeric(pred[, "f"])
	sigma <- as.numeric(pred[, "f_SE"])
	if (any(!is.finite(mu)) || any(!is.finite(sigma)) || any(sigma <= 0))
		stop("f must be finite and f_SE must be finite and positive")

	hyperpar <- gpHyperparList(gp)
	incidence.matrix <- likIncidenceMatrix(gp, data, stage = 5)
	if (!inherits(incidence.matrix, "sparseMatrix"))
		stop("likIncidenceMatrix() did not return a sparse matrix")
	if (ncol(incidence.matrix) != n)
		stop("the likelihood incidence matrix has ", ncol(incidence.matrix), " columns, but ", n, " latent GP elements were expected")
	if (any(Matrix::rowSums(incidence.matrix) != 1L))
		stop("each elementwise likelihood contribution must depend on exactly one latent GP element")
	incidence.matrix <- incidence.matrix * 1

	# For one standardized quadrature node, form all latent f values, then
	# aggregate the log-likelihood contributions back to their f elements.
	eval_at_z <- function(z) {
		f <- mu + sigma * z
		par <- gp:::gpGetParForLikTemplate(gp, f, data, hyperpar)
		if (is.null(par[["f"]]))
			stop("gpGetParForLikTemplate did not return par$f")

		# Stage 5 uses the likelihood's direct log path when it provides one.
		log.likelihood <- as.numeric(gp$lik$stages(data, par, stages = 1:5))
		if (length(log.likelihood) != nrow(incidence.matrix) || anyNA(log.likelihood) || any(log.likelihood == Inf))
			stop("stage 5 must return one numeric log likelihood per row of the likelihood incidence matrix; only -Inf is allowed as a non-finite value")

		zero.likelihood <- log.likelihood == -Inf
		if (any(zero.likelihood)) {
			log.likelihood[zero.likelihood] <- 0
			grouped.log.likelihood <- as.numeric(log.likelihood %*% incidence.matrix)
			zero.group <- as.logical(as.numeric(as.numeric(zero.likelihood) %*% incidence.matrix))
			grouped.log.likelihood[zero.group] <- -Inf
		} else {
			grouped.log.likelihood <- as.numeric(log.likelihood %*% incidence.matrix)
		}
		grouped.likelihood <- exp(grouped.log.likelihood)
		grouped.likelihood[integral.idx] * dnorm(z)
	}

	if (vectorInterface) {
		# hcubature batches K 1-D nodes as a 1 x K matrix. We evaluate
		# these K columns in vapply(); each stages() call still sees just
		# one full f vector (never a matrix of f values).
		integrand <- function(z_mat) {
			if (!is.matrix(z_mat) || nrow(z_mat) != 1L)
				stop("Expected a 1 x K matrix of quadrature nodes")
			z <- as.vector(z_mat)
			vals <- vapply(z, eval_at_z, numeric(N))
			matrix(vals, nrow = N, ncol = length(z))
		}
	} else {
		# hcubature itself calls us for each quadrature node;
		# no R-level loop over nodes is needed in our callback.
		integrand <- function(z) eval_at_z(z[1L])
	}

	# Both bounds are scalar: this is one-dimensional integration of
	# N components, not multidimensional cubature. INDIVIDUAL requests
	# componentwise error control, but the adaptive grid is shared.
	int <- cubature::hcubature(
		f = integrand,
		lowerLimit = qnorm(1e-10),
		upperLimit = qnorm(1 - 1e-10),
		fDim = N,
		vectorInterface = vectorInterface,
		norm = "INDIVIDUAL",
		tol = tol,
		absError = absError,
		maxEval = maxEval
	)

	if (!is.null(int$returnCode) && int$returnCode != 0L)
		stop("hcubature did not converge (returnCode = ", int$returnCode, ")")

	pd <- as.numeric(int$integral)
	err_abs <- as.numeric(int$error)
	if (length(pd) != N || length(err_abs) != N || any(!is.finite(pd)) || any(pd <= 0) ||
		any(!is.finite(err_abs)) || any(err_abs < 0))
		stop("Invalid integral or error estimate from hcubature")

	list(value = -sum(log(pd)), err = sum(log1p(err_abs / pd)))
}



# predictive density using importance sampling (not finished the implementation)

pred_dens__IS  <- function(gp, data, pred, samp = 1000L, ...)
{
	# convert `pred` to unified form where we always have cov matrix
	if (!is.null(pred$cov))
		cov <- pred$cov
	else
		cov <- diag(pred$f_SE)
	# !!! verify that this cov is full rank!!!
	
	# generate matrix of samples from MVN(pred$f, cov); each sample is a column - "f" vector
	#F <- ...
	
	# non-vectorized version
	par3_acc <- list()
	#for (i in all columns of F) {
	for (i in 1:ncol(F)) {
		par <- pred
		par$f <- F[,i] # replace the mean estimated f with the current sample
		par2 <- template$link(data, par) 
		par3 <- template$process(data, par2)
		for (el in names(par3)) {
			par3_acc[[el]] <- cbind(par3_acc[[el]], par3[[el]]) # here I prefer cbind(), as it creates matrix instead of data.frame (like bind_cols)
																# the problem might be if one argument is a data.frame() and the other is NULL
																# but that probably will not happen here
		}
	}
	# !!! tady by se melo ujistit, ze "y" je po radcich konstantni, a udelat z nej jen vektor; aby fce likBern() pouzila tu optimalizovanou vetev
	#	- ale tady ji pouzit nelze! Protoze my to chceme zachovat elementwise
	#
	# now we have the matrix of probabilities
	template$lik(par3_acc)
	# and we can get the density(F) and calculate weights from it...
	
	
	if (0) { # vectorized - vyzaduje specialni interface: bud vectorized process & lik zvlast, nebo dohromady
	#[P; matrix(ces) for all samples] <- gp$negLogLik$process__vectorized(data, F)
		# nebo $process a volat ve for loopu a brat z toho vse krom y
		
	#[y] <- gp$negLogLik$process(data, F[,1]) # you can get the data just once
	# or like this:
	#[y] <- gp$negLogLik$process(data, pred)
	
	#gp$negLogLik$ELEMENTWISE_or_VECTORIZED_somehow__lik(data or y, P)*density(F)/weights...
	#-> prezvejkat -> return
	}
	
}


pred_dens_logit__int_naive <- function (y, f, f_SE, subdivisions = 10000L, ...)
{
	pd <- c()
	err <- c()
	for (i in 1:length(y)) {
		# integrate vraci presnost atd., to ted zahodime
		qlo <- qnorm(1e-10, f[i], f_SE[i])
		qhi <- qnorm(1 - 1e-10, f[i], f_SE[i])
		if (y[i] == 1)
			int <- integrate(function (x) plogis(x)*dnorm(x, f[i], f_SE[i]), qlo, qhi, subdivisions = subdivisions, ...)
		else if (y[i] == 0)
			int <- integrate(function (x) (1-plogis(x))*dnorm(x, f[i], f_SE[i]), qlo, qhi, subdivisions = subdivisions, ...)
		pd[i] <- int$value
		err[i] <- int$abs.error/int$value
	}
	list(value = -sum(log(pd)), err = sum(log1p(err)))
}

pred_dens_logit__samp <- function (y, f, f_SE, samp = 1000L)
{
	mstart(id = "rnorm")
	F <- matrix(rnorm(samp*length(f), f, f_SE), ncol = samp)
	mstop(id = "rnorm")
	mstart(id = "eval")
	if (1) { # this way is faster
		Y <- matrix(2*y-1, nrow = length(y), ncol = samp)
		res <- -sum(log(rowMeans(plogis(Y*F))))
	} else {
		res <- -sum(log(rowMeans(dbinom(y, size = 1, plogis(F)))))
	}
	mstop(id = "eval")
	res
}

# use laplace approximation of the tilted distribution!!!
# => not very good: 1264.397 while the integrate()'d is 1218.479
pred_dens_logit__LA <- function (gp, y, f, f_SE)
{
	Y <- 2*y-1
	peak_p <- plogis(Y*f)
	#peak_cavity <- 1/sqrt(2*pi)/f_SE
	pr <- predict(gp, type = "latent", se.fit = TRUE)
	# pr[,"f_SE"] is a square root of the diagonal of the predicted posterior distribution covariance matrix	
	#pd <- (peak_p*peak_cavity)/(1/sqrt(2*pi)/pr[,"f_SE"])
	pd <- peak_p*pr[,"f_SE"]/f_SE # simplified the above
	-sum(log(pd))
}


# verify hypothesis that f-hat (MAP f estimate) is the peak of all the tilted distributions
# yes, it is true!!!
pred_dens_logit__verify_f <- function (y, f, f_SE)
{
	f_max <- c()
	for (i in 1:length(y)) {
		# integrate vraci presnost atd., to ted zahodime
		qlo <- qnorm(1e-10, f[i], f_SE[i])
		qhi <- qnorm(1 - 1e-10, f[i], f_SE[i])
		if (y[i] == 1)
			max <- optimise(function (x) plogis(x)*dnorm(x, f[i], f_SE[i]), c(qlo, qhi), maximum = TRUE)
		else if (y[i] == 0)
			max <- optimise(function (x) (1-plogis(x))*dnorm(x, f[i], f_SE[i]), c(qlo, qhi), maximum = TRUE)
		f_max[i] <- max$maximum
	}
	f_max
}

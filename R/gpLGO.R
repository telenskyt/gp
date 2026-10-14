
#' Calculate the approximation of the LGO-CV (leave-group-out cross-validation) and evaluate it.
#'
#' Works at the same level as \code{gpFitCV} - makes CV predictions and evaluates them to the gp object. There is an important difference though: 
#' LGO-CV works for a given set of hyperparameters, whereas the default gpFitCV() optimises them, and thus cross-validates also the hyperparameter optimization process.
#'
#' @param gp GP model object
#' @param fold.col either a name of a column in the main table, or a vector along factor \code{fold.fact}.
#'		The column (or the supplied vector) must be a vector of integers from \code{1} to \code{N} (\code{N} being the number of folds),
#'		specifying the number of the cross-validation fold the given record belongs to.
#' @param fold.fact a factor along which the cross-validation folds (\code{fold.col}) are specified. Factor \code{"1"} means the folds are specified for the rows of the main table.
#'		Note that if the GP dimension is given by some real grouping factor (i.e. \code{gp$GP_factor != "1"}), then the \code{fold.fact} must be that factor.
#' @param pred.null optional predictions from the null model (\code{predict.lmFit(type = "terms")}). If these are available from the actual exact lmFitCV call,
#'		it is better to provide them this way. Otherwise the null model predictions will be calculated just by fitting all data as training, which will result in a slightly
#'		better null model (and a slightly lower pseudo-R2 statistics then).
#' @param lmFit.options list of options to be passed to \code{\link{lmFit}} when fitting the intercept-only null model. Only used when \code{pred.null = NULL}.
#' @param lmFit.pred.options list of options to be passed to the \code{predict.lmFit} method when predicting from the null model. Only used when \code{pred.null = NULL}.
#' @param hyperpar (optional) lists of hyperparameter values, as returned by \code{gpHyperparList()}; default is to use the hyperparameters from the \code{gp} object.
#' @param chunked logical, passed to \code{\link{gpLGOpred}}; use dense fold blocks? This currently requires diagonal \code{W}.
#'
#' @returns the gp model object with approximate LGO-CV predictions and statistics in \code{gp$fit$LGOCV}.
#' @export
gpLGO <- function(gp, fold.col, fold.fact = "1",
	pred.null = NULL,
	lmFit.options = list(lik.hyperpar = "fix"),
	lmFit.pred.options = list(type = "terms"),
	hyperpar = gpHyperparList(gp),
	chunked = FALSE)
{
	args <- list(fold.col = fold.col, fold.fact = fold.fact, chunked = chunked)
	if (!is.null(lmFit.options)) {
		if (any(c("gp", "formula", "data") %in% names(lmFit.options)))
			stop("lmFit.options must not contain gp, formula, or data argument")
	}

	if (is.null(pred.null)) { # get null model predictions
		pred.null <- gpNullModelPred(gp, lmFit.options, lmFit.pred.options) 
			# we could use gpNullModelCVPred() instead here, which is more honest and gives slightly worse predictions
			# but now I think that because that this LGO-CV "cheats" a bit in the sense that it is given the hyperparameters,
			# it is reasonable that the NULL model "cheats" a bit too :)
	}

	lgo.pred <- gpLGOpred(gp, fold.col = fold.col, fold.fact = fold.fact, chunked = chunked)

	mstart(id = "LGO_pred_dens")
	LGOev <- pred_dens_logit__int(gp, pred = lgo.pred)
	cat("predictive density calculation took ")
	mstop(id = "LGO_pred_dens")

	pred <- as.matrix(data.frame(f = as.numeric(lgo.pred$f)))

	pred <- cbind(pred, f_SE = sqrt(diag(lgo.pred$cov)))

	pred <- gpPredictFromLatent(gp = gp, pred = pred, data = gp$data, type = "terms",
		hyperpar = hyperpar, se.fit = TRUE, cov.fit = TRUE,
		pred.cov = lgo.pred$cov)

	gp$fit$LGOCV <- list(
		.pkg.version = pkg_build_info(),
		args = args,
		pred = pred
	)
	gp$fit$LGOCV$stats <- gp$lik$predPerf(data = gp$data, pred = as.data.frame(pred$pred), pred.null = as.data.frame(pred.null))
	gp$fit$LGOCV$stats$NLPD <- LGOev$value
	gp
}

#' Calculate predictions of a null model (using the whole training dataset)
#' @param gp GP model object
#' @param lmFit.options list of options to be passed to \code{\link{lmFit}} when fitting the intercept-only null model.
#' @param lmFit.pred.options list of options to be passed to the \code{predict.lmFit} method when predicting from the null model.
#' @export
#
# maybe this function is not so necessary because one can call lmFit(gp, formula = ~1) directly... but it is maybe some reminder :)
gpNullModelPred <- function (gp, 
	lmFit.options = list(lik.hyperpar = "fix"),
	lmFit.pred.options = list(type = "terms"))
{
	if (!is.null(lmFit.options)) {
		if (any(c("gp", "formula", "data") %in% names(lmFit.options)))
			stop("lmFit.options must not contain gp, formula, or data argument")
	}

	nullFit.args <- lmFit.options
	nullFit.args$gp <- NULL
	nullFit.args$formula <- NULL
	nullFit.args$data <- NULL
	nullm <- do.call(function(...) lmFit(gp, formula = ~1, data = gp$data, ...), nullFit.args)
	pred.null <- do.call(function(...) predict(nullm, newdata = gp$data, ...), lmFit.pred.options)
}

#' Calculate cross-validated predictions of a null model
#' @param gp GP model object
#' @param fold.col either a name of a column in the main table, or a vector along factor \code{fold.fact}.
#'		The column (or the supplied vector) must be a vector of integers from \code{1} to \code{N} (\code{N} being the number of folds),
#'		specifying the number of the cross-validation fold the given record belongs to.
#' @param fold.fact a factor along which the cross-validation folds (\code{fold.col}) are specified. Factor \code{"1"} means the folds are specified for the rows of the main table.
#'		Note that if the GP dimension is given by some real grouping factor (i.e. \code{gp$GP_factor != "1"}), then the \code{fold.fact} must be that factor.
#' @param lmFit.options list of options to be passed to \code{\link{lmFit}} when fitting the intercept-only null model.
#' @param lmFit.pred.options list of options to be passed to the \code{predict.lmFit} method when predicting from the null model.
#' @export
#
# maybe this function is not so necessary because one can call lmFitCV(gp, formula = ~1) directly... but it is maybe some reminder :)
gpNullModelCVPred <- function (gp, fold.col, fold.fact = "1", 
	lmFit.options = list(lik.hyperpar = "fix"),
	lmFit.pred.options = list(type = "terms"))
{
	if (!is.null(lmFit.options)) {
		if (any(c("gp", "formula", "data") %in% names(lmFit.options)))
			stop("lmFit.options must not contain gp, formula, or data argument")
	}

	nullFit.args <- lmFit.options
	nullFit.args$gp <- NULL
	nullFit.args$formula <- NULL
	nullFit.args$data <- NULL
	nullmCV <- do.call(function(...) lmFitCV(gp, formula = ~1, data = gp$data, fold.col = fold.col, fold.fact = fold.fact, pred.options = lmFit.pred.options, ...), nullFit.args)
	nullmCV$fitCV$predCV
}

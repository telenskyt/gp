
# derivative of log likelihood given f w.r.t f (returns vector)
d1 <- function (gp, f, data = gp$data, hyperpar)
{
	#mstart(id = "MakeTape", mem_precise = TRUE)
	F <- MakeTape(function(f) {
		par <- gpGetParForLikTemplate(gp, f, data, hyperpar)
		gp$lik$nll(data, par)
	}, numeric(gp$GP_size))	
		# cmb wrapper not needed here in this case
	#mstop(id = "MakeTape")

	res <- drop(F$jacobian(f))

	if (!is.numeric(res) || !all(is.finite(res)))
		stop("first derivative of the user defined likelihood (lik parameter to gp()) is not numeric: ", res)
	if (length(res) != gp$GP_size)
		stop("length of the first derivative the of user defined likelihood (lik parameter to gp()) is ", length(res), ", should be ", gp$GP_size)
	-res	
}

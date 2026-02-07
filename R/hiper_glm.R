#'Hiper GLM
#'
#' Fits a generalized linear model
#'
#' @param design design matrix
#' @param outcome response vector
#' @param option pseudo-inverse or optim, specify beta computation option
#' @export
hiper_glm <- function(design, outcome, option='pseudo-inverse'){
  #warning('hiper glm is not implemented yet')
  if (option=='pseudo-inverse'){
    XtX <- crossprod(design)
    Xty <- crossprod(design, outcome)
    R <- chol(XtX)
    z <- solve(t(R), Xty)
    beta_hat <- solve(R, z)
  } else if( option=='optim' ){
    p <- ncol(design)
    beta_init <- matrix( rep(0, p), ncol=1 )   # initial guess
    fit <- optim(
      par = beta_init,
      fn = neg_log_likelihood,
      gr = neg_log_likelihood_derivative,
      design = design,
      outcome = outcome,
      var.noise = 1,
      method = "BFGS"
    )
    beta_hat <- matrix(fit$par,ncol=1)
  } else{
    warning('option should be either pseudo-inverse or optim')
    out <- list()
    return(out)
  }
  out <- list()
  out$coef = beta_hat
  class(out) <- 'hiperglm'
  return(out)
}

#' @export
neg_log_likelihood <- function(beta, design, outcome, var.noise=1){
  return(-sum(-0.5*(outcome-design%*%beta)^2/var.noise^2) )
}

#' @export
neg_log_likelihood_derivative <- function(beta, design, outcome, var.noise=1){
  return( - t(outcome-design%*%beta) %*% design / var.noise^2 )
}


#' @export
approx_grad <- function(func, x, design, outcome, var.noise = 1, dx = .Machine$double.eps^(1/3)) {
  numerical_grad <- rep(0, length(x))
  # Fill in
  for(i in 1:length(x)){
    dist = rep(0,length(x))
    dist[i] = dx
    numerical_grad[i] = (func(x+dist,design, outcome, var.noise)-func(x, design, outcome, var.noise)) / dx
  }
  return(numerical_grad)
}



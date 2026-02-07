#' @export
are_all_close <- function(v, w, abs_tol = 1e-6, rel_tol = 1e-6) {
  abs_diff <- abs(v - w)
  are_all_within_atol <- all(abs_diff < abs_tol)
  are_all_within_rtol <- all(abs_diff < rel_tol * pmax(abs(v), abs(w)))
  return(are_all_within_atol && are_all_within_rtol)
}

#' @export
simulate_data <- function(
    n_obs, n_pred, model = "linear", intercept = NULL,
    coef_true = NULL, design = NULL, seed = NULL, signal_to_noise = 0.1
) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  if (is.null(coef_true)) {
    coef_true <- rnorm(n_pred, sd = 1 / sqrt(n_pred))
  }
  if (is.null(design)) {
    design <- matrix(rnorm(n_obs * n_pred), nrow = n_obs, ncol = n_pred)
  }
  if (!is.null(intercept)) {
    if (!is.numeric(intercept)) {
      stop("The intercept argument must be numeric.")
    }
    coef_true <- c(intercept, coef_true)
    design <- cbind(rep(1, n_obs), design)
  }
  expected_mean <- as.vector(design %*% coef_true)
  noise_magnitude <- sqrt(var(expected_mean) / signal_to_noise^2)
  noise <- noise_magnitude * rnorm(n_obs)
  outcome <- expected_mean + noise
  return(list(design = design, outcome = outcome, coef_true = coef_true))
}


#out = simulate_data(n_obs=100, n_pred=3, model = "linear", intercept = NULL,coef_true = NULL, design = NULL, seed = NULL, signal_to_noise = 0.1)


#' @export
test_q3 <- function(){
  print('are_all_close(c(1,2,3),c(1+1e-7,2,3))')
  print(are_all_close(c(1,2,3),c(1+1e-7,2,3)))
  #false, but abs error < 1e-6
  print('are_all_close(c(1e-10,2e-10,3e-10),c(1e-10+1e-7,2e-10,3e-10))')
  print(are_all_close(c(1e-10,2e-10,3e-10),c(1e-10+1e-7,2e-10,3e-10)))
  #false, because abs error > 1e-6
  print('are_all_close(c(1,2,3),c(1+1e-5,2,3))')
  print(are_all_close(c(1,2,3),c(1+1e-5,2,3)))
}



#' @export
test_hiper_options <- function(seed=2026, n_obs=1000, n_pred=5, signal_to_noise=0.01){
  set.seed(2026)
  sim_list = simulate_data(n_obs=n_obs, n_pred=n_pred, signal_to_noise = signal_to_noise)
  coef_pseudo = coef( hiper_glm( design=sim_list$design, outcome=sim_list$outcome, option='pseudo-inverse') )
  coef_optim = coef( hiper_glm( design=sim_list$design, outcome=sim_list$outcome, option='optim') )
  coef_true = sim_list$coef_true
  print('pseudo-inverse')
  print(coef_pseudo, digits = 10)
  print('optim')
  print(coef_optim, digits = 10)
}

#' @export
test_one_case <- function(){
  test_hiper_options(seed=2026, n_obs=1000, n_pred=5, signal_to_noise=0.01)
}

#' @export
#test derivative
#they are close
test_derivative <- function(){
  set.seed(2026)
  sim_list = simulate_data(n_obs=200, n_pred=2, signal_to_noise = 0.01)
  print('Direct Compute')
  print( neg_log_likelihood_derivative( matrix(c(0.3,0.4)), design=sim_list$design, sim_list$outcome  ) )
  print('Finite element')
  print( approx_grad(neg_log_likelihood, matrix(c(0.3,0.4)),design=sim_list$design, sim_list$outcome,1, 1e-5) )
}

print('------------------------------------------------------------------------')
print('test are all close')
test_q3()
print('------------------------------------------------------------------------')
print('test betas from two option')
test_one_case()
print('------------------------------------------------------------------------')
print('test derivative from direct compute/finite element')
test_derivative()

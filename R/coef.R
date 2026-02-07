#' @method coef hiperglm
#' @export
coef.hiperglm <- function(out){
  return(out$coef)
}

#' @method vcov hiperglm
#' @export
vcov.hiperglm <- function(out){
  warning('vcov not implemented')
}

#' @method print hiperglm
#' @export
print.hiperglm <- function(out){
  print(out$coef)
}

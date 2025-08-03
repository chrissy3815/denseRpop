#' Calculate the density-dependent scaling factor D
#'
#' @param N A numeric vector of one or more population density values for which
#'   to calculate the scaling factor.
#' @param params A list of named parameters depending on the functional form of
#'   density dependence. See details for required named parameters for the
#'   available functional forms.
#' @param DDfunc A string indicating the functional form of density dependence.
#'   See details for available forms.
#'
#' @returns A numeric vector of the same length as N.
#' @export
#'
#' @examples
#' # default functional form: negative exponential (Ricker model)
#' calc_Dfactor(50, params=list(b=0.4))
#'
#' # Logistic equation with specified carrying capacity
#' calc_Dfactor(80, params=list(K=100), DDfunc='logistic')
#'
#' # Example of calculating scaling factors at multiple population sizes
#' Nvals<- seq(0,100,10)
#' calc_Dfactor(Nvals, params=list(b=0.1))
#'
calc_Dfactor<- function(N, params=NULL, DDfunc="Ricker"){
  if (is.null(params)){
    stop("No parameters provided for density-dependent scaling.")
  }

  # Exponential:
  if (DDfunc %in% c("Exponential", "exponential", "Ricker", "ricker")){
    if (is.null(params$b)){
      warning("No b parameter provided for Ricker function - assuming D_factor=exp(-N).")
      params$b<-1
    }
    D_factor<- exp(-params$b*N)
  }

  # Beverton-Holt
  if (DDfunc %in% c("Beverton-Holt", "beverton-holt")){
    if (is.null(params$b)){
      warning("No b parameter provided for Beverton-Holt function - assuming D_factor=1/(1+N).")
      params$b<-1
    }
    D_factor<- 1/(1+params$b*N)
  }

  # Logistic
  if (DDfunc %in% c("Logistic", "logistic")){
    if (is.null(params$K)){
      warning("No K parameter provided for logistic equation - assuming D_factor=1-N/100.")
      params$K<- 100
    }
    D_factor<- 1-N/params$K
  }

  # Theta-logistic
  if (DDfunc %in% c("Theta-logistic", "theta-logistic")){
    if (is.null(params$K)){
      warning("No K parameter provided for logistic equation - assuming K=100.")
      params$K<- 100
    }
    if (is.null(params$theta)){
      warning("No theta parameter provided for logistic equation - assuming theta=1.")
      params$theta<- 1
    }
    D_factor<- 1-(N/params$K)^params$theta
  }

  # Peregrine falcon logistic model
  if (DDfunc == "falcon"){
    D_factor<- exp(params$x0 + params$x1*N)/(1+exp(params$x0 + params$x1*N))
  }

  return(D_factor)
}

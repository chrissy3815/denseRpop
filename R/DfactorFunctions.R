# Functions for calculating and applying the D factor approach

#' Calculate the density-dependent scaling factor D.
#'
#' `calc_Dfactor` returns a single value for the density-dependent scaling
#' factor \eqn{D}{D}. In the D-factor scaling framework, the value of a given
#' vital rate or matrix element \eqn{\alpha}{a} at a specified population
#' density \eqn{N}{N} is given by \deqn{\alpha(N)=D*\alpha(N=0)}{a(N)=D*a(N=0)}
#' Multiple functional forms for density dependence are supported: logistic,
#' Ricker (negative exponential), Beverton-Holt, and theta-logistic. There is
#' also a bespoke function included for the logistic probability of
#' transitioning from a non-breeder to a breeder class, which comes from a study
#' of peregrine falcons (ADD CITATION).
#'
#' @section Density dependence functional forms:
#' * Logistic: The scaling factor \eqn{D}{D} is calculated as
#'   \deqn{D=1-\frac{N}{K}}{D=1-(N/K)} If `DDfunc='logistic'`, then `params`
#'   must be a list containing the parameter `K`.
#' * Ricker (also referred to as Exponential or Negative exponential): The
#'   scaling factor \eqn{D}{D} is calculated as \deqn{D=\exp(-bN)}{D=exp(-bN)}
#'   If `DDfunc='ricker'` or `DDfunc='exponential'`, then `params` must be a
#'   list containing the parameter `b`.
#' * Beverton-Holt: The scaling factor \eqn{D}{D} is calculated as
#'   \deqn{D=\frac{1}{1+bN}}{D=1/(1+bN)} If `DDfunc='beverton-holt'`, then
#'   `params` must be a list containing the parameter `b` (any other list items
#'   will be ignored).
#' * Theta-logistic: The scaling factor \eqn{D}{D} is calculated as
#'   \deqn{D=1-(\frac{N}{K})^\theta}{D=1-(N/K)^(theta)}. If
#'   `DDfunc='theta-logistic'`, then `params` must be a list containing the
#'   parameter `K` and the parameter `theta`.
#'
#' @param N A numeric vector of one or more population density values for which
#'   to calculate the scaling factor.
#' @param params A list of named parameters depending on the functional form of
#'   density dependence. Any additional parameters in the list will be ignored.
#'   See details for required named parameters for the available functional
#'   forms.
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

  # Logistic function for the probability of transitioning into the reproductive class
  # (generalization of the peregrine falcon example)
  if (DDfunc == "log_pb"){
    D_factor<- exp(params$x0 + params$x1*N)/(1+exp(params$x0 + params$x1*N))
  }

  return(D_factor)
}

#' Apply the density-dependent scaling factor (D) to a separable MPM.
#'
#' `apply_Dfactor` returns the matrix \eqn{A}{A} as scaled at a particular value
#' of population density \eqn{N}{N} using the D-factor scaling approach and
#' (optional) environmental stochasticity. In the D-factor scaling framework,
#' the value of a given vital rate or matrix element \eqn{\alpha}{a} at a
#' specified population density \eqn{N}{N} is given by
#' \deqn{\alpha(N)=D*\alpha(N=0)}{a(N)=D*a(N=0)} `apply_Dfactor` calls
#' `calc_Dfactor` for the user-specified functional form of density dependence,
#' and then applies that scaling factor to the user-specified portion of the
#' projection matrix \eqn{A=U+F}. Multiple functional forms for density
#' dependence are supported: logistic, Ricker (negative exponential),
#' Beverton-Holt, and theta-logistic. There is also a bespoke function included
#' for the logistic probability of transitioning from a non-breeder to a breeder
#' class, which comes from a study of peregrine falcons (ADD CITATION).
#'
#' @section Density dependence functional forms:
#'
#' * Logistic: The scaling factor \eqn{D}{D} is calculated as
#'   \deqn{D=1-\frac{N}{K}}{D=1-(N/K)} If `DDfunc='logistic'`, then `params`
#'   must be a list containing the parameter `K`.
#' * Ricker (also referred to as Exponential or Negative exponential): The
#'   scaling factor \eqn{D}{D} is calculated as \deqn{D=\exp(-bN)}{D=exp(-bN)}
#'   If `DDfunc='ricker'` or `DDfunc='exponential'`, then `params` must be a
#'   list containing the parameter `b`.
#' * Beverton-Holt: The scaling factor \eqn{D}{D} is calculated as
#'   \deqn{D=\frac{1}{1+bN}}{D=1/(1+bN)} If `DDfunc='beverton-holt'`, then
#'   `params` must be a list containing the parameter `b` (any other list items
#'   will be ignored).
#' * Theta-logistic: The scaling factor \eqn{D}{D} is calculated as
#'   \deqn{D=1-(\frac{N}{K})^\theta}{D=1-(N/K)^(theta)}. If
#'   `DDfunc='theta-logistic'`, then `params` must be a list containing the
#'   parameter `K` and the parameter `theta`.
#'
#' @section Methods of applying density dependence:
#'
#'   The "method" of applying density dependence provides several options for
#'   simple ways to specify which elements of the population projection matrix
#'   are subject to density dependence:
#' * `matrix` will apply the scaling factor to the entire matrix
#'   \eqn{A=U+F}{A=U+F}
#' * `fertility` will apply the scaling factor only to the fertility transitions (`Fmat`)
#' * `survival` will apply the scaling factor only to the survival/growth
#'   transitions (`Umat`)
#' * `repro_trans` will apply the scaling factor specifically to the transition
#'   from non-breeding class to the breeding class. This option is currently
#'   hard-wired to apply to the elements `[3,3]` and `[4,3]` based on the
#'   peregrine falcon study.
#' * `element` will apply the scaling factor to a single matrix element, which
#'   must be identified with the input argument `matelem`.
#'
#'
#' @param Fmat The submatrix containing reproductive transitions, as
#'   observed/expected at low density. The adult stages will be inferred as the
#'   stages with non-zero column sums in this matrix.
#' @param Umat The submatrix containing transitions among states for individuals
#'   that survive from one time step to the next, as observed/expected at low
#'   density.
#' @param N The current density of individuals in the population.
#' @param DDfunc A string indicating the functional form of density dependence.
#'   See details for available forms.
#' @param DDparams A list of named parameters depending on the functional form
#'   of density dependence. See details for required named parameters for the
#'   available functional forms.
#' @param DDmethod A string indicating how the scaling factor (\eqn{D}{D})
#'   should be applied. See details for available methods.
#' @param matelem The index of the single matrix element to which density
#'   dependence should be applied, given as the single integer index or the
#'   `[i,j]` index. If `DDmethod` is anything other than `'element'`, then this
#'   argument is ignored.
#' @param env.params A list containing the mean and standard deviation (sd) of
#'   environmental noise. If provided, environmental noise will be generated as
#'   a random number from the Gaussian distribution with the mean and sd as
#'   provided by this input argument.
#' @param env.method A string indicating how environmental noise should be
#'   applied to the population projection matrix. Note that currently, only
#'   `env.method='matrix'` is supported.
#'
#' @returns A population projection matrix scaled by population density and
#'   (optionally) environmental stochasticity.
#' @importFrom stats rnorm
#' @export
#'
#' @examples
#' # example matrices with 3 stages:
#' Fmat<- matrix(0, ncol=3, nrow=3)
#' Umat<- matrix(0, ncol=3, nrow=3)
#' Fmat[1,]<- c(0,1,3)
#' diag(Umat[-1,])<- c(0.4, 0.6)
#' Umat[3,3]<- 0.8
#'
#' # Apply D factor with logistic function applied to whole matrix:
#' Amat_N<- apply_Dfactor(Fmat, Umat, N=100, DDfunc='logistic',
#'                        DDparams=list(K=150), DDmethod='matrix')
#'
apply_Dfactor<- function(Fmat, Umat, N, DDfunc, DDparams, DDmethod='matrix',
                         matelem=NULL, env.params=NULL, env.method=NULL){

  Amat<- Fmat + Umat
  Dfactor<- calc_Dfactor(N, DDparams, DDfunc)
  # if (Dfactor<0){
  #   Dfactor<- 0
  # }

  if (is.null(env.params) & is.null(env.method)){
    # Apply the DD parameter to the whole matrix:
    if (DDmethod=="matrix"){
      eye<- diag(1, nrow=nrow(Amat), ncol=ncol(Amat))
      #Amat_N<- Dfactor*(Amat-eye)+eye
      Amat_N<- Dfactor*Amat
    } else if (DDmethod=='survival'){
      Umat_N<- Dfactor*(Umat)
      Amat_N<- Fmat + Umat_N
    } else if (DDmethod=='fertility'){
      Fmat_N<- Dfactor*Fmat
      Amat_N<- Fmat_N + Umat
    } else if (DDmethod=='falcon'){
      Amat_N<- Amat
      Amat_N[c(1,4),3]<- Dfactor*Amat[c(1,4),3]
      Amat_N[3,3]<- (1-Dfactor)*Amat[3,3]
    } else if (DDmethod=='reprotrans'){ # for now, this is identical to the falcons. Need to generalize!
      Amat_N<- Amat
      Dfactor_0<- calc_Dfactor(0, DDparams, DDfunc)
      Amat_N[c(1,4),3]<- (Dfactor/Dfactor_0)*Amat[c(1,4),3]
      Amat_N[3,3]<- (1-Dfactor)/(1-Dfactor_0)*Amat[3,3]
    } else if (DDmethod=='element'){
      if (is.null(matelem)){
        stop("You have specificed that density dependence should apply only to a
           specific matrix element, but you have not specified which one.
           Provide the [i,j] row and column indices to scale particular matrix
           elements, or choose a different method.")
      }
      Amat_N<- Amat
      Amat_N[matelem]<- Dfactor*Amat_N[matelem]
    }
  } else {
    if (is.null(env.params) | is.null(env.method)){
      stop("You have specified only environmental parameters or an environmental
           method, but both are needed.")
    }
    if (is.null(env.params$sd)){
      warning("No standard deviation specified for the environmental effect, assuming sd=0.1.")
      env.params$sd<- 0.1
    }
    if (is.null(env.params$mean)){
      warning("No mean value specified for the environmental effect, assuming mean=0.")
      env.params$mean<- 0
    }
    if (env.method=='matrix'){
      eye<- diag(1, nrow=nrow(Amat), ncol=ncol(Amat))
      this_env<- stats::rnorm(1, mean=env.params$mean, sd=env.params$sd)
      # Apply the DD parameter and environmental stochasticity to the whole matrix:
      if (DDmethod=="matrix"){
        Amat_N<- Dfactor*(Amat-eye)+eye
      } else if (DDmethod=='survival'){
        # Apply DD only to survival, and then environmental stochasticity to the
        # whole matrix.
        Umat_N<- Dfactor*(Umat)
        Amat_N<- Fmat + Umat_N
      } else if (DDmethod=='fertility'){
        Fmat_N<- Dfactor*Fmat
        Amat_N<- Fmat_N + Umat
      } else if (DDmethod=='element'){
        if (is.null(matelem)){
          stop("You have specificed that density dependence should apply only to a
           specific matrix element, but you have not specified which one.
           Provide the [i,j] row and column indices to scale particular matrix
           elements, or choose a different method.")
        }
        Amat_N<- Amat
        Amat_N[matelem]<- Dfactor*Amat_N[matelem]
      }

      # Add the environmental stochasticity:
      Amat_N<- Amat_N + this_env*eye

    } else {
      stop("The only method currently defined for applying environmental stochasticity is 'matrix'.")
    }
  }

  return(Amat_N)

}

## Functions to project a population using our very general approach to density
## dependence using the Dfactor framework


#' Simulate a population trajectory with density dependence
#'
#' This function applies the D-factor scaling framework to simulate a population
#' trajectory with density dependence. In the D-factor scaling framework, the
#' value of a given vital rate or matrix element \eqn{\alpha}{a} at a specified
#' population density \eqn{N}{N} is given by
#' \deqn{\alpha(N)=D*\alpha(N=0)}{a(N)=D*a(N=0)} The function takes a single set
#' of low-density vital rates in the form of a reproduction matrix (`Fmat`) and
#' transition matrix (Umatrix) and projects using the chosen density-dependent
#' function and scaling method.  Multiple functional forms for density
#' dependence are supported: logistic, Ricker (negative exponential),
#' Beverton-Holt, and theta-logistic.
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
#' @param Fmat The submatrix containing reproductive transitions, as
#'   observed/expected at low density. The adult stages will be inferred as the
#'   stages with non-zero column sums in this matrix.
#' @param Umat The submatrix containing transitions among states for individuals
#'   that survive from one time step to the next, as observed/expected at low
#'   density.
#' @param vector A vector of counts or abundances indicating the initial state
#'   of the population.
#' @param time An integer specifying the maximum number of time steps
#'   (iterations) that the population will be projected. Note that the output
#'   projection may be shorter if the population goes extinct or if the
#'   density-dependent scaling would return unrealistic values (i.e., negative
#'   abundance of any stage).
#' @param return.vec A logical specifying whether the output should include the
#'   population vector at each time step of the projection.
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
#' @param ismemberN A vector containing the indices of the population classes
#'   that contribute to density dependence. For example, if the population is
#'   classified into 5 size classes and individuals in classes 4 and 5 compete
#'   with each other (and therefore individuals in classes 1-3 do not contribute
#'   to density effects), then the user would specify `ismemberN=c(4,5)`.
#'
#' @returns A list containing a vector of population size (`pop`), a
#'   \eqn{s\times t}{s-x-t} (where \eqn{s}{s} is the number of stages) matrix of
#'   population vectors at each time step \eqn{t}{t} (`vec`), and the projection
#'   matrix \eqn{A}{A} for the final time step of the simulation (`mat`).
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
#' # simple starting vector: 1 individual in each stage:
#' startvec<- rep(1, ncol(Umat))
#'
#' # Run a simple projection using logistic density dependence
#' example_sim<- project_Dfactor(Fmat, Umat, vector=startvec, time=30,
#'                               DDfunc='logistic', DDparams=list(K=100))
#'
#' # Line plot:
#' plot(example_sim$pop, type='l', lwd=2, xlab='Time', ylab='Population size')
project_Dfactor<- function(Fmat, Umat, vector=NULL, time=100, return.vec=TRUE,
                           DDfunc="Ricker", DDparams=NULL, DDmethod='matrix',
                           matelem=NULL, ismemberN=NULL){

  # Check that the Fmatrix and Umatrix are the same dimensions
  if (sum(dim(Fmat)==dim(Umat))!=2){
    stop("Reproductive (Fmat) and survival/growth transition (Umat) matrices
         must have the same dimensions.")
  }

  # Make the A matrix:
  Amat<- Fmat+Umat
  order <- dim(Amat)[1]

  # For the DD part of this function:
  if (is.null(DDparams)){
    stop("You must provide the parameters that match your selected function for density-dependent reproduction.")
  }

  # Stage names:
  stagenames <- dimnames(Fmat)[[2]]
  if (is.null(stagenames)){
    stagenames <- paste("S", as.character(1:order), sep = "")
  }

  # Which classes of the population contribute to the count of N?
  if (DDfunc=="log_pb" & is.null(ismemberN)){
    ismemberN<- 4
  }
  else if (is.null(ismemberN)){
    ismemberN<- 1:length(stagenames)
  }

  # Initialize an output object:
  out<- list(pop=vector(), vec=matrix(), mat=matrix())

  # Initial vector:
  if (is.null(vector)){
    n0<- rep(1/order, order)
  } else{
    n0 <- vector
  }

  # Initialize the output for population vector:
  Vec <- matrix(0, ncol = order, nrow = time + 1)
  Pop <- rep(NA, (time + 1))
  dimnames(Vec)[[2]] <- stagenames
  dimnames(Vec)[[1]] <- 1:(time+1)
  Vec[1, ] <- n0
  Pop[1] <- sum(n0)
  for (i in 1:time) {
    thisN<- sum(Vec[i,ismemberN])
    thisAmat<- apply_Dfactor(Fmat, Umat, thisN, DDfunc, DDparams, DDmethod,
                             matelem)

    # If the projection matrix has any negative values in it, stop iterating but
    # return the projection up until this point.
    if (sum(thisAmat<0)>0){
      warning(paste("Projection stopped at time step", i, "because the density-dependent projection matrix has negative values."))
      break
    }

    Vec[(i + 1), ] <- thisAmat %*% Vec[i, ]
    Pop[i + 1] <- sum(Vec[(i + 1), ])

  }

  if (is.null(dim(Pop)))
    dim(Pop) <- time + 1
  out$pop <- Pop
  if (return.vec)
    out$vec <- Vec
  out$mat <- thisAmat

  return(out)

}

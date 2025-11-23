## Functions for generating initial vectors, etc.

#' Calculate an initial population vector with a specified number of adults
#'
#' @param Fmat The submatrix containing reproductive transitions. The adult
#'   stages will be inferred as the stages with non-zero column sums in this
#'   matrix.
#' @param Umat The submatrix containing transitions among states for individuals
#'   that survive from one time step to the next.
#' @param n_adults The number of adults in the intial vector.
#' @param method Method for generating the population distribution. Either 'ssd'
#'   or 'random'. For 'ssd', the stable stage distribution is calculated as the
#'   leading right eigenvector of `Amat=Fmat+Umat`. For 'random', the initial
#'   distribution is generated with `s` random draws from a gamma distribution
#'   with a shape parameter of 1, where `s` is the number of stages (matrix
#'   dimension).
#'
#' @returns A vector of initial population abundance, with the sum over the
#'   adult stages equal to the input `n_adults`.
#' @importFrom stats rgamma
#' @export
#'
#'
#' @examples
#' # example matrices with 3 stages:
#' Fmat<- matrix(0, ncol=3, nrow=3)
#' Umat<- matrix(0, ncol=3, nrow=3)
#' Fmat[1,]<- c(0,1,3)
#' diag(Umat[-1,])<- c(0.4, 0.6)
#' Umat[3,3]<- 0.8
#'
#' # Calculate a starting population of 15 adults that matches the stable distribution
#' ssd_init<- calc_initvec(Fmat, Umat, 15, method='ssd')
#'
#' # Calculate a starting population of 15 adults with a random distribution
#' rand_init<- calc_initvec(Fmat, Umat, 15, method='random')
#'
calc_initvec<- function(Fmat, Umat, n_adults, method='ssd'){
  # Two possible methods: random and stable stage distribution.

  # Check that Fmat and Umat are the same dimensions and both square
  if (dim(Fmat)[1] != dim(Umat)[1] | dim(Fmat)[2] != dim(Umat)[2]){
    stop("Fmat and Umat must have the same dimensions.")
  }
  if (dim(Fmat)[1]!=dim(Fmat)[2] | dim(Umat)[1]!=dim(Umat)[2]){
    stop("Fmat and Umat must both be square matrices.")
  }

  # For stable stage distribution:
  if (method=='ssd'){
    Amat<- Fmat + Umat
    eigz<- eigen(Amat)
    I<- which(Re(eigz$values) == max(Re(eigz$values)))
    distvec<- Re(eigz$vectors[,I])
    distvec<- distvec/sum(distvec)
  } else if (method=='random'){
    mdim<- dim(Fmat)[1]
    distvec<- stats::rgamma(mdim, rep(1,mdim))
    distvec<- distvec/sum(distvec)
  } else {
    stop('You have not specified a valid method to calculate the initial vector.
         The function is defined only for the stable stage distribution
         (method="ssd") or a random distribution (method="random")')
  }

  # Identify the stages that correspond to adults (reproductively active):
  repro_active<- (colSums(Fmat)>0)
  scale_val<- sum(distvec[repro_active])

  initVec<- distvec*(n_adults/scale_val)
  return(initVec)
}

#' Generate pseudo-random variables from the generalised occupancy distribution
#'
#' \code{rocc} returns pseudo-random variables from the distribution.
#'
#' This function generates pseudo-random variables from the generalised occupancy distribution.
#' Further details on the distribution can be found in the following paper:
#'
#' O'Neill, B. (2026) The generalised occupancy distribution and "spillage" distribution for bins of arbitrary capacity.
#'
#' @usage \code{rocc(n, size, space, capacity = 1, prob = 1)}
#' @param n Number of pseudo-random variables to generate
#' @param size The size parameter for the generalised occupancy distribution (number of balls)
#' @param space The space parameter for the generalised occupancy distribution (number of bins)
#' @param capacity The capacity parameter for the generalised distribution (capacity of the bins)
#' @param prob The probability parameter for the generalised occupancy distribution (probability of ball occupying its bin)
#' @return If all inputs are correctly specified (i.e., parameters are in allowable range) then the output will be
#' a vector of pseudo-random values from the distribution

rocc <- function(n, size, space, capacity = 1, prob = 1) {

  #Get maximum allowable integer
  MAXINT <- .Machine$integer.max
  
  #Check input n
  if (!is.vector(n))                       stop('Error: Input n should be a vector')
  if (!is.numeric(n))                      stop('Error: Input n should be a numeric vector')
  if (length(n) != 1)                      stop('Error: Input n should be a single numeric value')
  if (min(n) < 0)                          stop('Error: Input n should be non-negative')
  if (as.integer(n) != n)                  stop('Error: Input n should be a whole number')
  N <- n
  
  #Check input size
  if (!is.vector(size))                    stop('Error: Input size should be a vector')
  if (!is.numeric(size))                   stop('Error: Input size should be a numeric vector')
  if (length(size) != 1)                   stop('Error: Input size should be a single numeric value')
  if (as.integer(size) != size)            stop('Error: Input size should be an integer')
  if (min(size) < 0)                       stop('Error: Input size should be a non-negative integer')
  if (max(size) > MAXINT)                  stop('Error: Input size cannot be larger than .Machine$integer.max')
  
  #Check input space
  if (!is.vector(space))                   stop('Error: Input space should be a vector')
  if (!is.numeric(space))                  stop('Error: Input space should be a numeric vector')
  if (length(space) != 1)                  stop('Error: Input space should be a single numeric value')
  if (space != Inf) {
    if (as.integer(space) != space)        stop('Error: Input space should be an integer')
    if (min(space) < 1)                    stop('Error: Input space should be a positive integer')
    if (max(space) > MAXINT)               stop('Error: Input space cannot be larger than .Machine$integer.max (unless it is Inf)') }
  
  #Check input capacity
  if (!is.vector(capacity))                stop('Error: Input capacity should be a vector')
  if (!is.numeric(capacity))               stop('Error: Input capacity should be a numeric vector')
  if (length(capacity) != 1)               stop('Error: Input capacity should be a single numeric value')
  if (as.integer(capacity) != capacity)    stop('Error: Input capacity should be an integer')
  if (min(capacity) < 1)                   stop('Error: Input capacity should be a positive integer')
  if (max(capacity) > MAXINT)              stop('Error: Input capacity cannot be larger than .Machine$integer.max')
  
  #Check input prob 
  if (!is.vector(prob))                    stop('Error: Input prob should be a vector')
  if (!is.numeric(prob))                   stop('Error: Input prob should be a numeric vector')
  if (length(prob) != 1)                   stop('Error: Input prob should be a single numeric value')
  if (min(prob) < 0)                       stop('Error: Input prob must be a probability')
  if (max(prob) > 1)                       stop('Error: Input prob must be a probability')
  
  #######################################################################################################
  
  #Compute for trivial case where n = 0
  #In this case we have P(K = 0) = 1
  if (n == 0) { return(numeric(0)) }
  
  #Compute for trivial case where size = 0 or prob = 0
  #In this case we have P(K = 0) = 1
  if ((size == 0)|(prob == 0)) { return(rep(0, n)) }
  
  #######################################################################################################
  
  #Compute for special case where space = Inf
  #If capacity = 1 we have P(K = k) = Bin(n, prob)
  #If capacity > 1 we have P(K = k) = Indicator(k = 0)
  if (space == Inf) {
    if (capacity == 1) {
      OUT <- rbinom(N, size = size, prob = prob) }
    if (capacity > 1) {
      OUT <- rep(0, N) }
    return(OUT) }
  
  #######################################################################################################
  
  #Generate occupancy values through direct SRSWR
  #The number of effective balls is neff ~ Bin(size, prob)
  RAND <- rep(0, n)
  neff <- rbinom(n, size = size, prob = prob)
  for (i in 1:n) {
    XVALS   <- sample.int(space, size = neff[i], replace = TRUE)
    RAND[i] <- sum(table(XVALS) >= capacity) }
  
  #Return output
  RAND }

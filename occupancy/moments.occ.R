#' Moments of the generalised occupancy distribution
#'
#' \code{moments.occ} returns the moments of the distribution.
#'
#' This function computes moments of the generalised occupancy distribution.
#' Further details on the distribution can be found in the following paper:
#'
#' O'Neill, B. (2026) The generalised occupancy distribution and "spillage" distribution for bins of arbitrary capacity.
#'
#' @usage \code{moments.occ(size, space, capacity = 1, prob = 1, include.sd = FALSE)}
#' @param size The size parameter for the generalised occupancy distribution (number of balls)
#' @param space The space parameter for the generalised occupancy distribution (number of bins)
#' @param capacity The capacity parameter for the generalised distribution (capacity of the bins)
#' @param prob The probability parameter for the generalised occupancy distribution (probability of ball occupying its bin)
#' @param include.sd A logical value specifying whether to show the standard deviaion of the distribution
#' @return If all inputs are correctly specified (i.e., parameters are in allowable range) then the output will be
#' a list of the moments of the distribution

moments.occ <- function (size, space, capacity = 1, prob = 1, include.sd = FALSE) {

  #Get maximum allowable integer
  MAXINT <- .Machine$integer.max
  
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
  
  #Check input include.sd
  if (!is.vector(include.sd))              stop('Error: Input include.sd should be a vector')
  if (!is.logical(include.sd))             stop('Error: Input include.sd should be a logical vector')
  if (length(include.sd) != 1)             stop('Error: Input include.sd should be a single logical value')
  
  #######################################################################################################
  
  #Compute for trivial case where size = 0 or prob = 0
  #In this case we have P(K = 0) = 1
  if ((size == 0)|(prob == 0)) {
    
    #Set the moments
    #Use conventional skewness/kurtosis for point-mass
    MEAN <- 0
    VAR  <- 0
    SKEW <- 0
    KURT <- 3
    
    #Generate output
    if (include.sd) {
      OUT <- data.frame(mean = 0, var = 0, sd = 0, skew = 0, kurt = 0, excess.kurt = 0) } else {
      OUT <- data.frame(mean = 0, var = 0, skew = 0, kurt = 0, excess.kurt = 0) }
    OUT$mean <- MEAN
    OUT$var  <- VAR
    if (include.sd) { OUT$sd <- sqrt(VAR) }
    OUT$skew <- SKEW
    OUT$kurt <- KURT
    OUT$excess.kurt <- KURT - 3
    
    #Return output
    return(OUT) }
  
  #######################################################################################################
  
  #Compute for special case where space = Inf
  #If capacity = 1 we have P(K = k) = Bin(n, prob)
  #If capacity > 1 we have P(K = k) = Indicator(k = 0)
  if (space == Inf) {
    
    #Set the moments
    #Use conventional skewness/kurtosis for point-mass
    if (capacity == 1) {
      MEAN <- size*prob
      VAR  <- size*prob*(1-prob)
      SKEW <- (1-2*prob)/sqrt(VAR)
      KURT <- (1-6*prob*(1-prob))/VAR }
    if (capacity > 1) {
      MEAN <- 0
      VAR  <- 0
      SKEW <- 0
      KURT <- 3 }
    
    #Generate output
    if (include.sd) {
      OUT <- data.frame(mean = 0, var = 0, sd = 0, skew = 0, kurt = 0, excess.kurt = 0) } else {
      OUT <- data.frame(mean = 0, var = 0, skew = 0, kurt = 0, excess.kurt = 0) }
    OUT$mean <- MEAN
    OUT$var  <- VAR
    if (include.sd) { OUT$sd <- sqrt(VAR) }
    OUT$skew <- SKEW
    OUT$kurt <- KURT
    OUT$excess.kurt <- KURT - 3
    
    #Return output
    return(OUT) }
  
  #######################################################################################################
  
  #Set dimension names
  NAME.n <- sprintf('n[%s]', 0:size)
  NAME.k <- sprintf('k[%s]', 0:space)
  
  #Compute matrix of the r-associated Stirling numbers
  #This is called LOGS.UPPER
  LOGS.UPPER <- matrix(-Inf, nrow = size+1, ncol = space+1)
  rownames(LOGS.UPPER) <- NAME.n
  colnames(LOGS.UPPER) <- NAME.k
  
  #Compute the values
  LOGS.UPPER[1, 1] <- 0
  for (n in 1:size)  {
  for (k in 1:space) {
    TERM1U <- log(k) + LOGS.UPPER[n, k+1]
    if (n >= capacity) {
      TERM2U <- lchoose(n-1, capacity-1) + LOGS.UPPER[n-capacity+1, k] } else {
      TERM2U <- -Inf }
    LOGS.UPPER[n+1, k+1] <- matrixStats::logSumExp(c(TERM1U, TERM2U)) } }
  
  #Compute matrix of the S+ generalised Stirling numbers
  #This is called LOGS.PLUS
  LOGS.PLUS  <- matrix(-Inf, nrow = size+1, ncol = space+1)
  rownames(LOGS.PLUS) <- NAME.n
  colnames(LOGS.PLUS) <- NAME.k
  LOGS.PLUS[1, 1] <- 1
  for (n in 1:size)  {
  for (k in 0:space) {
    if (k == space) {
      TERMS <- c(rep(-Inf, n), LOGS.UPPER[n+1, space+1])
    } else {
      TERMS <- lchoose(n, 0:n) + (n-0:n)*log(space-k) + LOGS.UPPER[0:n+1, k+1] }
    LOGS.PLUS[n+1, k+1] <- matrixStats::logSumExp(TERMS) } }
  
  #Compute the logarithms of the factorial moments (for prob = 1)
  LOGFACTMOM  <- matrix(-Inf, nrow = size+1, ncol = 4)
  rownames(LOGFACTMOM) <- NAME.n
  colnames(LOGFACTMOM) <- sprintf('Order[%s]', 1:4)
  ADJ1 <- sum(log(space))           + lfactorial(1)
  ADJ2 <- sum(log(space:(space-1))) + lfactorial(2)
  ADJ3 <- sum(log(space:(space-2))) + lfactorial(3)
  ADJ4 <- sum(log(space:(space-3))) + lfactorial(4)
  for (n in 1:size)  {
    LOGFACTMOM[n+1, 1] <- LOGS.PLUS[n+1, 1+1] + ADJ1 - n*log(space)
    LOGFACTMOM[n+1, 2] <- LOGS.PLUS[n+1, 2+1] + ADJ2 - n*log(space)
    LOGFACTMOM[n+1, 3] <- LOGS.PLUS[n+1, 3+1] + ADJ3 - n*log(space)
    LOGFACTMOM[n+1, 4] <- LOGS.PLUS[n+1, 4+1] + ADJ4 - n*log(space) }
    
  #Compute the the factorial moments (for any prob)
  if (prob == 1) {
    L1 <- LOGFACTMOM[size+1, 1]
    L2 <- LOGFACTMOM[size+1, 2]
    L3 <- LOGFACTMOM[size+1, 3]
    L4 <- LOGFACTMOM[size+1, 4]
  } else {
    LOGBINOM <- dbinom(0:size, size = size, prob = prob, log = TRUE)
    L1 <- matrixStats::logSumExp(LOGFACTMOM[, 1] + LOGBINOM)
    L2 <- matrixStats::logSumExp(LOGFACTMOM[, 2] + LOGBINOM)
    L3 <- matrixStats::logSumExp(LOGFACTMOM[, 3] + LOGBINOM)
    L4 <- matrixStats::logSumExp(LOGFACTMOM[, 4] + LOGBINOM) }
  F1 <- exp(L1)
  F2 <- exp(L2)
  F3 <- exp(L3)
  F4 <- exp(L4)
  
  #Compute the central moments
  MEAN <- F1
  VAR  <- F2 + F1*(1-F1)
  MU3  <- F3 + 3*F2*(1-F1) + F1*(1-F1)*(1-2*F1)
  MU4  <- F4 + 2*F3*(3-2*F1) + F2*(6*F1^2-12*F1+7) + F1*(1-F1)*(3*F1^2-3*F1+1)
  SKEW <- MU3/(VAR^(3/2))
  KURT <- MU4/(VAR^2)
  
  #Generate output
  if (include.sd) {
    OUT <- data.frame(mean = 0, var = 0, sd = 0, skew = 0, kurt = 0, excess.kurt = 0) } else {
      OUT <- data.frame(mean = 0, var = 0, skew = 0, kurt = 0, excess.kurt = 0) }
  OUT$mean <- MEAN
  OUT$var  <- VAR
  if (include.sd) { OUT$sd <- sqrt(VAR) }
  OUT$skew <- SKEW
  OUT$kurt <- KURT
  OUT$excess.kurt <- KURT - 3
  
  #Return the output
  OUT }

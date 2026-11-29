#' Highest density region (HDR) for the generalised occupancy distribution
#'
#' \code{HDR.occ} returns the highest density region (HDR) for the arguments.
#'
#' This function computes the highest density region (HDR) for the generalised occupancy distribution at a 
#' specified coverage probability level.  Further details on the distribution can be found in the following paper:
#'
#' O'Neill, B. (2026) The generalised occupancy distribution and "spillage" distribution for bins of arbitrary capacity.
#'
#' @usage \code{HDR.occ(cover.prob, size, space, capacity = 1, prob = 1)}
#' @param cover.prob The minimum coverage probability for the HDR
#' @param size The size parameter for the generalised occupancy distribution (number of balls)
#' @param space The space parameter for the generalised occupancy distribution (number of bins)
#' @param capacity The capacity parameter for the generalised distribution (capacity of the bins)
#' @param prob The probability parameter for the generalised occupancy distribution (probability of ball occupying its bin)
#' @return If all inputs are correctly specified (i.e., parameters are in allowable range) then the output will
#' be an object of class \code{'hdr'} giving the highest density region for the distribution

HDR.occ <- function(cover.prob, size, space, capacity = 1, prob = 1) {

  #Get maximum allowable integer
  MAXINT <- .Machine$integer.max
  
  #Check input cover.prob
  if (!is.vector(cover.prob))              stop('Error: Input cover.prob should be a vector')
  if (!is.numeric(cover.prob))             stop('Error: Input cover.prob should be a numeric vector')
  if (length(cover.prob) != 1)             stop('Error: Input cover.prob should be a single numeric value')
  if (min(cover.prob) < 0)                 stop('Error: Input cover.prob should be a probability')
  if (max(cover.prob) > 1)                 stop('Error: Input cover.prob should be a probability')
  
  #Check input size
  if (!is.vector(size))                    stop('Error: Input size should be a vector')
  if (!is.numeric(size))                   stop('Error: Input size should be a numeric vector')
  if (length(size) != 1)                   stop('Error: Input size should be a single numeric value')
  if (as.integer(size) != size)            stop('Error: Input size should be an integer')
  if (min(size) < 0)                       stop('Error: Input size should be a non-negative integer')
  if (max(size) > MAXINT)                  stop('Error: Input size cannot be larger than .Machine$integer.max')
  
  #Check input space
  #The value space = Inf is allowed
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
  
  ########################################################################################
  ################################# TRIVIAL CASES ########################################
  ########################################################################################

  #Compute for trivial case where size = 0 or prob = 0
  #Distribution is a point-mass on zero
  if ((size == 0)|(prob == 0)) { 
    LOGPROBS <- rep(-Inf, space+1)
    LOGPROBS[1] <- 0 }
  
  #Compute for trivial case where space = Inf and capacity > 1
  #Distribution is a point-mass on zero
  if ((space == Inf)|(capacity > 1)) { 
    LOGPROBS <- 0 }
  
  #Compute for trivial case where space = Inf and capacity = 1
  #Distribution reduces to the binomial (which we take up from k = 0,...,size)
  if ((space == Inf)|(capacity == 1)) { 
    LOGPROBS <- dbinom(0:size, size = size, prob = prob, log = TRUE) }

  ########################################################################################
  ############################### NON-TRIVIAL CASES ######################################
  ########################################################################################

  #Compute for non-trivial case
  if ((size > 0)&(prob > 0)&(space != Inf)) { 
  
    #Set dimension names
    NAME.n <- sprintf('n[%s]', 0:size)
    NAME.k <- sprintf('k[%s]', 0:space)
    
    #Compute matrices the r-associated and r-strict-restricted Stirling numbers
    #These are called LOGS.LOWER and LOGS.UPPER respectively
    LOGS.LOWER <- matrix(-Inf, nrow = size+1, ncol = space+1)
    rownames(LOGS.LOWER) <- NAME.n
    colnames(LOGS.LOWER) <- NAME.k
    LOGS.UPPER <- LOGS.LOWER
    
    #Create logdiffexp function
    logdiffexp <- function(x, y) {
      n <- length(x)
      OUT <- rep(-Inf, n)
      for (i in 1:n) {
        xx <- x[i]
        yy <- y[i]
        #if (xx < yy)  { OUT[i] <- NaN }
        if (xx > yy)  { OUT[i] <- x + VGAM::log1mexp(xx-yy) } }
      OUT }
    
    #Compute the values
    LOGS.LOWER[1, ]  <- 0
    LOGS.UPPER[1, 1] <- 0
    for (n in 1:size)  {
      for (k in 1:space) {
        TERM1L <- log(k) + LOGS.LOWER[n, k+1]
        TERM1U <- log(k) + LOGS.UPPER[n, k+1]
        if (n >= capacity) {
          TERM2L <- log(k) + lchoose(n-1, capacity-1) + LOGS.LOWER[n-capacity+1, k]
          TERM2U <- lchoose(n-1, capacity-1) + LOGS.UPPER[n-capacity+1, k] } else {
            TERM2L <- -Inf
            TERM2U <- -Inf }
        LOGS.LOWER[n+1, k+1] <- logdiffexp(TERM1L, TERM2L)
        LOGS.UPPER[n+1, k+1] <- matrixStats::logSumExp(c(TERM1U, TERM2U)) } }
    
    #Compute generalised log-Stirling numbers of the second kind
    LOGSTIRLING <- matrix(-Inf, nrow = size+1, ncol = space+1)
    rownames(LOGSTIRLING) <- NAME.n
    colnames(LOGSTIRLING) <- NAME.k
    LOGSTIRLING[1, 1] <- 0
    for (n in 1:size)  {
      for (k in 0:space) {
        TERMS <- lchoose(n, 0:n) + LOGS.LOWER[n:0+1, space-k+1] + LOGS.UPPER[0:n+1, k+1]
        LOGSTIRLING[n+1, k+1] <- matrixStats::logSumExp(TERMS) } }
    
    #Compute log-probabilities for generalised occupancy distribution (prob = 1)
    LOGPROB1 <- matrix(-Inf, nrow = size+1, ncol = space+1)
    ADJ <- lfactorial(space) - lfactorial(space:0)
    for (n in 0:size) {
      LOGPROB1[n+1, ] <- LOGSTIRLING[n+1, ] + ADJ - n*log(space)
      LOGSUM  <- matrixStats::logSumExp(LOGPROB1[n+1, ])
      if (round(LOGSUM, digits = 12) != 0) { 
        warning(paste0('Computed mass function for n = ', n, ' does not sum to one')) }
      LOGPROB1[n+1, ] <- LOGPROB1[n+1, ] - LOGSUM }
    
    #Compute log-probabilities for generalised occupancy distribution
    LOGPROBS <- rep(-Inf, space+1)
    if (prob == 1) {
      LOGPROBS[0:space+1] <- LOGPROB1[size+1, ]
    } else {
      for (k in 0:space) {
        TERMS <- LOGPROB1[, k+1] + dbinom(x = 0:size, size = size, prob = prob, log = TRUE)
        LOGPROBS[k+1] <- matrixStats::logSumExp(TERMS) }
      LOGSUM  <- matrixStats::logSumExp(LOGPROBS)
      if (round(LOGSUM, digits = 12) != 0) { 
        warning(paste0('Computed mass function does not sum to one')) }
      LOGPROBS <- LOGPROBS - LOGSUM } }
  
  ########################################################################################
  ################################ GENERATE THE HDR ######################################
  ########################################################################################
  
  #Set density function
  DENS <- function(x) {
    if (x %in% 0:min(size, space)) { exp(LOGPROBS[x+1]) } else { 0 } }
  
  #Set distribution name
  DIST <- paste0('generalised occupancy distribution with size = ', size, 
                 ', space = ', space, ', capacity = ', capacity, 
                 ' and probability = ', round(prob, 4))
    
  #Return HDR output
  HDR <- stat.extend::HDR.discrete(cover.prob = cover.prob, f = DENS, 
                                   supp.min = 0, supp.max = space,
                                   distribution = DIST)
  HDR }

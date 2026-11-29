#' Cumulative distribution function of the generalised occupancy distribution
#'
#' \code{pocc} returns the cumulative probability or log-probability values for the arguments.
#'
#' This function computes probabilities or log-probabilities from the cumulative distribution function of the generalised 
#' occupancy distribution.  Further details on the distribution can be found in the following paper:
#'
#' O'Neill, B. (2026) The generalised occupancy distribution and "spillage" distribution for bins of arbitrary capacity.
#'
#' @usage \code{pocc(x, size, space, capacity = 1, prob = 1, lower.tail = TRUE, log.p = FALSE)}
#' @param x Argument vector for the cumulative distribution function
#' @param size The size parameter for the generalised occupancy distribution (number of balls)
#' @param space The space parameter for the generalised occupancy distribution (number of bins)
#' @param capacity The capacity parameter for the generalised distribution (capacity of the bins)
#' @param prob The probability parameter for the generalised occupancy distribution (probability of ball occupying its bin)
#' @param lower.tail A logical value specifying whether results are from the cumulative distribution function
#' or the corresponding survival function
#' @param log.p A logical value specifying whether results should be returned as log-probabilities
#' @return If all inputs are correctly specified (i.e., parameters are in allowable range) then the output will be
#' a vector of probabilities/log-probabilities

pocc <- function (x, size, space, capacity = 1, prob = 1, lower.tail = TRUE, log.p = FALSE) {

  #Get maximum allowable integer
  MAXINT <- .Machine$integer.max
  
  #Check input x
  if (!is.vector(x))                       stop('Error: Input x should be a vector')
  if (!is.numeric(x))                      stop('Error: Input x should be a numeric vector')
  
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
  
  #Check inputs lower.tail and log.p
  if (!is.vector(lower.tail))              stop('Error: Input lower.tail should be a vector')
  if (!is.logical(lower.tail))             stop('Error: Input lower.tail should be a logical vector')
  if (length(lower.tail) != 1)             stop('Error: Input lower.tail should be a single logical value')
  if (!is.vector(log.p))                   stop('Error: Input log.p should be a vector')
  if (!is.logical(log.p))                  stop('Error: Input log.p should be a logical vector')
  if (length(log.p) != 1)                  stop('Error: Input log.p should be a single logical value')
  
  #######################################################################################################

  #Compute for trivial case where size = 0 or prob = 0
  #In this case we have P(K = 0) = 1
  if ((size == 0)|(prob == 0)) {
    OUT <- pbinom(x, size = size, prob = prob, lower.tail = lower.tail, log.p = TRUE)
    if (log.p) { return(OUT) } else { return(exp(OUT)) } }
  
  #######################################################################################################
  
  #Compute for special case where space = Inf
  #If capacity = 1 we have P(K = k) = Bin(n, prob)
  #If capacity > 1 we have P(K = k) = Indicator(k = 0)
  if (space == Inf) {
    if (capacity == 1) {
      OUT <- pbinom(x, size = size, prob = prob, lower.tail = lower.tail, log.p = TRUE) }
    if (capacity > 1) {
      OUT <- rep(-Inf, length(x))
      for (i in 1:length(x)) { 
        if (lower.tail) { if (x[i] >= 0) { OUT[i] <- 0 } } else {
                          if (x[i] < 0)  { OUT[i] <- 0 } } } }
    if (log.p) { return(OUT) } else { return(exp(OUT)) } }
  
  #######################################################################################################
  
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
  LOGPROB  <- rep(-Inf, space+1)
  if (prob == 1) {
    LOGPROB[0:space+1] <- LOGPROB1[size+1, ]
  } else {
    for (k in 0:space) {
      TERMS <- LOGPROB1[, k+1] + dbinom(x = 0:size, size = size, prob = prob, log = TRUE)
      LOGPROB[k+1] <- matrixStats::logSumExp(TERMS) }
    LOGSUM  <- matrixStats::logSumExp(LOGPROB)
    if (round(LOGSUM, digits = 12) != 0) { 
      warning(paste0('Computed mass function does not sum to one')) }
    LOGPROB <- LOGPROB - LOGSUM }
  
  #Compute cumulative log-probabilities for generalised occupancy distribution
  CUMLOGPROB <- rep(-Inf, space+1)
  for (k in 0:space) { CUMLOGPROB[k+1] <- matrixStats::logSumExp(LOGPROB[0:k+1]) }
  if (round(CUMLOGPROB[space+1], digits = 12) != 0) { 
    warning(paste0('Computed cumulative distribution function does not end at one')) }
  CUMLOGPROB[space+1] <- 0
  
  #Generate output vector
  OUT <- rep(-Inf, length(x))
  for (i in 1:length(x)) {
    xx <- floor(x[i])
    if ((xx >= 0)&(xx <= space)) {
      OUT[i] <- CUMLOGPROB[xx+1] }
    if (xx > max(size, space)) {
      OUT[i] <- 0 } }
  if (!lower.tail) { OUT <- VGAM::log1mexp(-OUT) }
  
  #Return output
  if (log.p) { OUT } else { exp(OUT) } }


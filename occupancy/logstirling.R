#' Generate generalised capacity-based log-Stirling numbers of the second kind
#'
#' \code{logstirling} returns an array of generalised capacity-based log-Stirling numbers of the second kind.
#'
#' This function computes a vector/matrix of generalised capacity-based log-Stirling numbers of the second kind.
#'
#' @usage \code{logstirling(size, space, capacity = 1, show.all = FALSE)}
#' @param size The size parameter for the maximum-count distribution (number of balls)
#' @param space The space parameter for the maximum-count distribution (number of bins)
#' @param capacity The capacity parameter (capacity value of the bins)
#' @param show.all A logical value specifying whether to show all values of n (up to size) in the array
#' @return If all inputs are correctly specified (i.e., parameters are in allowable range) then the output is
#' a vector/matrix of values of the generalised capacity-based log-Stirling numbers of the second kind.

logstirling <- function (size, space, capacity = 1, show.all = FALSE) {

  #Get maximum allowable integer
  MAXINT <- .Machine$integer.max
  
  #Check input size
  if (!is.vector(size))                    stop('Error: Input size should be a vector')
  if (!is.numeric(size))                   stop('Error: Input size should be a numeric vector')
  if (length(size) != 1)                   stop('Error: Input size should be a single numeric value')
  if (as.integer(size) != size)            stop('Error: Input size should be an integer')
  if (min(size) < 1)                       stop('Error: Input size should be a positive integer')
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
  
  #Check inputs log and show.all
  if (!is.vector(show.all))                stop('Error: Input show.all should be a vector')
  if (!is.logical(show.all))               stop('Error: Input show.all should be a logical vector')
  if (length(show.all) != 1)               stop('Error: Input show.all should be a single logical value')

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

  #Return output
  if (show.all) { LOGSTIRLING } else { c(LOGSTIRLING[size+1, ]) } }

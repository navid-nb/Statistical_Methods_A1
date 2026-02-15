
f_forecast_var <- function(y, level) {
  ### Compute the VaR forecast of a GARCH(1,1) model with Normal errors at the desired risk level
  #  INPUTS
  #   y     : [vector] (T x 1) of observations (log-returns)
  #   level : [scalar] risk level (e.g. 0.95 for a VaR at the 95# risk level)
  #  OUTPUTS
  #   VaR   : [scalar] VaR forecast 
  #   sig2  : [vector] (T+1 x 1) conditional variances
  #   theta : [vector] GARCH parameters
  #  NOTE
  #   o the estimation is done by maximum likelihood
  
  # Fit a GARCH(1,1) model with Normal errors
  # Starting values and bounds
  theta0 <- c(0.1 * var(y), 0.1, 0.8)
  LB     <- c(0, 1e-9, 1e-9)
  
  # Stationarity condition
  # Rows 1-3: omega >= LB[1], alpha >= LB[2], beta >= LB[3]
  # Row 4: -1*alpha + -1*beta >= -0.9999 (alpha + beta <= 0.9999)
  A      <- rbind(c(1, 0, 0), 
                  c(0, 1, 0), 
                  c(0, 0, 1), 
                  c(0, -1, -1))
  b      <- c(LB, -0.9999)
  
  # Run the optimization
  opt <- constrOptim(theta = theta0, f = f_nll, grad = NULL,method = "Nelder-Mead", 
                     ui = A, ci = b, y = y)

  theta_mle <- opt$par
  
  # Recompute the conditional variance
  sig2 <- f_ht(theta_mle, y)
  
  # Compute the next-day ahead VaR for the Normal model
  VaR <- qnorm(1 - level) * sqrt(sig2[length(sig2)])
  
  out <- list(VaR_Forecast = VaR, 
              ConditionalVariances = sig2, 
              GARCH_param = theta_mle)
  
  out
}

f_nll <- function(theta, y) {
  ### Fonction which computes the negative log likelihood value 
  ### of a GARCH model with Normal errors
  #  INPUTS
  #   theta  : [vector] of parameters
  #   y      : [vector] (T x 1) of observations
  #  OUTPUTS
  #   nll    : [scalar] negative log likelihood value
  
  T <- length(y)
  
  # Compute the conditional variance of a GARCH(1,1) model
  sig2 <- f_ht(theta, y)
  
  # Consider the T values
  sig2 <- sig2[1:T]
  
  # Compute the loglikelihood
  ll <- sum(dnorm(y, mean = 0, sd = sqrt(sig2), log = TRUE))
  
  # Output the negative value
  nll <- -ll
  
  nll
}

f_ht <- function(theta, y)  {
  ### Function which computes the vector of conditional variance
  #  INPUTS
  #   theta : [vector] (3 x 1)
  #   y     : [vector] (T x 1) log-returns
  #  OUTPUTS 
  #   sig2  : [vector] (T+1 x 1) conditional variances
  
  # Extract the parameters
  a0 <- theta[1] # omega
  a1 <- theta[2] # alpha
  b1 <- theta[3] # beta
  
  T <- length(y)
  
  # Initialize the conditional variances
  sig2 <- rep(NA, T + 1)
  
  # Start with unconditional variances
  sig2[1] <- a0 / (1 - a1 - b1)
  
  # Compute conditional variance at each step
  # Navid: cannot vectorize this part because of the recursive nature. we could use the filter function to run the loop at C level.
  for (t in 2:(T + 1)) {
    sig2[t] <- a0 + a1 * y[t-1]^2 + b1 * sig2[t-1]
  }
  
  return(sig2)
}

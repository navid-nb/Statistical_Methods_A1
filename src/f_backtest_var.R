# ==========================================================
# f_backtest_var.R
# Rolling VaR backtest utilities (Assignment 1 - Part 3)
# ==========================================================

f_backtest_var <- function(log_returns,
                           window = 1000,
                           horizon = 1000,
                           level = 0.95,
                           output_dir = NULL,
                           save_png = TRUE,
                           save_rda = TRUE,
                           progress_every = 50) {
  
  # INPUTS
  #   log_returns : xts (T x K) log-returns (columns = series)
  #   window      : rolling window length (T = 1000)
  #   horizon     : number of 1-step-ahead forecasts (1000)
  #   level       : VaR confidence (0.95)
  #   output_dir  : folder to save PNG/RDA (use here("output") from main.Rmd)
  #
  # Requires:
  #   - f_forecast_var() sourced from src/f_forecast_var.R
  #   - zoo package available (for index/coredata) when saving plots
  
  stopifnot(inherits(log_returns, "xts"))
  stopifnot(is.numeric(window), window >= 20)
  stopifnot(is.numeric(horizon), horizon >= 1)
  stopifnot(is.numeric(level), level > 0, level < 1)
  
  if (!exists("f_forecast_var", mode = "function")) {
    stop("f_forecast_var() not found. Did you source src/f_forecast_var.R in main.Rmd?")
  }
  if (!requireNamespace("zoo", quietly = TRUE)) {
    stop("Package 'zoo' is required. Install it or add library(zoo) in main.Rmd.")
  }
  
  K <- ncol(log_returns)
  stopifnot(K >= 1)
  
  needed_n <- window + horizon
  if (nrow(log_returns) < needed_n) {
    stop(paste0(
      "Not enough data. Need at least window+horizon = ",
      needed_n, " rows, but got ", nrow(log_returns), "."
    ))
  }
  
  # Use ONLY the first (window + horizon) rows as the backtest sample
  ret_use <- log_returns[1:needed_n, ]
  series_names <- colnames(ret_use)
  
  # Pre-allocate VaR as xts aligned with ret_use dates
  VaR_xts <- ret_use * NA_real_
  
  # --- helper: rolling VaR for one series (numeric vector in, numeric vector out)
  f_roll_var_one_series <- function(r, window, horizon, level, progress_every) {
    r <- as.numeric(r)
    n <- length(r)  # should be window + horizon
    
    VaR <- rep(NA_real_, n)
    
    total_steps <- horizon
    step_count <- 0
    
    # forecasts for dates (window+1) ... (window+horizon)
    # loop t = window ... window+horizon-1  (forecast at t+1)
    for (t in window:(window + horizon - 1)) {
      step_count <- step_count + 1
      
      y <- r[(t - window + 1):t]
      fit <- f_forecast_var(y, level = level)  # from src/f_forecast_var.R
      
      # repo convention: fit$VaR_Forecast is the 1-step-ahead VaR
      VaR[t + 1] <- fit$VaR_Forecast
      
      if (!is.null(progress_every) && progress_every > 0) {
        if (step_count %% progress_every == 0) {
          cat("  progress:", step_count, "/", total_steps, "\n")
        }
      }
    }
    
    VaR
  }
  
  # --- compute rolling VaR for each column
  for (sym in series_names) {
    cat("\nRolling VaR for:", sym, "\n")
    VaR_xts[, sym] <- f_roll_var_one_series(
      r = ret_use[, sym],
      window = window,
      horizon = horizon,
      level = level,
      progress_every = progress_every
    )
  }
  
  # Backtest slice: only the horizon days where VaR exists
  bt_rows <- (window + 1):(window + horizon)
  ret_bt <- ret_use[bt_rows, ]
  VaR_bt <- VaR_xts[bt_rows, ]
  
  # breaches: 1 if realized return < VaR
  breach_xts <- (ret_bt < VaR_bt) * 1
  
  # Summary table
  p <- 1 - level
  summary <- data.frame(
    series = series_names,
    n = rep(nrow(ret_bt), length(series_names)),
    breaches = NA_integer_,
    breach_rate = NA_real_,
    expected = rep(p, length(series_names)),
    stringsAsFactors = FALSE
  )
  
  for (j in seq_along(series_names)) {
    sym <- series_names[j]
    b <- as.numeric(breach_xts[, sym])
    summary$breaches[j] <- sum(b, na.rm = TRUE)
    summary$breach_rate[j] <- mean(b, na.rm = TRUE)
  }
  
  # Output paths (optional)
  png_path <- NULL
  rda_path <- NULL
  
  if (!is.null(output_dir)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    png_path <- file.path(output_dir, "backtest_var.png")
    rda_path <- file.path(output_dir, "backtest_results.rda")
  }
  
  # Save plot (ROBUST in Knit): use index/coredata + base plot
  if (save_png && !is.null(png_path)) {
    
    device_open <- FALSE
    tryCatch({
      grDevices::png(filename = png_path, width = 1200, height = 800)
      device_open <- TRUE
      
      graphics::par(mfrow = c(K, 1), mar = c(3, 4, 2, 1))
      
      for (sym in series_names) {
        x <- zoo::index(ret_bt)
        y <- as.numeric(zoo::coredata(ret_bt[, sym]))
        v <- as.numeric(zoo::coredata(VaR_bt[, sym]))
        
        keep <- is.finite(y) & is.finite(v)
        
        if (sum(keep) < 2) {
          graphics::plot.new()
          graphics::title(main = paste0(sym, ": not enough finite points to plot"))
          next
        }
        
        graphics::plot(
          x[keep], y[keep],
          type = "l",
          main = paste0(sym, ": realized returns and 1-day VaR (", level * 100, "%)"),
          ylab = "log-return",
          xlab = ""
        )
        graphics::lines(x[keep], v[keep])
        graphics::abline(h = 0, lty = 3)
      }
      
      graphics::par(mfrow = c(1, 1))
    }, finally = {
      if (device_open) grDevices::dev.off()
    })
  }
  
  # Save R objects
  if (save_rda && !is.null(rda_path)) {
    save(ret_bt, VaR_bt, breach_xts, summary, file = rda_path)
  }
  
  list(
    VaR_xts = VaR_xts,
    ret_bt = ret_bt,
    VaR_bt = VaR_bt,
    breach_xts = breach_xts,
    summary = summary,
    png_path = png_path,
    rda_path = rda_path
  )
}

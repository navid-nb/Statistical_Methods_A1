
# Core Rolling Function 
f_roll_var <- function(log_ret, window, horizon, level, opt_method = "constrOptim") {
  ### Computes rolling 1-step-ahead VaR forecasts for a single return series
  #  INPUTS
  #   log_ret : [vector] Numeric vector of log-returns
  #   window  : [scalar] Length of the rolling estimation window
  #   horizon : [scalar] Number of 1-step-ahead forecasts to generate
  #   level   : [scalar] Risk level (e.g., 0.95)
  #  OUTPUTS
  #   VaR_forecasts : [vector] (horizon x 1) 1-step-ahead VaR forecasts
  
  
  # helper function for a single window
  fit_single_window <- function(start_idx) {
    end_idx <- start_idx + window - 1
    fit <- f_forecast_var(log_ret[start_idx:end_idx], level)
    return(fit$VaR_Forecast)
  }
  
  # Set up parallel back-end (use all available cores minus 1 for safety)
  cores <- parallel::detectCores() - 1
  future::plan(future::multisession, workers = cores)
  
  # Apply the function in parallel across all windows
  VaR_forecasts <- future_sapply(1:horizon, fit_single_window, future.seed = TRUE)
  future::plan(future::sequential)
  
  return(VaR_forecasts)
}

# Plotting Function 
f_plot_backtest <- function(ret_bt, VaR_bt, level, png_path = NULL) {
  
  if (!is.null(png_path)) {
    png(filename = png_path, width = 1000, height = 700)
  }
  
  # Set up a multi-panel plot based on the number of assets
  par(mfrow = c(ncol(ret_bt), 1), mar = c(3, 4, 3, 1))
  
  for (sym in colnames(ret_bt)) {
    # Plot Realized Returns
    plot(index(ret_bt), coredata(ret_bt[, sym]), 
         type = "l", col = "gray60",
         main = paste(sym, "- Realized Returns vs", level * 100, "% VaR"),
         ylab = "Log-Returns", xlab = "")
    
    # Overlay VaR Forecasts
    lines(index(VaR_bt), coredata(VaR_bt[, sym]), col = "red", lwd = 1.5)
    
    legend("bottomleft", legend = c("Realized Returns", "VaR Forecast"),
           col = c("gray60", "red"), lty = 1, bty = "n")
  }
  
  par(mfrow = c(1, 1)) # Reset par
  
  if (!is.null(png_path)) {
    dev.off()
  }
}





# Main Wrapper Function (too keep the Rmd clean)
f_backtest_var <- function(log_ret, window, horizon, level, 
                           output_dir = "output", opt_method = "constrOptim") {
  
  # Slice realized returns for the backtest period
  ret_bt <- log_ret[(window + 1):(window + horizon), ]
  
  # Compute rolling VaR across all columns and format as xts
  var_matrix <- sapply(colnames(log_ret), function(sym) {
    cat("Calculating rolling VaR for", sym, "...\n")
    f_roll_var(coredata(log_ret[, sym]), window, horizon, level, opt_method)
  })
  VaR_bt <- xts(var_matrix, order.by = index(ret_bt))
  
  # Calculate breaches and summary table
  breach_xts <- (ret_bt < VaR_bt) * 1
  summary_df <- data.frame(
    Series = colnames(log_ret),
    N = horizon,
    Breaches = colSums(breach_xts),
    Breach_Rate = colMeans(breach_xts),
    Expected_Rate = 1 - level,
    row.names = NULL
  )
  
  # Handle Plotting and Saving
  if (!is.null(output_dir)) {
    # Construct the absolute path using the here package
    base_dir <- here::here(output_dir)
    dir.create(base_dir, showWarnings = FALSE, recursive = TRUE)
    
    # plot and save
    png_path <- here::here(output_dir, "backtest_var.png")
    f_plot_backtest(ret_bt, VaR_bt, level, png_path)
    
    # Save results to RDA
    rda_path <- here::here(output_dir, "backtest_results.rda")
    save(ret_bt, VaR_bt, breach_xts, summary_df, file = rda_path)
    }
  
  return(list(
    ret_bt = ret_bt,
    VaR_bt = VaR_bt,
    breach_xts = breach_xts,
    summary = summary_df,
    png_path = png_path,
    rda_path = rda_path))
}
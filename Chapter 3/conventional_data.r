# conventional
set.seed(1000000)

loss <- function(eta){
  
  N <- sqrt(1000 * eta^2 * (eta - 1))
  N_opt <- round(N)
  
  eta_true <- 134.6
  p_true <- 1 / (1 + eta_true)
  
  R <- rbinom(1e4, N_opt, p_true)
  
  # avoid division by zero
  R[R == 0] <- NA
  
  eta_hat <- N_opt / R - 1
  
  L <- (10000 * (eta_hat - eta_true)^2 + 10 * N_opt) * 1e-3
  
  return(list(
    eta_assumed = eta,
    N_opt = N_opt,
    eta_true = eta_true,
    p_true = p_true,
    
    # FULL DATA (like your mask code)
    R_vec = R,
    eta_hat_vec = eta_hat,
    loss_vec = L,
    
    # summaries (same as before)
    loss_mean = mean(L, na.rm = TRUE),
    loss_se = sd(L, na.rm = TRUE) / sqrt(sum(!is.na(L))),
    eta_hat_mean = mean(eta_hat, na.rm = TRUE),
    eta_hat_se = sd(eta_hat, na.rm = TRUE) / sqrt(sum(!is.na(eta_hat)))
  ))
}

# Generate
data_200 <- loss(200)
data_100 <- loss(100)

# Save EXACTLY like your mask code style
Result_conv <- list(
  data_200 = data_200,
  data_100 = data_100
)

save(Result_conv, file = "Result_Conventional.RData")
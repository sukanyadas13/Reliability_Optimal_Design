#------------------------------MASK CERTIFICATION CODE----------------------------------#

# 1. Load Data and Define N95 Gamma Degradation Parameters
source("N95_data_Mar17.R")
a <- mask1$a
b <- mask1$b
threshold <- mask1$threshold

tao <- 5       # test year
cutoff <- 2     # percentage of depreciation allowed before failure

# 2. Get true p_f from the Gamma degradation model (Ground Truth for simulation)
p_f_true <- 1 - pgamma(cutoff - threshold, a * tao, b)
alpha_true <- 1/p_f_true
c <- 0.001

# 3. Practical Sequential Estimation Procedure
# We run this exactly ONCE (R=1) to simulate a real inspector testing a single batch.
mask_simulation <- function(p_f, c, r0) {
  
  
  n = 1
  C_n = rbinom(1, 1, p_f)
  r = C_n
  
  # Phase 1: Test until we reach baseline failures
  while(r < r0) {
    n = n + 1
    C_n = rbinom(1, 1, p_f)
    r = r + C_n
  }
  
  alpha_hat <- n / r
  
  # Phase 2: Corrected Stopping Rule (Checking 'r', not 'n')
  # Using the exact mathematical boundary from your original code
  while(r < c^(-1/2) * (sqrt(alpha_hat - 1) + 1/r)) {
    n = n + 1
    C_n = rbinom(1, 1, p_f)
    
    while(C_n == 0) {
      n = n + 1
      C_n = rbinom(1, 1, p_f)
    }
    
    r <- r + C_n
    alpha_hat <- n / r
  } 
  alpha <- 1/p_f
  loss_alpha <- (alpha_hat-alpha)^2 + c*n
  return(list(
    Total_Tests_N = n,
    Total_Failures_M = r,
    alpha_hat = alpha_hat,
    loss = loss_alpha
  ))
}

# Run it
set.seed(1234)
start <- Sys.time()
res <- replicate(1e4, mask_simulation(p_f = p_f_true, c = 0.001, r0 = 5), simplify = FALSE)
print(Sys.time()-start)
library(data.table)
out <- transpose(res)

N <- unlist(out[[1]])
M <- unlist(out[[2]])
alpha_hat <- unlist(out[[3]])
loss <- unlist(out[[4]]) *1e4 *1e-3 # c_l = 1e4, in thousands so 1e-3


se_a <- sd(alpha_hat)/sqrt(sum(alpha_hat))
se_N <- sd(N)/sqrt(sum(N))
se_l <- sd(loss)/sqrt(sum(loss))

res1 <- list(
  N = mean(N),
  M = mean(M),
  alpha_hat = mean(alpha_hat),
  loss_alpha = mean(loss),
  se_a = se_a,
  se_N = se_N,
  se_l = se_l
)
print(res1)
saveRDS(res1, "mask1_apr17.rds")

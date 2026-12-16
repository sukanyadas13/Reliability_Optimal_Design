time_censor <- function(alpha,c,t_c,r0,R){
  #p_f=1-exp(-t_c/theta) 
  #alpha <- 1/p_f
  theta <- 1/log(1/(1-1/alpha))
  r_0=NULL
  n_0=NULL
  N=NULL
  M=NULL
  TTT_N=NULL
  alpha_hat_N=NULL
  for (i in 1:R){
    n0=1 #to start the experiment
    TT=rexp(1,rate=1/theta)
    #test C_n=0 if T>t_c, survived; 
    C_n=ifelse(TT>t_c,0,1)  #C_n counts failures
    r <- sum(C_n)
    while(r<r0){
      n0=n0+1
      TT[n0]=rexp(1,rate=1/theta)
      C_n[n0]=ifelse(TT[n0]>t_c,0,1)
      n <- n0
      alpha_hat <- n/r
      while(r<c^(-1/2)*(sqrt(alpha_hat-1)+1/r)){
        n=n+1
        TT[n]=rexp(1,rate=1/theta)
        C_n[n]=ifelse(TT[n]>t_c,0,1)
        while(C_n[n]==0){
          n=n+1
          TT[n]=rexp(1,rate=1/theta)
          C_n[n]=ifelse(TT[n]>t_c,0,1)}
        r=r+1
        alpha_hat <- n/r
      }
    }    
    ##by the end
    r_0[i]=r0
    n_0[i]=n0
    N[i]=n
    M[i]=r
    alpha_hat_N[i] <- N[i]/M[i]
  }
  alpha_hat_N.mean=mean(alpha_hat_N)
  alpha_hat_N.se=sd(alpha_hat_N)/sqrt(R)
  M.mean=mean(M)
  r_star <- sqrt((alpha-1)/c) ##optimal number of failures
  Risk=mean((alpha_hat_N-alpha)^2)+c*mean(N)
  Risk_star=2*alpha*(alpha-1)/r_star  #risk
  # Replace your current 'out' and 'return' lines with this:
  out_summary <- c(alpha, c, t_c, r0, R, alpha_hat_N.mean, alpha_hat_N.se, 
                   M.mean, r_star, M.mean/r_star, Risk, Risk_star, Risk/Risk_star)
  
  names(out_summary) <- c("alpha", "c", "t_c", "r0", "R", "bar_alpha", "se_alpha", 
                          "bar_M", "r_star", "M_ratio", "R_M", "R_r_star", "R_ratio")
  return(out_summary)
}


#time_censor=function(theta,c,t_c,r0,R)
set.seed(10000)
out1=time_censor(3,0.01,1,5,1e6)
out2=time_censor(3,0.005,1,5,1e6)
out3=time_censor(3,0.001,1,5,1e6)
out4=time_censor(3,0.0005,1,5,1e6)
out5=time_censor(3,0.0001,1,5,1e6)
out6=time_censor(3,0.00005,1,5,1e6)


# Put all outputs into a list
outs <- list(out1, out2, out3, out4, out5, out6)

# Extract stats into a data frame
table_results <- data.frame(
  bar_hat_alpha_N = sapply(outs, function(x) x[[6]]),
  se_hat_alpha_N  = sapply(outs, function(x) x[[7]]),
  bar_M           = sapply(outs, function(x) x[[8]]),
  r_star          = sapply(outs, function(x) x[[9]]),
  barM_div_rstar  = sapply(outs, function(x) x[[10]]),
  R_M             = sapply(outs, function(x) x[[11]]),
  R_r_star        = sapply(outs, function(x) x[[12]]),
  RM_div_Rrstar   = sapply(outs, function(x) x[[13]])
)

# Optional: add row names (for clarity)
rownames(table_results) <- paste0("out", 1:6)
saveRDS(table_results,file="table_results1.rds")

#------------------------------Conergence Plot---------------------------------#


res <- readRDS("table_results1.rds")
res$c <- c(0.01, 0.005, 0.001, 0.0005, 0.0001, 0.00005)
x_axis <- -log10(res$c)

pdf("ConvergencePlot.pdf", width = 6.5, height = 4)

plot(x_axis, (res$barM_div_rstar),
     type = "b",
     pch = 19,
     lwd = 1.5,
     log = "x",
     xlim = range(x_axis),
     ylim = c(1,1.09),
     # ylim = range(c(res$barM_div_rstar,
     #                res$RM_div_Rrstar,
     #                1)),
     xlab = expression(-log[10](c)),
     ylab = "Convergence ratios"
     # main = expression(
     #   "Convergence of " *
     #     frac(M, r^"*") *
     #     " and " *
     #     xi(c) == frac(R(c), R^"*")
     # )
     #par(mgp = c(2, 0.7, 0))
)

lines(x_axis, res$RM_div_Rrstar,
      type = "b", pch = 17, lwd = 1.5, lty = 2)

abline(h = 1, lty = 3, lwd = 1.5)


legend("topright",
       legend = c(
         expression(M/r^"*"),
         expression(xi(c) == R[M](c)/R[r^"*"](c))
       ),
       pch = c(19,17),
       lty = c(1,2),
       lwd = 1.5,
       pt.cex = 0.8,
       cex = 0.75,
       bty = "o")

dev.off()
#------------------------------MASK DATA CODE----------------------------------#

#Function for a,b,t for different face-mask
par <- function(m1,m2,s1,s2,t1,t2,n){
  u <- (m2-m1)/(t2-t1)
  s <- n*(s1^2/t1+s2^2/t2)/2
  b <- u/s
  a <- u*b
  threshold <- m1-a*t1/b
  list(a=a,b=b,threshold=threshold)
}
#data for masks
mean1 <- c(0.212,0.383,0.549,0.568,2.490)
se1 <- c(0.087,0.122,0.042,0.099,1.194)
mean2 <- c(0.399,0.924,0.617,1.586,4.772)
se2 <- c(0.218,0.558,0.265,0.302,3.737)
time1 <- c(3,1,3,1,2)
time2 <- c(7,13,4,13,5)
n_s <- c(6,6,6,6,6)

mask1 <- par(mean1[1],mean2[1],se1[1],se2[1],time1[1],time2[1],n_s[1])  #3M-8210
mask2 <- par(mean1[2],mean2[2],se1[2],se2[2],time1[2],time2[2],n_s[2])  #3M-1860
mask3 <- par(mean1[3],mean2[3],se1[3],se2[3],time1[3],time2[3],n_s[3])  #SH-2950
mask4 <- par(mean1[4],mean2[4],se1[4],se2[4],time1[4],time2[4],n_s[4])  #3M-8511
mask5 <- par(mean1[5],mean2[5],se1[5],se2[5],time1[5],time2[5],n_s[5])  #UVEX-3200

#-----------------------------------Analysis-----------------------------------#
p1 <- 0.01
p5 <- 0.05
c <- 4e-6

N1_opt <- (p1*(1-p1)/(2*c))^(2/3)

loss1_opt <- p1*(1-p1)/sqrt(N1_opt) + c*N1_opt

N5_opt <- (p5*(1-p5)/(2*c))^(2/3)

loss5_opt <- p5*(1-p5)/sqrt(N5_opt) + c*N5_opt

N1_opt
loss1_opt
N5_opt
loss5_opt
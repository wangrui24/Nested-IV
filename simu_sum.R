library(ggplot2)
library(tidyverse)

winsorized_mean <- function(vec, alpha=0.9){
  vec[vec>quantile(vec, 1-(1-alpha)/2)] <- quantile(vec, 1-(1-alpha)/2)
  vec[vec<quantile(vec, (1-alpha)/2)] <- quantile(vec, (1-alpha)/2)
  
  return(mean(vec))
}

##### Continuous case
swate_est <- c()
swate_bias <- c()
swate_rela_bias <- c()
swate_se <- c()
swate_coverage <- c()
swate_accept <- c()
beta_v <- c()
alpha_v <- c()
sample_size_v <- c()

list_res <- c()

for (i in c(1:1000)) {
  sim_i <- read.csv(paste0("output1/sim_",i,".csv"), sep = " ")
  list_res[[i]] <- sim_i
}

res_matrix <- do.call(rbind,list_res)
colnames(res_matrix) <- c("swate","swate2","se","n","beta_vec","alpha_vec")
res <- as.data.frame(res_matrix)
# res$type_1 <- rep(c(1,2,3),8000)
# res_1000_beta_1 <- res[which((res$n==1000)&(res$type_1==1)&(res$type_2=="beta")),]

sample_size <- c(1000, 2000, 5000, 10000)
beta_vec <- c(1,2)
alpha_vec <- c(1,2,3,4)




true <- read.csv("true_con.csv")



####### One-step based estimator
for (i in c(1:length(beta_vec))) {
  # J <- length(unique(res$alpha_vec[which(res$beta_vec==beta_vec[i])]))
  for (j in c(1:length(alpha_vec))) {
    for (k in c(1:length(sample_size))) {
      beta_i <- beta_vec[i]
      alpha_j <- alpha_vec[j]
      size_k <- sample_size[k]
      
      beta_v <- c(beta_v,beta_i)
      alpha_v <- c(alpha_v,alpha_j)
      sample_size_v <- c(sample_size_v,size_k)
      
      res_ijk <- res[which((res$n==size_k)&(res$alpha_vec==alpha_j)&(res$beta_vec==beta_i)),]
      res_ijk_trunc <- res_ijk[(abs(res_ijk$swate)<=500),]
      true_ij <- true$swate_true[which((true$alpha_vec==alpha_j)&(true$beta_vec==beta_i))]
      
      swate_est <- c(swate_est,  mean(res_ijk_trunc$swate))
      swate_bias <- c(swate_bias, (mean(res_ijk_trunc$swate)-true_ij))
      swate_rela_bias <- c(swate_rela_bias, (mean(res_ijk_trunc$swate)-true_ij)/true_ij)
      
      swate_se <- c(swate_se,  winsorized_mean(res_ijk$se))
      
      coverage_ijk <- mean(1*(true_ij<=res_ijk$swate+1.96*res_ijk$se)*
                             (true_ij>=res_ijk$swate-1.96*res_ijk$se))
      
      swate_coverage <- c(swate_coverage, coverage_ijk)
      
      swate_accept <- c(swate_accept, nrow(res_ijk_trunc)/1000)
    }
  }
}


res_con <- data.frame(beta_v,alpha_v, sample_size_v,swate_est,swate_bias,swate_rela_bias,swate_se,swate_coverage,swate_accept)
res_con <- round(res_con,3)
write.csv(res_con,"res_con.csv")


####### EE based estimator



swate_est <- c()
swate_bias <- c()
swate_rela_bias <- c()
swate_se <- c()
swate_coverage <- c()
swate_accept <- c()
beta_v <- c()
alpha_v <- c()
sample_size_v <- c()



for (i in c(1:length(beta_vec))) {
  # J <- length(unique(res$alpha_vec[which(res$beta_vec==beta_vec[i])]))
  for (j in c(1:length(alpha_vec))) {
    for (k in c(1:length(sample_size))) {
      beta_i <- beta_vec[i]
      alpha_j <- alpha_vec[j]
      size_k <- sample_size[k]
      
      beta_v <- c(beta_v,beta_i)
      alpha_v <- c(alpha_v,alpha_j)
      sample_size_v <- c(sample_size_v,size_k)
      
      res_ijk <- res[which((res$n==size_k)&(res$alpha_vec==alpha_j)&(res$beta_vec==beta_i)),]
      res_ijk_trunc <- res_ijk[(abs(res_ijk$swate2)<=500),]
      true_ij <- true$swate_true[which((true$alpha_vec==alpha_j)&(true$beta_vec==beta_i))]
      
      swate_est <- c(swate_est,  mean(res_ijk_trunc$swate2))
      swate_bias <- c(swate_bias, (mean(res_ijk$swate2)-true_ij))
      swate_rela_bias <- c(swate_rela_bias, (mean(res_ijk$swate2)-true_ij)/true_ij)
      
      swate_se <- c(swate_se,  winsorized_mean(res_ijk$se))
      
      coverage_ijk <- mean(1*(true_ij<=res_ijk$swate2+1.96*res_ijk$se)*
                             (true_ij>=res_ijk$swate2-1.96*res_ijk$se))
      
      swate_coverage <- c(swate_coverage, coverage_ijk)
      
      swate_accept <- c(swate_accept, nrow(res_ijk_trunc)/1000)
    }
  }
}


res_con2 <- data.frame(beta_v,alpha_v, sample_size_v,swate_est,swate_bias,swate_rela_bias,swate_se,swate_coverage,swate_accept)
res_con2 <- round(res_con2,3)
write.csv(res_con2,"res_con2.csv")





##### 

###### Figure OS
res_plot <- res[res$beta_vec==1,]
res_plot <- res_plot %>% mutate(n=case_when(
  n==1000 ~ "n=1000",
  n==2000 ~ "n=2000",
  n==5000 ~ "n=5000",
  n==10000 ~ "n=10000"
),
n = fct_relevel(n, "n=1000", "n=2000", "n=5000", "n=10000")) %>% 
  mutate(prop=case_when(
    alpha_vec==1 ~ "11%",
    alpha_vec==2 ~ "22%",
    alpha_vec==3 ~ "32%",
    alpha_vec==4 ~ "66%"
  ))


true_beta1 <- data.frame(prop = c("11%", "22%", "32%","66%"),
                    true_swate = true$swate_true[true$beta_vec==1])


 ggplot(data = res_plot, aes(x = swate)) + geom_histogram() +
   facet_grid(n ~ prop) +  
   geom_vline(data = true_beta1,
              aes(xintercept = true_swate),
              color = 'red', linewidth = 1, linetype = 'dashed') +
   xlim(-5, 5)+
   theme_bw(base_size = 22) + xlab('')
 
 ggsave("graphs/simu_swate_os_con.png", width = 12, height = 12)
 
 
 
 
 
 ##### 
 
 ###### Figure EE
 res_plot <- res[res$beta_vec==1,]
 res_plot <- res_plot %>% mutate(n=case_when(
   n==1000 ~ "n=1000",
   n==2000 ~ "n=2000",
   n==5000 ~ "n=5000",
   n==10000 ~ "n=10000"
 ),
 n = fct_relevel(n, "n=1000", "n=2000", "n=5000", "n=10000")) %>% 
   mutate(prop=case_when(
     alpha_vec==1 ~ "11%",
     alpha_vec==2 ~ "22%",
     alpha_vec==3 ~ "32%",
     alpha_vec==4 ~ "66%"
   ))
 
 
 true_beta1 <- data.frame(prop = c("11%", "22%", "32%","66%"),
                          true_swate = true$swate_true[true$beta_vec==1])
 
 
 ggplot(data = res_plot, aes(x = swate2)) + geom_histogram() +
   facet_grid(n ~ prop) +  
   geom_vline(data = true_beta1,
              aes(xintercept = true_swate),
              color = 'red', linewidth = 1, linetype = 'dashed') +
   xlim(-5, 5)+
   theme_bw(base_size = 22) + xlab('')
 
 ggsave("graphs/simu_swate_ee_con.png", width = 12, height = 12)
 

 # ggsave("graphs/simu_swate_con_pos.png", width = 15, height = 10)
# library(ggplot2)
# library(latex2exp)
# k <- seq(1, 54, 3)
# k1 <- k + 1
# k2 <- k + 2
# 
# itt2 <- 0.1164
# itt1 <- 0.1167
# itt3 <- 0.1164
# 
# data1 <- data[, k]
# 
# data2 <- as.vector(t(data1))
# data3 <- data.frame(est = data2,
#                     tp = rep(c('1. GT', '2. Naive 1', '3. Naive 2', '4. Wald', '5. EIF par', '6. EIF gam'), length(data2)/6),
#                     overlap = rep(rep(c("1. Poor overlap", "2. Limited overlap", "3. Sufficient overlap"), each = 6), length(data2)/18))
# 
# 
# data3[sapply(data3, is.character)] <- lapply(data3[sapply(data3, is.character)], as.factor)
# data3$tp <- factor(data3$tp,labels=c('1. GT'=parse(text=TeX('$\\widehat{ITT}_{hypo}$')),
#                                      '2. Naive 1'=parse(text=TeX('$\\widehat{ITT}_{const, 1}$')),
#                                      '3. Naive 2'=parse(text=TeX('$\\widehat{ITT}_{const, 2}$')),
#                                      '4. Wald'=parse(text=TeX('$\\widehat{ITT}_{reg, par}$')),
#                                      '5. EIF par'=parse(text=TeX('$\\widehat{ITT}_{EIF, par}')),
#                                      '6. EIF gam'=parse(text=TeX('$\\widehat{ITT}_{EIF, gam}'))))
# 
# GT500 <- data.frame(overlap = c("1. Poor overlap", "2. Limited overlap", "3. Sufficient overlap"),
#                     true_ITT = c(itt1, itt2, itt3))
# 
# GT500[sapply(GT500, is.character)] <- lapply(GT500[sapply(GT500, is.character)], as.factor)
# 
# ggplot(data = data3, aes(x = est)) + geom_histogram() +
#   facet_grid(tp ~ overlap, labeller = labeller(tp = label_parsed)) +  
#   xlim(-0.1, 0.4) +
#   geom_vline(data = GT500, aes(xintercept = true_ITT), color = 'red', size = 1.5, linetype = 'dashed') +
#   theme_bw(base_size = 22) + xlab('')

###############################################################################
#################################### Binary case ##############################
###############################################################################
 ##### Continuous case
 swate_est <- c()
 swate_bias <- c()
 swate_rela_bias <- c()
 swate_se <- c()
 swate_coverage <- c()
 swate_accept <- c()
 beta_v <- c()
 alpha_v <- c()
 sample_size_v <- c()
 
 list_res <- c()
 
 for (i in c(1:1000)) {
   sim_i <- read.csv(paste0("output2/sim_",i,".csv"), sep = " ")
   list_res[[i]] <- sim_i
 }
 
 res_matrix <- do.call(rbind,list_res)
 colnames(res_matrix) <- c("swate","swate2","se","n","beta_vec","alpha_vec")
 res <- as.data.frame(res_matrix)
 # res$type_1 <- rep(c(1,2,3),8000)
 # res_1000_beta_1 <- res[which((res$n==1000)&(res$type_1==1)&(res$type_2=="beta")),]
 
 sample_size <- c(1000, 2000, 5000, 10000)
 beta_vec <- c(1,2)
 alpha_vec <- c(1,2,3,4)
 
 
 
 
 true <- read.csv("true_bin.csv")
 
 
 
 ####### One-step based estimator
 for (i in c(1:length(beta_vec))) {
   # J <- length(unique(res$alpha_vec[which(res$beta_vec==beta_vec[i])]))
   for (j in c(1:length(alpha_vec))) {
     for (k in c(1:length(sample_size))) {
       beta_i <- beta_vec[i]
       alpha_j <- alpha_vec[j]
       size_k <- sample_size[k]
       
       beta_v <- c(beta_v,beta_i)
       alpha_v <- c(alpha_v,alpha_j)
       sample_size_v <- c(sample_size_v,size_k)
       
       res_ijk <- res[which((res$n==size_k)&(res$alpha_vec==alpha_j)&(res$beta_vec==beta_i)),]
       res_ijk_trunc <- res_ijk[(abs(res_ijk$swate)<=500),]
       true_ij <- true$swate_true[which((true$alpha_vec==alpha_j)&(true$beta_vec==beta_i))]
       
       swate_est <- c(swate_est,  mean(res_ijk_trunc$swate))
       swate_bias <- c(swate_bias, (mean(res_ijk_trunc$swate)-true_ij))
       swate_rela_bias <- c(swate_rela_bias, (mean(res_ijk_trunc$swate)-true_ij)/true_ij)
       
       swate_se <- c(swate_se,  winsorized_mean(res_ijk$se))
       
       coverage_ijk <- mean(1*(true_ij<=res_ijk$swate+1.96*res_ijk$se)*
                              (true_ij>=res_ijk$swate-1.96*res_ijk$se))
       
       swate_coverage <- c(swate_coverage, coverage_ijk)
       
       swate_accept <- c(swate_accept, nrow(res_ijk_trunc)/1000)
     }
   }
 }
 
 
 res_bin <- data.frame(beta_v,alpha_v, sample_size_v,swate_est,swate_bias,swate_rela_bias,swate_se,swate_coverage,swate_accept)
 res_bin <- round(res_bin,3)
 write.csv(res_bin,"res_bin.csv")
 
 
 ####### EE based estimator
 
 
 
 swate_est <- c()
 swate_bias <- c()
 swate_rela_bias <- c()
 swate_se <- c()
 swate_coverage <- c()
 swate_accept <- c()
 beta_v <- c()
 alpha_v <- c()
 sample_size_v <- c()
 
 
 
 for (i in c(1:length(beta_vec))) {
   # J <- length(unique(res$alpha_vec[which(res$beta_vec==beta_vec[i])]))
   for (j in c(1:length(alpha_vec))) {
     for (k in c(1:length(sample_size))) {
       beta_i <- beta_vec[i]
       alpha_j <- alpha_vec[j]
       size_k <- sample_size[k]
       
       beta_v <- c(beta_v,beta_i)
       alpha_v <- c(alpha_v,alpha_j)
       sample_size_v <- c(sample_size_v,size_k)
       
       res_ijk <- res[which((res$n==size_k)&(res$alpha_vec==alpha_j)&(res$beta_vec==beta_i)),]
       res_ijk_trunc <- res_ijk[(abs(res_ijk$swate2)<=500),]
       true_ij <- true$swate_true[which((true$alpha_vec==alpha_j)&(true$beta_vec==beta_i))]
       
       swate_est <- c(swate_est,  mean(res_ijk_trunc$swate2))
       swate_bias <- c(swate_bias, (mean(res_ijk$swate2)-true_ij))
       swate_rela_bias <- c(swate_rela_bias, (mean(res_ijk$swate2)-true_ij)/true_ij)
       
       swate_se <- c(swate_se,  winsorized_mean(res_ijk$se))
       
       coverage_ijk <- mean(1*(true_ij<=res_ijk$swate2+1.96*res_ijk$se)*
                              (true_ij>=res_ijk$swate2-1.96*res_ijk$se))
       
       swate_coverage <- c(swate_coverage, coverage_ijk)
       
       swate_accept <- c(swate_accept, nrow(res_ijk_trunc)/1000)
     }
   }
 }
 
 
 res_bin2 <- data.frame(beta_v,alpha_v, sample_size_v,swate_est,swate_bias,swate_rela_bias,swate_se,swate_coverage,swate_accept)
 res_bin2 <- round(res_bin2,3)
 write.csv(res_bin2,"res_bin2.csv")
 
 
 
 
 
 ##### 
 
 ###### Figure OS
 res_plot <- res[res$beta_vec==1,]
 res_plot <- res_plot %>% mutate(n=case_when(
   n==1000 ~ "n=1000",
   n==2000 ~ "n=2000",
   n==5000 ~ "n=5000",
   n==10000 ~ "n=10000"
 ),
 n = fct_relevel(n, "n=1000", "n=2000", "n=5000", "n=10000")) %>% 
   mutate(prop=case_when(
     alpha_vec==1 ~ "11%",
     alpha_vec==2 ~ "22%",
     alpha_vec==3 ~ "32%",
     alpha_vec==4 ~ "66%"
   ))
 
 
 true_beta1 <- data.frame(prop = c("11%", "22%", "32%","66%"),
                          true_swate = true$swate_true[true$beta_vec==1])
 
 
 ggplot(data = res_plot, aes(x = swate)) + geom_histogram() +
   facet_grid(n ~ prop) +  
   geom_vline(data = true_beta1,
              aes(xintercept = true_swate),
              color = 'red', linewidth = 1, linetype = 'dashed') +
   xlim(-5, 5)+
   theme_bw(base_size = 22) + xlab('')
 
 ggsave("graphs/simu_swate_os_bin.png", width = 12, height = 12)
 
 
 
 
 
 ##### 
 
 ###### Figure EE
 res_plot <- res[res$beta_vec==1,]
 res_plot <- res_plot %>% mutate(n=case_when(
   n==1000 ~ "n=1000",
   n==2000 ~ "n=2000",
   n==5000 ~ "n=5000",
   n==10000 ~ "n=10000"
 ),
 n = fct_relevel(n, "n=1000", "n=2000", "n=5000", "n=10000")) %>% 
   mutate(prop=case_when(
     alpha_vec==1 ~ "11%",
     alpha_vec==2 ~ "22%",
     alpha_vec==3 ~ "32%",
     alpha_vec==4 ~ "66%"
   ))
 
 
 true_beta1 <- data.frame(prop = c("11%", "22%", "32%","66%"),
                          true_swate = true$swate_true[true$beta_vec==1])
 
 
 ggplot(data = res_plot, aes(x = swate2)) + geom_histogram() +
   facet_grid(n ~ prop) +  
   geom_vline(data = true_beta1,
              aes(xintercept = true_swate),
              color = 'red', linewidth = 1, linetype = 'dashed') +
   xlim(-5, 5)+
   theme_bw(base_size = 22) + xlab('')
 
 ggsave("graphs/simu_swate_ee_bin.png", width = 12, height = 12)
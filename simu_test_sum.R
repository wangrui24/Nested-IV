# theme_bw(base_size = 25)
# scale_color_viridis_d
library(tidyverse)
library(reshape2)
library(ggpubr)


list_res <- list()
for (i in c(1:1000)) {
  sim_i <- read.csv(paste0("output_test_wald/sim_",i,".csv"), sep = " ")
  list_res[[i]] <- sim_i
}

res_matrix <- do.call(rbind,list_res)


colnames(res_matrix) <- c(as.character(round(seq(1,0,-0.05),2)),"b1","b2","b3",
                          "se1","se2","se3","error","n","beta","alpha","test","type")
res <- as.data.frame(res_matrix)
res <- res[res$error=="no error",]

res_whole <- res
# 
x <- res_whole$b1[which((res_whole$test == "test 2")&(res_whole$beta==1)&
                     (res_whole$alpha==1)&(res_whole$n==20000)&
                     (res_whole$type == "ee"))]

quantile(x)

x <- res_whole$b1[which((res_whole$test == "test 2")&(res_whole$beta==2)&
                          (res_whole$alpha==1)&(res_whole$n==20000)&
                          (res_whole$type == "ee"))]

quantile(x)

x <- res_whole$b1[which((res_whole$test == "test 2")&(res_whole$beta==3)&
                          (res_whole$alpha==1)&(res_whole$n==20000)&
                          (res_whole$type == "ee"))]

quantile(x)


x <- res_whole$b1[which((res_whole$test == "test 2")&(res_whole$beta==3)&
                          (res_whole$alpha==1)&(res_whole$n==20000)&
                          (res_whole$type == "ee"))]

quantile(x)

x <- res_whole$b1[which((res_whole$test == "test 1")&(res_whole$beta==3)&
                          (res_whole$alpha==4)&(res_whole$n==20000)&
                          (res_whole$type == "ee"))]

quantile(x)

x <- res_whole$b2[which((res_whole$test == "test 1")&(res_whole$beta==3)&
                          (res_whole$alpha==4)&(res_whole$n==20000)&
                          (res_whole$type == "ee"))]

quantile(x)

x <- res_whole$b3[which((res_whole$test == "test 1")&(res_whole$beta==3)&
                          (res_whole$alpha==4)&(res_whole$n==20000)&
                          (res_whole$type == "ee"))]

quantile(x)
# 

#################################
# one step

res <- res_whole[res_whole$type=="os",]

sample_size <- c(2000, 5000, 10000, 15000, 20000)

beta_vec <- c(1,2)
alpha_vec <- c(1,2,3,4,5,6)
test_vec <- c("test 1", "test 2","test 3")

reject_rate_1 <- c()
reject_rate_0.95 <- c()
reject_rate_0.90 <- c()
reject_rate_0.85 <- c()
reject_rate_0.80 <- c()
reject_rate_0.75 <- c()
reject_rate_0.70 <- c()
reject_rate_0.65 <- c()
reject_rate_0.60 <- c()
reject_rate_0.55 <- c()
reject_rate_0.50 <- c()
reject_rate_0.45 <- c()
reject_rate_0.40 <- c()
reject_rate_0.35 <- c()
reject_rate_0.30 <- c()
reject_rate_0.25 <- c()
reject_rate_0.20 <- c()
reject_rate_0.15 <- c()
reject_rate_0.10 <- c()
reject_rate_0.05 <- c()
reject_rate_0 <- c()

error_rate <- c()

# b1_est <- c()
# se1 <- c()
# coverage_1 <- c()
# 
# b2_est <- c()
# se2 <- c()
# coverage_2 <- c()
# 
# b3_est <- c()
# se3 <- c()
# coverage_3 <- c()

# accept <- c()

n_v <- c()
b_v <- c()
a_v <- c()
test_v <- c()

# beta_list <- list(c(1,2,2),c(4,4,4))
# true_list <- list(c(0,0,0),c(-3,-2,-2))
for (l in c(1:3)) {
  for (i in c(1:3)){
    # true <- true_list[[i]]
    for (j in c(1:6)) {
      
      for (k in c(1:length(sample_size))) {
        
        
        test_l <- test_vec[l]
        size_k <- sample_size[k]
        
        res_ijk <- res[which((res$n==size_k)&(res$beta==i)&(res$alpha==j)&(res$test==test_l)),]
        error_rate <- c(error_rate, nrow(res_ijk)/1000)
        
        # accept <- c(accept, (1-mean(abs(res_ijk$b1)>1000)))
        
        # res_ijk <- res_ijk[which(abs(res_ijk$b1)<=1000),]
        
        reject_rate_1 <- c(reject_rate_1, mean(res_ijk$`1`))
        reject_rate_0.95 <- c(reject_rate_0.95, mean(res_ijk$`0.95`))
        reject_rate_0.90 <- c(reject_rate_0.90, mean(res_ijk$`0.9`))
        reject_rate_0.85 <- c(reject_rate_0.85, mean(res_ijk$`0.85`))
        reject_rate_0.80 <- c(reject_rate_0.80, mean(res_ijk$`0.8`))
        reject_rate_0.75 <- c(reject_rate_0.75, mean(res_ijk$`0.75`))
        reject_rate_0.70 <- c(reject_rate_0.70, mean(res_ijk$`0.7`))
        reject_rate_0.65 <- c(reject_rate_0.65, mean(res_ijk$`0.65`))
        reject_rate_0.60 <- c(reject_rate_0.60, mean(res_ijk$`0.6`))
        reject_rate_0.55 <- c(reject_rate_0.55, mean(res_ijk$`0.55`))
        reject_rate_0.50 <- c(reject_rate_0.50, mean(res_ijk$`0.5`))
        reject_rate_0.45 <- c(reject_rate_0.45, mean(res_ijk$`0.45`))
        reject_rate_0.40 <- c(reject_rate_0.40, mean(res_ijk$`0.4`))
        reject_rate_0.35 <- c(reject_rate_0.35, mean(res_ijk$`0.35`))
        reject_rate_0.30 <- c(reject_rate_0.30, mean(res_ijk$`0.3`))
        reject_rate_0.25 <- c(reject_rate_0.25, mean(res_ijk$`0.25`))
        reject_rate_0.20 <- c(reject_rate_0.20, mean(res_ijk$`0.2`))
        reject_rate_0.15 <- c(reject_rate_0.15, mean(res_ijk$`0.15`))
        reject_rate_0.10 <- c(reject_rate_0.10, mean(res_ijk$`0.1`))
        reject_rate_0.05 <- c(reject_rate_0.05, mean(res_ijk$`0.05`))
        reject_rate_0 <- c(reject_rate_0, mean(res_ijk$`0`))
        
        # b1_est <- c(b1_est,mean(res_ijk$b1))
        # se1 <- c(se1,mean(res_ijk$se1))
        # coverage_1 <- c(coverage_1,mean(1*(true[1]<=res_ijk$b1+1.96*res_ijk$se1)*
        #                      (true[1]>=res_ijk$b1-1.96*res_ijk$se1)))
        # 
        # 
        # b2_est <- c(b2_est,mean(res_ijk$b2))
        # se2 <- c(se2,mean(res_ijk$se2))
        # coverage_2 <- c(coverage_2,mean(1*(true[2]<=res_ijk$b2+1.96*res_ijk$se2)*
        #                                   (true[2]>=res_ijk$b2-1.96*res_ijk$se2)))
        # 
        # 
        # 
        # b3_est <- c(b3_est,mean(res_ijk$b3))
        # se3 <- c(se3,mean(res_ijk$se3))
        # coverage_3 <- c(coverage_3,mean(1*(true[3]<=res_ijk$b3+1.96*res_ijk$se3)*
        #                                   (true[3]>=res_ijk$b3-1.96*res_ijk$se3)))
        
        n_v <- c(n_v,size_k)
        b_v <- c(b_v,i)
        a_v <- c(a_v,j)
        test_v <- c(test_v, test_l)
      }
    }
  }
}
res_dat <- data.frame(#b1_est, se1, coverage_1,b2_est, se2, coverage_2,b3_est, se3, coverage_3, accept,
  test_v,b_v,a_v,n_v,error_rate,reject_rate_1,
  reject_rate_0.95,
  reject_rate_0.90,
  reject_rate_0.85,
  reject_rate_0.80,
  reject_rate_0.75,
  reject_rate_0.70,
  reject_rate_0.65,
  reject_rate_0.60,
  reject_rate_0.55,
  reject_rate_0.50,
  reject_rate_0.45,
  reject_rate_0.40,
  reject_rate_0.35,
  reject_rate_0.30,
  reject_rate_0.25,
  reject_rate_0.20,
  reject_rate_0.15,
  reject_rate_0.10,
  reject_rate_0.05,reject_rate_0)

# res_dat_round <- round(res_dat,3)

write.csv(res_dat,"os_res_test_dat.csv")

# size plot
res_size <- res_dat[((res_dat$b_v==1)),]
res_size <- res_size[,c("n_v","test_v", "a_v","reject_rate_1","reject_rate_0.95","reject_rate_0.90",
                        "reject_rate_0.85",
                        "reject_rate_0.80",
                        "reject_rate_0.75",
                        "reject_rate_0.70",
                        "reject_rate_0.65",
                        "reject_rate_0.60",
                        "reject_rate_0.55",
                        "reject_rate_0.50",
                        "reject_rate_0.45",
                        "reject_rate_0.40",
                        "reject_rate_0.35",
                        "reject_rate_0.30",
                        "reject_rate_0.25",
                        "reject_rate_0.20",
                        "reject_rate_0.15",
                        "reject_rate_0.10",
                        "reject_rate_0.05","reject_rate_0")]

dat_plot <- melt(res_size, id.vars = c("n_v","test_v","a_v"))
dat_plot$n <- dat_plot$n_v
dat_plot$size <- rep(seq(1,0,-0.05),rep(90,length(seq(1,0,-0.05))))
dat_plot<- dat_plot %>% 
  mutate(Setting = case_when(
    a_v  == 1 ~ "SW% = 81%",
    a_v  == 2 ~ "SW% = 72%",
    a_v  == 3 ~ "SW% = 54%",
    a_v  == 4 ~ "SW% = 36%",
    a_v  == 5 ~ "SW% = 18%",
    a_v  == 6 ~ "SW% = 9%",
  ),
  Setting = fct_relevel(Setting, "SW% = 9%", "SW% = 18%", "SW% = 36%", "SW% = 54%",
                        "SW% = 72%","SW% = 81%"))

fig_size <- ggplot(data = dat_plot, aes(x=size,y = value, group = n,color = n))+
  facet_grid(Setting ~ test_v) + 
  geom_point()+theme_bw()+
  geom_line()+
  scale_color_gradient(limits = c(0,23000), breaks = c(2000, 5000, 10000, 15000, 20000),
                       low = "#43CD80", high = "#473C8B", guide = "colorbar")+
  guides(color = guide_colourbar(barwidth = 14, barheight = 0.7))+
  scale_x_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  xlab("Nominal Type-1 Error Level")+
  ylab("Rejection Probability")+
  geom_abline(slope=1, intercept = 0, color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

ggsave("graphs/os_size_plot_test.png", width = 8, height = 10)

# # power plot
# res_power <- res_dat[res_dat$b_v==2,]
# res_power <- res_power[,c("n_v","reject_rate_1","reject_rate_0.95","reject_rate_0.90",
#                         "reject_rate_0.85",
#                         "reject_rate_0.80",
#                         "reject_rate_0.75",
#                         "reject_rate_0.70",
#                         "reject_rate_0.65",
#                         "reject_rate_0.60",
#                         "reject_rate_0.55",
#                         "reject_rate_0.50",
#                         "reject_rate_0.45",
#                         "reject_rate_0.40",
#                         "reject_rate_0.35",
#                         "reject_rate_0.30",
#                         "reject_rate_0.25",
#                         "reject_rate_0.20",
#                         "reject_rate_0.15",
#                         "reject_rate_0.10",
#                         "reject_rate_0.05","reject_rate_0")]
# 
# dat_plot <- melt(res_power, id.vars = "n_v")
# dat_plot$n <- dat_plot$n_v
# dat_plot$size <- rep(seq(1,0,-0.05),rep(6,length(seq(1,0,-0.05))))
# 
# fig_power <- ggplot(data = dat_plot, aes(x=size,y = value, group = n,color = n))+
#   geom_point()+
#   geom_line()+
#   scale_color_gradient(limits = c(0,23000), breaks = c(1000, 2000, 5000, 10000, 15000, 20000),
#                        low = "#43CD80", high = "#473C8B", guide = "colorbar")+
#   guides(color = guide_colourbar(barwidth = 0.7, barheight = 14))+
#   scale_x_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
#   scale_y_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
#   xlab("Nominal Type-1 Error Level")+
#   ylab("Rejection Probability")+
#   geom_abline(slope=1, intercept = 0, color = "red", linewidth = 1,linetype=2)+
#   theme_bw()
# 
# 
# 
# ggsave("graphs/power_plot.png", width = 5, height = 5)
# 
# fig_test_para <- ggarrange(fig_size,fig_power, nrow = 2,labels="auto")
# ggsave("graphs/fig_test_para.png", width = 9, height = 12)



# Power graph
# pick the size 0.05 test
res_power <- res_dat[((res_dat$b_v>=2)), c("test_v","b_v","a_v","n_v","reject_rate_0.05")]
res_power$prop_swi <- rep(rep(c(0.81, 0.72, 0.54, 0.36, 0.18, 0.09),rep(5,6)),6)
res_power$tests <- res_power$test_v

res_power<- res_power %>% 
  mutate(n = case_when(
    n_v  == 2000 ~ "n = 2000",
    n_v  == 5000 ~ "n = 5000",
    n_v  == 10000 ~ "n = 10000",
    n_v  == 15000 ~ "n = 15000",
    n_v  == 20000 ~ "n = 20000",
  ),
  n = fct_relevel(n, "n = 2000","n = 5000","n = 10000","n = 15000","n = 20000")) %>% 
  mutate(Setting = case_when(
    b_v  == 2 ~ "(1.5, 2.5, 2.5)",
    b_v  == 3 ~ "(2, 3, 3)",
  ),
  Setting = fct_relevel(Setting, "(1.5, 2.5, 2.5)", "(2, 3, 3)"))

fig_power <- ggplot(data = res_power, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

res_power_2 <- res_power[((res_power$n=="n = 2000")|(res_power$n=="n = 5000")|
                            (res_power$n=="n = 10000")),]
fig_power <- ggplot(data = res_power_2, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")
ggsave("graphs/os_power_plot_test.png", width = 10, height = 7)
ggsave("graphs/os_power_plot_test_2.png", width = 7, height = 9)







###################################################################################
###################################################################################
###################################################################################
###################################################################################
###################################################################################
############### Estimating equation

res <- res_whole[res_whole$type=="ee",]

sample_size <- c(2000, 5000, 10000, 15000, 20000)

beta_vec <- c(1,2)
alpha_vec <- c(1,2,3,4,5,6)
test_vec <- c("test 1", "test 2","test 3")

reject_rate_1 <- c()
reject_rate_0.95 <- c()
reject_rate_0.90 <- c()
reject_rate_0.85 <- c()
reject_rate_0.80 <- c()
reject_rate_0.75 <- c()
reject_rate_0.70 <- c()
reject_rate_0.65 <- c()
reject_rate_0.60 <- c()
reject_rate_0.55 <- c()
reject_rate_0.50 <- c()
reject_rate_0.45 <- c()
reject_rate_0.40 <- c()
reject_rate_0.35 <- c()
reject_rate_0.30 <- c()
reject_rate_0.25 <- c()
reject_rate_0.20 <- c()
reject_rate_0.15 <- c()
reject_rate_0.10 <- c()
reject_rate_0.05 <- c()
reject_rate_0 <- c()

error_rate <- c()

# b1_est <- c()
# se1 <- c()
# coverage_1 <- c()
# 
# b2_est <- c()
# se2 <- c()
# coverage_2 <- c()
# 
# b3_est <- c()
# se3 <- c()
# coverage_3 <- c()

# accept <- c()

n_v <- c()
b_v <- c()
a_v <- c()
test_v <- c()

# beta_list <- list(c(1,2,2),c(4,4,4))
# true_list <- list(c(0,0,0),c(-3,-2,-2))
for (l in c(1:3)) {
  for (i in c(1:3)){
    # true <- true_list[[i]]
    for (j in c(1:6)) {
      
      for (k in c(1:length(sample_size))) {
        
        
        test_l <- test_vec[l]
        size_k <- sample_size[k]
        
        res_ijk <- res[which((res$n==size_k)&(res$beta==i)&(res$alpha==j)&(res$test==test_l)),]
        error_rate <- c(error_rate, nrow(res_ijk)/1000)
        
        # accept <- c(accept, (1-mean(abs(res_ijk$b1)>1000)))
        
        # res_ijk <- res_ijk[which(abs(res_ijk$b1)<=1000),]
        
        reject_rate_1 <- c(reject_rate_1, mean(res_ijk$`1`))
        reject_rate_0.95 <- c(reject_rate_0.95, mean(res_ijk$`0.95`))
        reject_rate_0.90 <- c(reject_rate_0.90, mean(res_ijk$`0.9`))
        reject_rate_0.85 <- c(reject_rate_0.85, mean(res_ijk$`0.85`))
        reject_rate_0.80 <- c(reject_rate_0.80, mean(res_ijk$`0.8`))
        reject_rate_0.75 <- c(reject_rate_0.75, mean(res_ijk$`0.75`))
        reject_rate_0.70 <- c(reject_rate_0.70, mean(res_ijk$`0.7`))
        reject_rate_0.65 <- c(reject_rate_0.65, mean(res_ijk$`0.65`))
        reject_rate_0.60 <- c(reject_rate_0.60, mean(res_ijk$`0.6`))
        reject_rate_0.55 <- c(reject_rate_0.55, mean(res_ijk$`0.55`))
        reject_rate_0.50 <- c(reject_rate_0.50, mean(res_ijk$`0.5`))
        reject_rate_0.45 <- c(reject_rate_0.45, mean(res_ijk$`0.45`))
        reject_rate_0.40 <- c(reject_rate_0.40, mean(res_ijk$`0.4`))
        reject_rate_0.35 <- c(reject_rate_0.35, mean(res_ijk$`0.35`))
        reject_rate_0.30 <- c(reject_rate_0.30, mean(res_ijk$`0.3`))
        reject_rate_0.25 <- c(reject_rate_0.25, mean(res_ijk$`0.25`))
        reject_rate_0.20 <- c(reject_rate_0.20, mean(res_ijk$`0.2`))
        reject_rate_0.15 <- c(reject_rate_0.15, mean(res_ijk$`0.15`))
        reject_rate_0.10 <- c(reject_rate_0.10, mean(res_ijk$`0.1`))
        reject_rate_0.05 <- c(reject_rate_0.05, mean(res_ijk$`0.05`))
        reject_rate_0 <- c(reject_rate_0, mean(res_ijk$`0`))
        
        # b1_est <- c(b1_est,mean(res_ijk$b1))
        # se1 <- c(se1,mean(res_ijk$se1))
        # coverage_1 <- c(coverage_1,mean(1*(true[1]<=res_ijk$b1+1.96*res_ijk$se1)*
        #                      (true[1]>=res_ijk$b1-1.96*res_ijk$se1)))
        # 
        # 
        # b2_est <- c(b2_est,mean(res_ijk$b2))
        # se2 <- c(se2,mean(res_ijk$se2))
        # coverage_2 <- c(coverage_2,mean(1*(true[2]<=res_ijk$b2+1.96*res_ijk$se2)*
        #                                   (true[2]>=res_ijk$b2-1.96*res_ijk$se2)))
        # 
        # 
        # 
        # b3_est <- c(b3_est,mean(res_ijk$b3))
        # se3 <- c(se3,mean(res_ijk$se3))
        # coverage_3 <- c(coverage_3,mean(1*(true[3]<=res_ijk$b3+1.96*res_ijk$se3)*
        #                                   (true[3]>=res_ijk$b3-1.96*res_ijk$se3)))
        
        n_v <- c(n_v,size_k)
        b_v <- c(b_v,i)
        a_v <- c(a_v,j)
        test_v <- c(test_v, test_l)
      }
    }
  }
}
res_dat <- data.frame(#b1_est, se1, coverage_1,b2_est, se2, coverage_2,b3_est, se3, coverage_3, accept,
  test_v,b_v,a_v,n_v,error_rate,reject_rate_1,
  reject_rate_0.95,
  reject_rate_0.90,
  reject_rate_0.85,
  reject_rate_0.80,
  reject_rate_0.75,
  reject_rate_0.70,
  reject_rate_0.65,
  reject_rate_0.60,
  reject_rate_0.55,
  reject_rate_0.50,
  reject_rate_0.45,
  reject_rate_0.40,
  reject_rate_0.35,
  reject_rate_0.30,
  reject_rate_0.25,
  reject_rate_0.20,
  reject_rate_0.15,
  reject_rate_0.10,
  reject_rate_0.05,reject_rate_0)

# res_dat_round <- round(res_dat,3)

write.csv(res_dat,"ee_res_test_dat.csv")

# size plot
res_size <- res_dat[((res_dat$b_v==1)),]
res_size <- res_size[,c("n_v","test_v", "a_v","reject_rate_1","reject_rate_0.95","reject_rate_0.90",
                        "reject_rate_0.85",
                        "reject_rate_0.80",
                        "reject_rate_0.75",
                        "reject_rate_0.70",
                        "reject_rate_0.65",
                        "reject_rate_0.60",
                        "reject_rate_0.55",
                        "reject_rate_0.50",
                        "reject_rate_0.45",
                        "reject_rate_0.40",
                        "reject_rate_0.35",
                        "reject_rate_0.30",
                        "reject_rate_0.25",
                        "reject_rate_0.20",
                        "reject_rate_0.15",
                        "reject_rate_0.10",
                        "reject_rate_0.05","reject_rate_0")]

dat_plot <- melt(res_size, id.vars = c("n_v","test_v","a_v"))
dat_plot$n <- dat_plot$n_v
dat_plot$size <- rep(seq(1,0,-0.05),rep(90,length(seq(1,0,-0.05))))
dat_plot<- dat_plot %>% 
  mutate(Setting = case_when(
    a_v  == 1 ~ "SW% = 81%",
    a_v  == 2 ~ "SW% = 72%",
    a_v  == 3 ~ "SW% = 54%",
    a_v  == 4 ~ "SW% = 36%",
    a_v  == 5 ~ "SW% = 18%",
    a_v  == 6 ~ "SW% = 9%",
  ),
  Setting = fct_relevel(Setting, "SW% = 9%", "SW% = 18%", "SW% = 36%", "SW% = 54%",
                        "SW% = 72%","SW% = 81%"))

fig_size <- ggplot(data = dat_plot, aes(x=size,y = value, group = n,color = n))+
  facet_grid(Setting ~ test_v) + 
  geom_point()+theme_bw()+
  geom_line()+
  scale_color_gradient(limits = c(0,23000), breaks = c(2000, 5000, 10000, 15000, 20000),
                       low = "#43CD80", high = "#473C8B", guide = "colorbar")+
  guides(color = guide_colourbar(barwidth = 14, barheight = 0.7))+
  scale_x_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  xlab("Nominal Type-1 Error Level")+
  ylab("Rejection Probability")+
  geom_abline(slope=1, intercept = 0, color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

ggsave("graphs/ee_size_plot_test.png", width = 8, height = 10)

# # power plot
# res_power <- res_dat[res_dat$b_v==2,]
# res_power <- res_power[,c("n_v","reject_rate_1","reject_rate_0.95","reject_rate_0.90",
#                         "reject_rate_0.85",
#                         "reject_rate_0.80",
#                         "reject_rate_0.75",
#                         "reject_rate_0.70",
#                         "reject_rate_0.65",
#                         "reject_rate_0.60",
#                         "reject_rate_0.55",
#                         "reject_rate_0.50",
#                         "reject_rate_0.45",
#                         "reject_rate_0.40",
#                         "reject_rate_0.35",
#                         "reject_rate_0.30",
#                         "reject_rate_0.25",
#                         "reject_rate_0.20",
#                         "reject_rate_0.15",
#                         "reject_rate_0.10",
#                         "reject_rate_0.05","reject_rate_0")]
# 
# dat_plot <- melt(res_power, id.vars = "n_v")
# dat_plot$n <- dat_plot$n_v
# dat_plot$size <- rep(seq(1,0,-0.05),rep(6,length(seq(1,0,-0.05))))
# 
# fig_power <- ggplot(data = dat_plot, aes(x=size,y = value, group = n,color = n))+
#   geom_point()+
#   geom_line()+
#   scale_color_gradient(limits = c(0,23000), breaks = c(1000, 2000, 5000, 10000, 15000, 20000),
#                        low = "#43CD80", high = "#473C8B", guide = "colorbar")+
#   guides(color = guide_colourbar(barwidth = 0.7, barheight = 14))+
#   scale_x_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
#   scale_y_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
#   xlab("Nominal Type-1 Error Level")+
#   ylab("Rejection Probability")+
#   geom_abline(slope=1, intercept = 0, color = "red", linewidth = 1,linetype=2)+
#   theme_bw()
# 
# 
# 
# ggsave("graphs/power_plot.png", width = 5, height = 5)
# 
# fig_test_para <- ggarrange(fig_size,fig_power, nrow = 2,labels="auto")
# ggsave("graphs/fig_test_para.png", width = 9, height = 12)



# Power graph
# pick the size 0.05 test
res_power <- res_dat[((res_dat$b_v>=2)), c("test_v","b_v","a_v","n_v","reject_rate_0.05")]
res_power$prop_swi <- rep(rep(c(0.81, 0.72, 0.54, 0.36, 0.18, 0.09),rep(5,6)),6)
res_power$tests <- res_power$test_v

res_power<- res_power %>% 
  mutate(n = case_when(
    n_v  == 2000 ~ "n = 2000",
    n_v  == 5000 ~ "n = 5000",
    n_v  == 10000 ~ "n = 10000",
    n_v  == 15000 ~ "n = 15000",
    n_v  == 20000 ~ "n = 20000",
  ),
  n = fct_relevel(n, "n = 2000","n = 5000","n = 10000","n = 15000","n = 20000")) %>% 
  mutate(Setting = case_when(
    b_v  == 2 ~ "(1.5, 2.5, 2.5)",
    b_v  == 3 ~ "(2, 3, 3)",
  ),
  Setting = fct_relevel(Setting, "(1.5, 2.5, 2.5)", "(2, 3, 3)"))

fig_power <- ggplot(data = res_power, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

res_power_2 <- res_power[((res_power$n=="n = 2000")|(res_power$n=="n = 5000")|
                            (res_power$n=="n = 10000")),]
fig_power <- ggplot(data = res_power_2, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")
ggsave("graphs/ee_power_plot_test.png", width = 10, height = 7)
ggsave("graphs/ee_power_plot_test_2.png", width = 7, height = 9)


###########################################################################
##################################### KS test

library(tidyverse)
library(reshape2)
library(ggpubr)


list_res <- list()
for (i in c(1:1000)) {
  sim_i <- read.csv(paste0("output_test_ks/sim_",i,".csv"), sep = " ")
  list_res[[i]] <- sim_i
}

res_matrix <- do.call(rbind,list_res)

colnames(res_matrix) <- c(as.character(round(seq(1,0,-0.05),2)),"n","beta","alpha","test","type")
res <- as.data.frame(res_matrix)


res_whole <- res





sample_size <- c(2000,5000)
beta_vec <- c(1,2,3)
alpha_vec <- c(1,2,3,4,5,6)
type_vec <- c("ks","l2")
test_vec <- c("test 1", "test 2","test 3")

reject_rate_1 <- c()
reject_rate_0.95 <- c()
reject_rate_0.90 <- c()
reject_rate_0.85 <- c()
reject_rate_0.80 <- c()
reject_rate_0.75 <- c()
reject_rate_0.70 <- c()
reject_rate_0.65 <- c()
reject_rate_0.60 <- c()
reject_rate_0.55 <- c()
reject_rate_0.50 <- c()
reject_rate_0.45 <- c()
reject_rate_0.40 <- c()
reject_rate_0.35 <- c()
reject_rate_0.30 <- c()
reject_rate_0.25 <- c()
reject_rate_0.20 <- c()
reject_rate_0.15 <- c()
reject_rate_0.10 <- c()
reject_rate_0.05 <- c()
reject_rate_0 <- c()


n_v <- c()
b_v <- c()
a_v <- c()
test_v <- c()
type_v <- c()

# beta_list <- list(c(1,2,2),c(4,4,4))
# true_list <- list(c(0,0,0),c(-3,-2,-2))
for (q in c(1:length(type_vec))) {
  
  for (l in c(1:length(test_vec))) {
    for (i in c(1:length(beta_vec))){
      # true <- true_list[[i]]
      for (j in c(1:length(alpha_vec))) {
        
        for (k in c(1:length(sample_size))) {
          
          type_q <- type_vec[q]
          test_l <- test_vec[l]
          size_k <- sample_size[k]
          
          res_ijk <- res[which((res$n==size_k)&(res$beta==i)&(res$alpha==j)&(res$test==test_l)&(res$type==type_q)),]
          # error_rate <- c(error_rate, nrow(res_ijk)/1000)
          
          # accept <- c(accept, (1-mean(abs(res_ijk$b1)>1000)))
          
          # res_ijk <- res_ijk[which(abs(res_ijk$b1)<=1000),]
          
          reject_rate_1 <- c(reject_rate_1, mean(res_ijk$`1`))
          reject_rate_0.95 <- c(reject_rate_0.95, mean(res_ijk$`0.95`))
          reject_rate_0.90 <- c(reject_rate_0.90, mean(res_ijk$`0.9`))
          reject_rate_0.85 <- c(reject_rate_0.85, mean(res_ijk$`0.85`))
          reject_rate_0.80 <- c(reject_rate_0.80, mean(res_ijk$`0.8`))
          reject_rate_0.75 <- c(reject_rate_0.75, mean(res_ijk$`0.75`))
          reject_rate_0.70 <- c(reject_rate_0.70, mean(res_ijk$`0.7`))
          reject_rate_0.65 <- c(reject_rate_0.65, mean(res_ijk$`0.65`))
          reject_rate_0.60 <- c(reject_rate_0.60, mean(res_ijk$`0.6`))
          reject_rate_0.55 <- c(reject_rate_0.55, mean(res_ijk$`0.55`))
          reject_rate_0.50 <- c(reject_rate_0.50, mean(res_ijk$`0.5`))
          reject_rate_0.45 <- c(reject_rate_0.45, mean(res_ijk$`0.45`))
          reject_rate_0.40 <- c(reject_rate_0.40, mean(res_ijk$`0.4`))
          reject_rate_0.35 <- c(reject_rate_0.35, mean(res_ijk$`0.35`))
          reject_rate_0.30 <- c(reject_rate_0.30, mean(res_ijk$`0.3`))
          reject_rate_0.25 <- c(reject_rate_0.25, mean(res_ijk$`0.25`))
          reject_rate_0.20 <- c(reject_rate_0.20, mean(res_ijk$`0.2`))
          reject_rate_0.15 <- c(reject_rate_0.15, mean(res_ijk$`0.15`))
          reject_rate_0.10 <- c(reject_rate_0.10, mean(res_ijk$`0.1`))
          reject_rate_0.05 <- c(reject_rate_0.05, mean(res_ijk$`0.05`))
          reject_rate_0 <- c(reject_rate_0, mean(res_ijk$`0`))
          
          # b1_est <- c(b1_est,mean(res_ijk$b1))
          # se1 <- c(se1,mean(res_ijk$se1))
          # coverage_1 <- c(coverage_1,mean(1*(true[1]<=res_ijk$b1+1.96*res_ijk$se1)*
          #                      (true[1]>=res_ijk$b1-1.96*res_ijk$se1)))
          # 
          # 
          # b2_est <- c(b2_est,mean(res_ijk$b2))
          # se2 <- c(se2,mean(res_ijk$se2))
          # coverage_2 <- c(coverage_2,mean(1*(true[2]<=res_ijk$b2+1.96*res_ijk$se2)*
          #                                   (true[2]>=res_ijk$b2-1.96*res_ijk$se2)))
          # 
          # 
          # 
          # b3_est <- c(b3_est,mean(res_ijk$b3))
          # se3 <- c(se3,mean(res_ijk$se3))
          # coverage_3 <- c(coverage_3,mean(1*(true[3]<=res_ijk$b3+1.96*res_ijk$se3)*
          #                                   (true[3]>=res_ijk$b3-1.96*res_ijk$se3)))
          
          n_v <- c(n_v,size_k)
          b_v <- c(b_v,i)
          a_v <- c(a_v,j)
          test_v <- c(test_v, test_l)
          type_v <- c(type_v, type_q)
        }
      }
    }
  }
}
res_dat <- data.frame(#b1_est, se1, coverage_1,b2_est, se2, coverage_2,b3_est, se3, coverage_3, accept,
  type_v,test_v,b_v,a_v,n_v,reject_rate_1,
  reject_rate_0.95,
  reject_rate_0.90,
  reject_rate_0.85,
  reject_rate_0.80,
  reject_rate_0.75,
  reject_rate_0.70,
  reject_rate_0.65,
  reject_rate_0.60,
  reject_rate_0.55,
  reject_rate_0.50,
  reject_rate_0.45,
  reject_rate_0.40,
  reject_rate_0.35,
  reject_rate_0.30,
  reject_rate_0.25,
  reject_rate_0.20,
  reject_rate_0.15,
  reject_rate_0.10,
  reject_rate_0.05,reject_rate_0)

# res_dat_round <- round(res_dat,3)

write.csv(res_dat,"ks_res_test_dat.csv")









# size plot----ks
res_size <- res_dat[((res_dat$b_v==1)&(res_dat$type_v=="ks")),]
res_size <- res_size[,c("n_v","test_v", "a_v","reject_rate_1","reject_rate_0.95","reject_rate_0.90",
                        "reject_rate_0.85",
                        "reject_rate_0.80",
                        "reject_rate_0.75",
                        "reject_rate_0.70",
                        "reject_rate_0.65",
                        "reject_rate_0.60",
                        "reject_rate_0.55",
                        "reject_rate_0.50",
                        "reject_rate_0.45",
                        "reject_rate_0.40",
                        "reject_rate_0.35",
                        "reject_rate_0.30",
                        "reject_rate_0.25",
                        "reject_rate_0.20",
                        "reject_rate_0.15",
                        "reject_rate_0.10",
                        "reject_rate_0.05","reject_rate_0")]

dat_plot <- melt(res_size, id.vars = c("n_v","test_v","a_v"))
dat_plot$n <- dat_plot$n_v
dat_plot$size <- rep(seq(1,0,-0.05),rep(36,length(seq(1,0,-0.05))))
dat_plot<- dat_plot %>% 
  mutate(Setting = case_when(
    a_v  == 1 ~ "SW% = 81%",
    a_v  == 2 ~ "SW% = 72%",
    a_v  == 3 ~ "SW% = 54%",
    a_v  == 4 ~ "SW% = 36%",
    a_v  == 5 ~ "SW% = 18%",
    a_v  == 6 ~ "SW% = 9%",
  ),
  Setting = fct_relevel(Setting, "SW% = 9%", "SW% = 18%", "SW% = 36%", "SW% = 54%",
                        "SW% = 72%","SW% = 81%"))

fig_size <- ggplot(data = dat_plot, aes(x=size,y = value, group = n,color = n))+
  facet_grid(Setting ~ test_v) + 
  geom_point()+theme_bw()+
  geom_line()+
  scale_color_gradient(limits = c(0,10000), breaks = c(2000, 5000),
                       low = "#43CD80", high = "#473C8B", guide = "colorbar")+
  guides(color = guide_colourbar(barwidth = 14, barheight = 0.7))+
  scale_x_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  xlab("Nominal Type-1 Error Level")+
  ylab("Rejection Probability")+
  geom_abline(slope=1, intercept = 0, color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

ggsave("graphs/ks_size_plot_test.png", width = 8, height = 10)








# Power graph----ks
# pick the size 0.05 test
res_power <- res_dat[((res_dat$b_v>=2)&(res_dat$type_v=="ks")), c("test_v","b_v","a_v","n_v","reject_rate_0.05")]
res_power$prop_swi <- rep(rep(c(0.81, 0.72, 0.54, 0.36, 0.18, 0.09),rep(2,6)),6)
res_power$tests <- res_power$test_v

res_power<- res_power %>% 
  mutate(n = case_when(
    n_v  == 2000 ~ "n = 2000",
    n_v  == 5000 ~ "n = 5000",
    # n_v  == 10000 ~ "n = 10000",
    # n_v  == 15000 ~ "n = 15000",
    # n_v  == 20000 ~ "n = 20000",
  ),
  n = fct_relevel(n, "n = 2000","n = 5000")) %>% 
  mutate(Setting = case_when(
    b_v  == 2 ~ "(1.5, 2.5, 2.5)",
    b_v  == 3 ~ "(2, 3, 3)",
  ),
  Setting = fct_relevel(Setting, "(1.5, 2.5, 2.5)", "(2, 3, 3)"))

fig_power <- ggplot(data = res_power, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

res_power_2 <- res_power[((res_power$n=="n = 2000")|(res_power$n=="n = 5000")|
                            (res_power$n=="n = 10000")),]
fig_power <- ggplot(data = res_power_2, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")
ggsave("graphs/ks_power_plot_test.png", width = 10, height = 7)
ggsave("graphs/ks_power_plot_test_2.png", width = 7, height = 9)





# size plot----l2
res_size <- res_dat[((res_dat$b_v==1)&(res_dat$type_v=="l2")),]
res_size <- res_size[,c("n_v","test_v", "a_v","reject_rate_1","reject_rate_0.95","reject_rate_0.90",
                        "reject_rate_0.85",
                        "reject_rate_0.80",
                        "reject_rate_0.75",
                        "reject_rate_0.70",
                        "reject_rate_0.65",
                        "reject_rate_0.60",
                        "reject_rate_0.55",
                        "reject_rate_0.50",
                        "reject_rate_0.45",
                        "reject_rate_0.40",
                        "reject_rate_0.35",
                        "reject_rate_0.30",
                        "reject_rate_0.25",
                        "reject_rate_0.20",
                        "reject_rate_0.15",
                        "reject_rate_0.10",
                        "reject_rate_0.05","reject_rate_0")]

dat_plot <- melt(res_size, id.vars = c("n_v","test_v","a_v"))
dat_plot$n <- dat_plot$n_v
dat_plot$size <- rep(seq(1,0,-0.05),rep(36,length(seq(1,0,-0.05))))
dat_plot<- dat_plot %>% 
  mutate(Setting = case_when(
    a_v  == 1 ~ "SW% = 81%",
    a_v  == 2 ~ "SW% = 72%",
    a_v  == 3 ~ "SW% = 54%",
    a_v  == 4 ~ "SW% = 36%",
    a_v  == 5 ~ "SW% = 18%",
    a_v  == 6 ~ "SW% = 9%",
  ),
  Setting = fct_relevel(Setting, "SW% = 9%", "SW% = 18%", "SW% = 36%", "SW% = 54%",
                        "SW% = 72%","SW% = 81%"))

fig_size <- ggplot(data = dat_plot, aes(x=size,y = value, group = n,color = n))+
  facet_grid(Setting ~ test_v) + 
  geom_point()+theme_bw()+
  geom_line()+
  scale_color_gradient(limits = c(0,10000), breaks = c(2000, 5000),
                       low = "#43CD80", high = "#473C8B", guide = "colorbar")+
  guides(color = guide_colourbar(barwidth = 14, barheight = 0.7))+
  scale_x_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.1),limits = c(0,1))+
  xlab("Nominal Type-1 Error Level")+
  ylab("Rejection Probability")+
  geom_abline(slope=1, intercept = 0, color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

ggsave("graphs/l2_size_plot_test.png", width = 8, height = 10)








# Power graph----l2
# pick the size 0.05 test
res_power <- res_dat[((res_dat$b_v>=2)&(res_dat$type_v=="l2")), c("test_v","b_v","a_v","n_v","reject_rate_0.05")]
res_power$prop_swi <- rep(rep(c(0.81, 0.72, 0.54, 0.36, 0.18, 0.09),rep(2,6)),6)
res_power$tests <- res_power$test_v

res_power<- res_power %>% 
  mutate(n = case_when(
    n_v  == 2000 ~ "n = 2000",
    n_v  == 5000 ~ "n = 5000",
    # n_v  == 10000 ~ "n = 10000",
    # n_v  == 15000 ~ "n = 15000",
    # n_v  == 20000 ~ "n = 20000",
  ),
  n = fct_relevel(n, "n = 2000","n = 5000")) %>% 
  mutate(Setting = case_when(
    b_v  == 2 ~ "(1.5, 2.5, 2.5)",
    b_v  == 3 ~ "(2, 3, 3)",
  ),
  Setting = fct_relevel(Setting, "(1.5, 2.5, 2.5)", "(2, 3, 3)"))

fig_power <- ggplot(data = res_power, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")

res_power_2 <- res_power[((res_power$n=="n = 2000")|(res_power$n=="n = 5000")|
                            (res_power$n=="n = 10000")),]
fig_power <- ggplot(data = res_power_2, aes(x=prop_swi,y = reject_rate_0.05, group = tests,color = tests))+
  facet_grid(n~Setting) + theme_bw(base_size = 22)+
  geom_point(size = 1.5)+
  geom_line()+
  scale_color_manual(values=c("#43CD80","#330099", "#990000"))+
  scale_x_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  scale_y_continuous(breaks = seq(0,1,0.2),limits = c(0,1))+
  xlab("Proportion of SW")+
  ylab("Rejection Probability")+
  geom_hline(aes(yintercept =0.05), color = "red", linewidth = 1,linetype=2)+
  theme(legend.position = "bottom")
ggsave("graphs/l2_power_plot_test.png", width = 10, height = 7)
ggsave("graphs/l2_power_plot_test_2.png", width = 7, height = 9)


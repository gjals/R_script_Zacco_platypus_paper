

# Read tps data & fish record ------------------------------------------------------------------------


sessionInfo() 
rm(list = ls())


pacman::p_load(tidyverse) 
#devtools::install_github("geomorphR/geomorph", ref = "Stable", build_vignettes = TRUE)
library(geomorph)

mancheon_tps <- readland.tps("../input_data/tps/mancheon_ver2.tps", specID= "imageID")
mancheon_record <- readxl::read_excel("../input_data/record/mancheon.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(mancheon_tps)[[3]]) %>%
  mutate(stream_name= "mancheon")

gongji_tps <- readland.tps("../input_data/tps/gongji_ver2.tps", specID= "imageID")
gongji_record <- readxl::read_excel("../input_data/record/gongji.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(gongji_tps)[[3]]) %>%
  mutate(stream_name= "gongji") 

yulmun_tps <- readland.tps("../input_data/tps/yulmun_ver2.tps", specID= "imageID")
yulmun_record <- readxl::read_excel("../input_data/record/yulmun.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(yulmun_tps)[[3]]) %>%
  mutate(stream_name= "yulmun")

palmi_tps <- readland.tps("../input_data/tps/palmi_ver2.tps", specID= "imageID")
palmi_record <- readxl::read_excel("../input_data/record/palmi.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(palmi_tps)[[3]]) %>%
  mutate(stream_name= "palmi") 

seomgang_tps <- readland.tps("../input_data/tps/seomgang_ver2.tps", specID= "imageID")
seomgang_record <- readxl::read_excel("../input_data/record/seomgang.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(seomgang_tps)[[3]]) %>%
  mutate(stream_name= "seomgang") 

yongdong_tributary_tps <- readland.tps("../input_data/tps/yongdong_tributary_ver2.tps", specID= "imageID")
yongdong_tributary_record <- readxl::read_excel("../input_data/record/yongdong_tributary.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(yongdong_tributary_tps)[[3]]) %>%
  mutate(stream_name= "yongdong_tributary") 


tps_list <- list(
                 mancheon_tps,
                 gongji_tps,
                 yulmun_tps,
                 palmi_tps,
                 yongdong_tributary_tps,
                 seomgang_tps
)

record_list <- list(
                    mancheon_record,
                    gongji_record,
                    yulmun_record,
                    palmi_record,
                    yongdong_tributary_record,
                    seomgang_record
)



# Combine data into a list ------------------------------------------------------------------------

pacman::p_load(abind) 

all_data <- NULL
lm_list <- setdiff(1:23, c(17, 22, 6,7))


for(i in 1:length(tps_list))
{
  tps_temp <- tps_list[[i]][,,]
  tps_temp <- tps_temp[lm_list,,]
  
  if(i==1) {
    all_data <- tps_temp
  } else {
    all_data <- all_data %>%
      abind(tps_temp)
  }
}


all_record <- NULL
for(i in 1:length(record_list))
{
  all_record <- all_record %>%
    rbind(record_list[[i]])
}


site_name_list= c("seomgang", "palmi", "yulmun", "mancheon", "gongji", "yongdong_tributary")

# Condition factor(K)
all_record <- all_record %>%
  mutate(cond_fac= weight/((total_length/10)^3)*100) %>%
  mutate(population= factor(stream_name,
                            levels= site_name_list)) %>%
  mutate(sex= as.factor(sex))


# restrict range of total length to control for allometric effects ----------------------------------------------------------------------------

data_f <- all_data[,,all_record$sex=="F"]
data_mim <- all_data[,,all_record$sex=="M" | all_record$sex=="IM"]

record_f <- filter(all_record, sex=="F")
record_mim <- filter(all_record, sex=="M" | sex=="IM")


q1_mim <- 87
q2_mim <- 161
stand_record_mim <- filter(record_mim, total_length>=q1_mim & total_length<=q2_mim)
stand_data_mim <- data_mim[,,record_mim$total_length>=q1_mim & record_mim$total_length<=q2_mim]


q1_f <- 83
q2_f <- 124
stand_record_f <- filter(record_f, total_length>=q1_f & total_length<=q2_f) 
stand_data_f <- data_f[,,record_f$total_length>=q1_f & record_f$total_length<=q2_f]

stand_record_all <- rbind(stand_record_mim, stand_record_f)
stand_data_all <- abind(stand_data_mim, stand_data_f)
stand_record_all  <- stand_record_all %>%
  mutate(sex= fct_collapse(sex, "M"= c("M","IM"))) %>%
  mutate(sex= factor(sex, levels= c("F", "M"))) 
  
# compare of mean total length among populations using a Kruskal–Wallis test
kruskal.test(total_length~stream_name, data= stand_record_f)
kruskal.test(total_length~stream_name, data= stand_record_mim)


# print table 2
stand_record_all %>%
  group_by(stream_name, sex) %>%
  summarise(n=n(), mean= mean(total_length), sd= sd(total_length),
            min= min(total_length), max= max(total_length))


gpa_all <- gpagen(stand_data_all)
gpa_f <- gpagen(stand_data_f)
gpa_mim <- gpagen(stand_data_mim)


# repeatibilty   ----------------------------------------------------------


measurement_error_1 <- readland.tps("../input_data/measurement_error/measurement_error_1.tps", specID= "imageID")[,,]
measurement_error_2 <- readland.tps("../input_data/measurement_error/measurement_error_2.tps", specID= "imageID")[,,]
measurement_error_3 <- readland.tps("../input_data/measurement_error/measurement_error_3.tps", specID= "imageID")[,,]
measurement_error_4 <- readland.tps("../input_data/measurement_error/measurement_error_4.tps", specID= "imageID")[,,]
measurement_error_5 <- readland.tps("../input_data/measurement_error/measurement_error_5.tps", specID= "imageID")[,,]
measurement_error_6 <- readland.tps("../input_data/measurement_error/measurement_error_6.tps", specID= "imageID")[,,]
measurement_error_7 <- readland.tps("../input_data/measurement_error/measurement_error_7.tps", specID= "imageID")[,,]
measurement_error_8 <- readland.tps("../input_data/measurement_error/measurement_error_8.tps", specID= "imageID")[,,]
measurement_error_9 <- readland.tps("../input_data/measurement_error/measurement_error_9.tps", specID= "imageID")[,,]
measurement_error_10 <- readland.tps("../input_data/measurement_error/measurement_error_10.tps", specID= "imageID")[,,]

error <- abind(measurement_error_1, measurement_error_2) %>%
  abind(measurement_error_3) %>%
  abind(measurement_error_4) %>%
  abind(measurement_error_5) %>%
  abind(measurement_error_6) %>%
  abind(measurement_error_7) %>%
  abind(measurement_error_8) %>%
  abind(measurement_error_9) %>%
  abind(measurement_error_10)


gpa_e <- gpagen(error)
adjust_e <- removeBendingEffect(gpa_e)
coords_e <- two.d.array(gpa_e$coords) #two.d.array(adjust_e)
sub_e <- as.factor(rep(1:12, 10))
rep_e <- as.factor(rep(1:10, each= 12))
sex_e <- as.factor(rep(c("M", "F", "F", "M", "M", "F", "F", "M", "M", "F", "M", "F"), 10))


data_error <- list(coords= coords_e, 
                   subjects= sub_e,
                   replicates= rep_e)

me_error <- measurement.error(
  Y = "coords",
  subjects = "subjects",
  replicates = "replicates",
  data = data_error)

ICCstats(me_error, subjects = "Subjects", with_in = "Systematic ME")



# Burnaby projection to remove arching effect ----------------------------------------------------------------------------

library(devtools)
library(geomorph)
library(GeometricMorphometricsMix)
library(vegan)


bend1 <- readland.tps("../input_data/bending/bend1_ver2.tps", specID= "imageID")[lm_list,,]
bend2 <- readland.tps("../input_data/bending/bend2_ver2.tps", specID= "imageID")[lm_list,,]
bend3 <- readland.tps("../input_data/bending/bend3_ver2.tps", specID= "imageID")[lm_list,,]
bend4 <- readland.tps("../input_data/bending/bend4_ver2.tps", specID= "imageID")[lm_list,,]

bend_list <- list(bend1, bend2, bend3, bend4)
bend_pca_list <- array(0, dim= c(length(lm_list)*2, 4))

# make a list consisting of first principal component 
# calculate proportion of variance explained by the first principal component
sum_explained <- array(dim= 4)
for(i in 1:4)
{
  bend_gpa <- gpagen(bend_list[[i]])
  bend_2d <- two.d.array(bend_gpa$coords)
  
  r <- rda(bend_2d)
  print(summary(r)$cont$importance[,1])
  sum_explained[i] <- summary(r)$cont$importance[3,1]
  
  bend_cov <- cov(bend_2d)
  bend_eigen <- eigen(bend_cov)
  bend_pca_list[,i]= cbind(bend_eigen$vectors[,1])
}

mean_explained <- mean(sum_explained)
sd_explained <- sd(sum_explained)
print(paste("mean of total variance of first eigenvector:", mean_explained))
print(paste("sd of total variance of first eigenvector:", sd_explained))


# pairwise comparison of angle between the first principal components
sum_angle <- array(dim= 6)
k <- 1
for(i in 1:3)
  for(j in (i+1):4)
  {
    angle <- TestOfAngle(bend_pca_list[,i], bend_pca_list[,j])$angle_deg
    print(paste(i, "-", j, ":", angle))
    sum_angle[k] <- angle
    k= k+1
  }

mean_angle <- mean(sum_angle)
sd_angle <- sd(sum_angle)
print(paste("mean of angle between first eigenvectors:", mean_angle))
print(paste("mean of angle between first eigenvectors:", sd_angle))

# correct for arching effect
removeBendingEffect <- function(gpa_matrix)
{
  mean_vector <- rowMeans(bend_pca_list)
  proj <- ProjectOrthogonal(two.d.array(gpa_matrix$coords), cbind(mean_vector))
  proj_3d <- arrayspecs(proj, p= length(lm_list), k= 2)
  
  return(proj_3d)
}

adjust_all <- removeBendingEffect(gpa_all)
adjust_f <- removeBendingEffect(gpa_f)
adjust_mim <- removeBendingEffect(gpa_mim)


# Procrustes ANOVA ------------------------------------------------------------------------

gdf_all <- geomorph.data.frame(coords= adjust_all, 
                    population= stand_record_all$stream_name, 
                    sex= stand_record_all$sex,
                    total_length= stand_record_all$total_length)

fit <- procD.lm(coords ~ site*sex, data= gdf_all, iter= 10000, SS.type = "I")

# print table 4
summary(fit)


# pairwise comparison ----------------------------------------------------------

library(corrplot)

draw_corrplot <- function(pval_matrix, site_name_list)
{
  n <- dim(pval_matrix)[1]
  p1 <- 0.001
  p2 <- 0.01
  p3 <- 0.05
  
  col_mat <- data.frame(matrix(nrow= n, ncol= n))
  row.names(pval_matrix) <- site_name_list
  colnames(pval_matrix) <- site_name_list
  row.names(col_mat) <- site_name_list
  colnames(col_mat) <- site_name_list
  
  
  for(i in 1:(n-1))
    for(j in (i+1):n)
    {
      pval <- pval_matrix[i,j]
      if(pval<p1)
        col_mat[i,j] <- col_mat[j,i] <- 4
      else if(pval>=p1 & pval<p2)
        col_mat[i,j] <- col_mat[j,i] <- 3
      else if(pval>=p2 & pval<p3)
        col_mat[i,j] <- col_mat[j,i] <- 2
      else
        col_mat[i,j] <- col_mat[j,i] <- 1
    }
  
  
  for(i in 1:n) { 
    pval_matrix[i,i] <- 1
    col_mat[i,i] <- 0
  }
  
  col_mat[1,2] <- 4
  col_mat[1,3] <- 3
  col_mat[1,4] <- 2
  col_mat[1,5] <- 1
  col_mat[1,6] <- 0
  
  corrplot(as.matrix(col_mat), p.mat= pval_matrix, 
           method= "color", type = "lower", order = "original", 
           tl.col = "black", tl.cex= 0.7,  tl.srt= 0, # about text label
           cl.cex= 1, cl.pos= 'b',  # about color-legend
           is.corr = FALSE, # not correlation matrix
           #col= colorRampPalette(c("#F9F7F7", "#4A66AC"))(5),
           col= colorRampPalette(c("#E6E6E6", "#4d4d4d"))(5),
           insig= 'label_sig',
           sig.level = c(p1, p2, p3), # significance level
           pch.cex = 1.5 # inner text size
  )
}


rrpp_f <- rrpp.data.frame(coords= two.d.array(adjust_f),
                            population= stand_record_f$population)

fit_f <- lm.rrpp(coords ~ population, SS.type = "I", 
                   data = rrpp_f, print.progress = FALSE, iter = 20000) 
pw_f <- pairwise(fit_f, groups = rrpp_f$population)

# distances among means
s_f <- summary(pw_f, confidence = 0.95, test.type = "dist", stat.table= TRUE)
pval_matrix_f <- matrix(1, nrow= 6, ncol= 6)
pval_matrix_f[upper.tri(pval_matrix_f)] <- p.adjust(s_f$pairwise.tables$P[upper.tri(pval_matrix_f)], method= "holm", n= 15)
pval_matrix_f[lower.tri(pval_matrix_f)] <- p.adjust(s_f$pairwise.tables$P[lower.tri(pval_matrix_f)], method= "holm", n= 15)

# print table s2
write.csv(s_f$summary.table, "result/pairwise_table_female.csv")

# draw figure 3a
par(mfcol= c(1,1))
draw_corrplot(pval_matrix_f, colnames(s_f$pairwise.tables$D))


rrpp_mim <- rrpp.data.frame(coords= two.d.array(adjust_mim),
                            population= stand_record_mim$population)

fit_mim <- lm.rrpp(coords ~ population, SS.type = "I", 
                data = rrpp_mim, print.progress = FALSE, iter = 20000) 
pw_mim <- pairwise(fit_mim, groups = rrpp_mim$population)

# distances among means
s_mim <- summary(pw_mim, confidence = 0.95, test.type = "dist", stat.table= TRUE)
pval_matrix_mim <- matrix(1, nrow= 6, ncol= 6)
pval_matrix_mim[upper.tri(pval_matrix_mim)] <- p.adjust(s_mim$pairwise.tables$P[upper.tri(pval_matrix_mim)], method= "holm", n= 15)
pval_matrix_mim[lower.tri(pval_matrix_mim)] <- p.adjust(s_mim$pairwise.tables$P[lower.tri(pval_matrix_mim)], method= "holm", n= 15)

# print table s3
write.csv(s_mim$summary.table, "result/pairwise_table_male.csv")

# draw figure 3b
par(mfcol= c(1,1))
draw_corrplot(pval_matrix_mim, colnames(s_mim$pairwise.tables$D))



# Make PCA variable ------------------------------------------------------------------------

makePCAVariable <- function(adjust_matrix, record)
{
  procrustes_pca <- prcomp(two.d.array(adjust_matrix))
  
  pca_data <- procrustes_pca$x %>%
    as.data.frame() %>%
    as_tibble() %>%
    cbind(record)
  
  return(pca_data)
}

pca_all <- makePCAVariable(adjust_all, stand_record_all) 
# pca_f <- makePCAVariable(adjust_f, stand_record_f)
# pca_mim <- makePCAVariable(adjust_mim, stand_record_mim)


# visualization using PCA ----------------------------------------------------------

library(ggplot2)

c25 <- c(
  "dodgerblue2", 
  "#E31A1C", # red
  "green4",
  "#FF7F00", # orange
  "#6A3D9A", # purple
  "gold1",
  "deeppink1", 
  "blue1", 
  "green1", 
  "darkorange4"
)


plot_pca <- function(adjust, pca_data)
{
  procrustes_pca <- prcomp(two.d.array(adjust))
  s <- summary(procrustes_pca)
  x_explain <- round(s$importance[2,1], digits= 2)*100
  y_explain <- round(s$importance[2,2], digits= 2)*100
  
  mean_Comp <- aggregate(cbind(PC1, PC2)~ population+sex, pca_data, mean) 
  
  ggplot(data= pca_data, aes(x= PC1, y= PC2, fill= population, shape= sex)) +
    geom_point(size= 7, alpha= 0.5) +
    geom_point(data= mean_Comp, size= 14, stroke= 3) +
    scale_shape_manual(values= c(21,24)) +
    scale_fill_manual(values= c25) +
    guides(fill= guide_legend(override.aes = list(shape= 21, stroke= 1))) +
    xlab(paste0("PC1 (", x_explain, "%)")) + 
    ylab(paste0("PC2 (", y_explain, "%)")) +
    theme_bw() + # Apply the black and white theme
    theme(
      panel.grid.major = element_blank(), # Remove major grid lines
      panel.grid.minor = element_blank()  # Remove minor grid lines
    )
}

# print figure 4
plot_pca(adjust_all, pca_all)

kruskal.test(PC1~sex, data= pca_all)
kruskal.test(PC2~population, data= pca_all)


# shape visualization along pc axis ----------------------------------------------------------

line_between_points <- c(1,2,2,3,3,4,4,5,5,7,7,6,6,9,9,8,8,19,19,14,14,1,2,12,12,13,13,14,10,11,15,16,16,17,17,18,18,15)
line_array <- t(array(line_between_points, dim= c(2, length(line_between_points)/2)))

print_high_low_mean_shape <- function(adjust, v)
{
  ref <- mshape(adjust)
  GP3 <- gridPar(pt.bg = adjustcolor( "gray", alpha.f = 0.1), pt.size= 1.5, tar.pt.bg = "red", 
                 tar.pt.size= 1.5, tar.link.lwd= 1, link.lwd= 1, n.col.cell=40) 
  n_10 <- dim(adjust)[3]*0.1
  
  v1_high <- sort(v, decreasing = TRUE)[1:n_10]
  v1_low <- sort(v, decreasing = FALSE)[1:n_10]
  
  h <- mshape(adjust[,,v %in% v1_high])
  l <- mshape(adjust[,,v %in% v1_low])
  
  par(mfcol= c(2,1))
  
  plotRefToTarget(ref, h, method="point", mag= 2, gridPars= GP3, links= line_array)
  title("Top 10% average shape")
  
  plotRefToTarget(ref, l, method="point", mag= 2, gridPars= GP3, links= line_array)
  title("bottom 10% average shape")
}

# print figure 4
print_high_low_mean_shape(adjust_all, pca_all$PC1)
print_high_low_mean_shape(adjust_all, pca_all$PC2)


# pearson correlation between shape and environmental variables ----------------------------------------------------------

library(writexl)
library(Hmisc)

write_corr_file <- function(corr_data, file_name) {
  
  rcor_all <-  rcorr(as.matrix(corr_data), type= c("pearson"))
  r_cor_all <-rcor_all$r[-c(1:2), 1:2]
  p_cor_all <- rcor_all$P[-c(1:2), 1:2]
  
  tibble(pc1_r= r_cor_all[,1]) %>%
    mutate(pc1_p= p_cor_all[,1]) %>%
    mutate(pc2_r= r_cor_all[,2]) %>%
    mutate(pc2_p= p_cor_all[,2]) %>%
    mutate(across(c(1,3), ~format(round(., 2), nsmall= 2))) %>%
    mutate_at(c(2,4), ~ifelse(as.numeric(.)<0.001, "<0.001", as.character(format(round(as.numeric(.), 2)), nsmall=2))) %>%
    mutate(variable= rownames(r_cor_all), .before= 1) %>%
    add_row(tibble_row(), .before= 1) %>%
    add_row(tibble_row(), .before= 6) %>%
    write_xlsx(file_name)
}

env <- read.csv("../input_data/stream/stream_data.csv") %>%
  mutate(coarse_sub= pebble+cobble+boulder, .keep="unused") %>%
  mutate(fine_sub= silt+sand+gravel, .keep= "unused")

pca_with_env <- pca_all %>%
  left_join(env, by="stream_name")

# print table 5
cor_data_all <- pca_with_env %>%
  select("PC1", "PC2", "Temp", "DO", "pH", "EC", "width_mean", "velocity_mean", 
         "depth_mean", "run", "riffle", "pool", "fine_sub", "coarse_sub", "bedrock", "vegetation_mean")
write_corr_file(cor_data_all, "../result/corr_all_individual.xlsx")

# print table s4
cor_data_f <- pca_with_env %>%
  filter(sex=="F") %>%
  select("PC1", "PC2", "Temp", "DO", "pH", "EC", "width_mean", "velocity_mean", 
         "depth_mean", "run", "riffle", "pool", "fine_sub", "coarse_sub", "bedrock", "vegetation_mean")
write_corr_file(cor_data_all, "../result/corr_female.xlsx")

# print table s5
cor_data_m <- pca_with_env %>%
  filter(sex=="M") %>%
  select("PC1", "PC2", "Temp", "DO", "pH", "EC", "width_mean", "velocity_mean", 
         "depth_mean", "run", "riffle", "pool", "fine_sub", "coarse_sub", "bedrock", "vegetation_mean")
write_corr_file(cor_data_m, "../result/corr_male.xlsx")


# two-block partial least squares between shape and environmental variables ----------------------------------------------------------


pls_data_f <- filter(pca_with_env, sex=="F")
pls_data_m <- filter(pca_with_env, sex=="M")

names(pca_with_env[,1:38])
names(pca_with_env[,47:60])

pls_result_f <- two.b.pls(pls_data_f[,1:38], scale(pls_data_f[,c(47:60)]))
summary(pls_result_f)

pls_result_m <- two.b.pls(pls_data_m[,1:38], scale(pls_data_m[,c(47:60)]))
summary(pls_result_m)

compare.pls(pls_result_f, pls_result_m)


# mantel between procrustes distance and geographical distance  ----------------------------------------------------------

library(geosphere)

mshape <- two.d.array(adjust_all) %>%
  as.data.frame() %>%
  mutate(population= stand_record_all$population) %>%
  arrange(population) %>%
  group_by(population) %>%
  summarise_all(mean)
dist_mshape <- as.matrix(dist(mshape[,-1], upper= T, diag= T))


geo <- read.csv("../input_data/stream/coordinate_data.csv", header = TRUE, fileEncoding = "CP949", encoding = "UTF-8") %>%
  mutate(population= factor(stream_name, levels= levels(mshape$population))) %>%
  select(population, mean_lon, mean_lat) %>%
  arrange(population)
dist_geo <- log(distm(geo[,-1]))

mantel(dist_mshape, dist_geo)


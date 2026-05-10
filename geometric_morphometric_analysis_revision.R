


# Read tps data & fish record ------------------------------------------------------------------------


sessionInfo() 

pacman::p_load(tidyverse) 
library(geomorph)

rm(list = ls())

mancheon_tps <- readland.tps("input_data/ver2/mancheon_ver2.tps", specID= "imageID")
mancheon_record <- readxl::read_excel("input_data/adjust/1.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(mancheon_tps)[[3]]) %>%
  mutate(stream_name= "mancheon") %>%
  mutate(stream= 1)

gongji_tps <- readland.tps("input_data/ver2/gongji_ver2.tps", specID= "imageID")
gongji_record <- readxl::read_excel("input_data/adjust/2.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(gongji_tps)[[3]]) %>%
  mutate(stream_name= "gongji") %>%
  mutate(stream= 2)

yulmun_tps <- readland.tps("input_data/ver2/yulmun_ver2.tps", specID= "imageID")
yulmun_record <- readxl::read_excel("input_data/adjust/3.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(yulmun_tps)[[3]]) %>%
  mutate(stream_name= "yulmun") %>%
  mutate(stream= 3)

palmi_tps <- readland.tps("input_data/ver2/palmi_ver2.tps", specID= "imageID")
palmi_record <- readxl::read_excel("input_data/adjust/5.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(palmi_tps)[[3]]) %>%
  mutate(stream_name= "palmi") %>%
  mutate(stream= 5)

seomgang_tps <- readland.tps("input_data/ver2/seomgang_ver2.tps", specID= "imageID")
seomgang_record <- readxl::read_excel("input_data/adjust/9.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(seomgang_tps)[[3]]) %>%
  mutate(stream_name= "seomgang") %>%
  mutate(stream= 9)

yongdong_tributary_tps <- readland.tps("input_data/ver2/yongdong_tributary_ver2.tps", specID= "imageID")
yongdong_tributary_record <- readxl::read_excel("input_data/adjust/8.xlsx") %>%
  select("image_name", "total_length", "weight", "sex") %>%
  filter(image_name %in% dimnames(yongdong_tributary_tps)[[3]]) %>%
  mutate(stream_name= "yongdong_tributary") %>%
  mutate(stream= 8)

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

env_data <- read.csv("input_data_stream/stream_data_w2.csv") %>%
  as_tibble %>%
  select(-X)

site_name_list= c("seomgang", "palmi", "yulmun", "mancheon", "gongji", "yongdong_tributary")

# Condition factor(K)
all_record <- all_record %>%
  mutate(cond_fac= weight/((total_length/10)^3)*100) %>%
  mutate(population= factor(stream_name,
                            levels= site_name_list)) %>%
  left_join(env_data, by="stream_name")


# Divide data by sex ----------------------------------------------------------------------------

data_f <- all_data[,,all_record$sex=="F"]
data_mim <- all_data[,,all_record$sex=="M" | all_record$sex=="IM"]

record_f <- filter(all_record, sex=="F")
record_mim <- filter(all_record, sex=="M" | sex=="IM")


q1_f <- 83
q2_f <- 124
stand_record_f <- filter(record_f, total_length>=q1_f & total_length<=q2_f) 
stand_data_f <- data_f[,,record_f$total_length>=q1_f & record_f$total_length<=q2_f]


q1_mim <- 87
q2_mim <- 161
stand_record_mim <- filter(record_mim, total_length>=q1_mim & total_length<=q2_mim)
stand_data_mim <- data_mim[,,record_mim$total_length>=q1_mim & record_mim$total_length<=q2_mim]


resi_data_all <- abind(stand_data_mim, stand_data_f)
resi_record_all <- rbind(stand_record_mim, stand_record_f)
resi_record_all  <- resi_record_all %>%
  mutate(sex= fct_collapse(sex, "M"= c("M","IM"))) %>%
  mutate(sex= factor(sex, levels= c("F", "M"))) %>%
  mutate(stream= as.numeric(stream)) %>%
  mutate(site_name= factor(stream_name,
                           levels= site_name_list)) %>%
  mutate(stream_name= factor(stream_name, levels= site_name_list))
  

# compare of mean total length among populations using a Kruskal–Wallis test
kruskal.test(total_length~stream_name, data= stand_record_f)
kruskal.test(total_length~stream_name, data= stand_record_mim)


gpa_resi <- gpagen(resi_data_all)


# Burnaby projection to remove arching effect ----------------------------------------------------------------------------

library(devtools)
library(geomorph)
library(GeometricMorphometricsMix)
library(vegan)


bend1 <- readland.tps("input_data/bending/bend1_ver2.tps", specID= "imageID")[lm_list,,]
bend2 <- readland.tps("input_data/bending/bend2_ver2.tps", specID= "imageID")[lm_list,,]
bend3 <- readland.tps("input_data/bending/bend3_ver2.tps", specID= "imageID")[lm_list,,]
bend4 <- readland.tps("input_data/bending/bend4_ver2.tps", specID= "imageID")[lm_list,,]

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

adjust_resi <- removeBendingEffect(gpa_resi)

# repeatibilty   ----------------------------------------------------------


measurement_error_1 <- readland.tps("input_data/measurement_error/measurement_error_1.tps", specID= "imageID")[,,]
measurement_error_2 <- readland.tps("input_data/measurement_error/measurement_error_2.tps", specID= "imageID")[,,]
measurement_error_3 <- readland.tps("input_data/measurement_error/measurement_error_3.tps", specID= "imageID")[,,]
measurement_error_4 <- readland.tps("input_data/measurement_error/measurement_error_4.tps", specID= "imageID")[,,]
measurement_error_5 <- readland.tps("input_data/measurement_error/measurement_error_5.tps", specID= "imageID")[,,]
measurement_error_6 <- readland.tps("input_data/measurement_error/measurement_error_6.tps", specID= "imageID")[,,]
measurement_error_7 <- readland.tps("input_data/measurement_error/measurement_error_7.tps", specID= "imageID")[,,]
measurement_error_8 <- readland.tps("input_data/measurement_error/measurement_error_8.tps", specID= "imageID")[,,]
measurement_error_9 <- readland.tps("input_data/measurement_error/measurement_error_9.tps", specID= "imageID")[,,]
measurement_error_10 <- readland.tps("input_data/measurement_error/measurement_error_10.tps", specID= "imageID")[,,]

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


# make residual ------------------------------------------------------------------------


library(RRPP)

rrpp_df <- rrpp.data.frame(
  coords= two.d.array(adjust_resi),
  total_length= resi_record_all$total_length,
  stream= resi_record_all$stream_name,
  sex= resi_record_all$sex
)

fit_all <- lm.rrpp(coords ~ log(total_length)+(stream*sex), data = rrpp_df, iter= 1000)
anova(fit_all)
fit_all$LM$coefficients

fit_2 <- lm.rrpp(coords ~ stream*sex, data= rrpp_df)
fit_2$LM$coefficients

shape_corrected <- two.d.array(adjust_resi) - fitted(fit_all) + fitted(fit_2)
shape_corrected2 <- arrayspecs(shape_corrected, 19, 2)


# compare allometric vector ------------------------------------------------------------------------


fit_int <- lm.rrpp(coords ~ log(total_length)*interaction(stream, sex), data = rrpp_df, iter= 10000)
anova(fit_int)

pw <- pairwise(fit_int, groups= interaction(rrpp_df$stream, rrpp_df$sex), 
               covariate= log(rrpp_df$total_length))
s <- summary(pw, confidence = 0.95, test.type= "VC", angle.type= "deg")
s$pairwise.tables$P


# environment data  ----------------------------------------------------------

all_env <- env_data %>%
  select(-ends_with("sd")) %>%
  select(-ends_with("median")) %>%
  select(-c(basin_area, agricultur, urbanmean, kmeans, diver_sub, sample_number)) %>%
  select(-c(sediment, slp_mean, width1, width2, width3, width4, width)) %>%
  select(-ends_with("_cv")) %>%
  mutate(coarse_sub=pebble+cobble+boulder, .keep="unused") %>%
  mutate(fine_sub= silt+sand+gravel, .keep= "unused")


rownames(all_env) <- all_env$stream_name
env_pca <- prcomp(all_env[,-6], scale= T)

summary(env_pca)
biplot(env_pca)

# TABLE 5
env_pca$rotation
e <-env_pca$rotation[c(1,2,3,4,12,10,9,6,7,8,14,13,5,11),1:2]
e

e <-env_pca$rotation[c("riffle", "velocity_mean", "width_mean", "DO", "pool"), 1]
e

library(corrplot)
corrplot(as.matrix(e), method= "square", type = "full", order = "original",
         cl.pos= "n", tl.col= "black"
)

corrplot(as.matrix(e), method= "square", type = "full", order = "original",
         tl.col = "black", addCoef.col = 1, addshade = 'all',
         cl.cex= 0, cl.pos= "n", cl.ratio= 0.1, number.cex = 1,
         tl.srt= 0, col = pals::brewer.rdbu(100)
)

# size-dimorphism test ------------------------------------------------------------------------

w <- wilcox.test(total_length~sex, data= resi_record_all)
w

# Procrustes ANOVA ------------------------------------------------------------------------

makeGdfVariable <- function(adjust_matrix, record)
{
  gdf <- geomorph.data.frame(coords= adjust_matrix, 
                             site= record$stream_name, 
                             sex= record$sex,
                             total_length= record$total_length)
  
  return(gdf)
}

gdf_resi <- makeGdfVariable(shape_corrected, resi_record_all)


library(RRPP)
library(geomorph)

fit <- procD.lm(coords ~ site*sex, data= gdf_resi, iter= 10000)
# TABLE 4
summary(fit)

# pairwise comparison ----------------------------------------------------------


library(corrplot)

draw_corrplot <- function(pval_matrix, site_name_list)
{
  n <- dim(pval_matrix)[1]
  
  numberofcase <- n*(n-1)/2
  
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
  
  col_mat[1,2] <- 3
  col_mat[1,3] <- 2
  col_mat[1,4] <- 1
  col_mat[1,5] <- 0
  col_mat[1,6] <- 4
  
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



record_f <- resi_record_all[resi_record_all$sex=="F",]
adjust_f <- shape_corrected[resi_record_all$sex=="F",]
new_data_f <- record_f %>%
  as.list()
new_data_f$coords <- adjust_f

fit_f <- lm.rrpp(coords ~ site_name, SS.type = "I", 
                data = new_data_f, print.progress = FALSE, iter = 20000) 
PW_f <- pairwise(fit_f, groups = new_data_f$site_name)

# distances among means
s_f <- summary(PW_f, confidence = 0.95, test.type = "dist", stat.table = TRUE)
pval_matrix_f <- matrix(1, nrow= 6, ncol= 6)
pval_matrix_f[upper.tri(pval_matrix_f)] <- p.adjust(s_f$pairwise.tables$P[upper.tri(pval_matrix_f)], method= "holm", n= 15)
pval_matrix_f[lower.tri(pval_matrix_f)] <- p.adjust(s_f$pairwise.tables$P[lower.tri(pval_matrix_f)], method= "holm", n= 15)

# FIGURE 3a
par(mfcol= c(1,1))
draw_corrplot(pval_matrix_f, colnames(s_f$pairwise.tables$D))

# print table s2
data_f <- s_f$summary.table 
names(data_f) <- gsub(" ", "_", names(data_f))
data_f <- data_f %>%  
  mutate(adjust_p= p.adjust(`Pr_>_d`, method= "holm", n= 15))
write.csv(data_f, "output_data_revision/pairwise_table_female.csv")




record_mim <- resi_record_all[resi_record_all$sex=="M",]
adjust_mim <- shape_corrected[resi_record_all$sex=="M",]
new_data_mim <- record_mim %>%
  as.list()
new_data_mim$coords <- adjust_mim

fit_mim <- lm.rrpp(coords ~ site_name, SS.type = "I", 
                data = new_data_mim, print.progress = FALSE, iter = 20000) 
PW_mim <- pairwise(fit_mim, groups = new_data_mim$site_name)

# distances among means
s_mim <- summary(PW_mim, confidence = 0.95, test.type = "dist", stat.table= TRUE)
pval_matrix_mim <- matrix(1, nrow= 6, ncol= 6)
pval_matrix_mim[upper.tri(pval_matrix_mim)] <- p.adjust(s_mim$pairwise.tables$P[upper.tri(pval_matrix_mim)], method= "holm", n= 15)
pval_matrix_mim[lower.tri(pval_matrix_mim)] <- p.adjust(s_mim$pairwise.tables$P[lower.tri(pval_matrix_mim)], method= "holm", n= 15)


# FIGURE 3b
par(mfcol= c(1,1))
draw_corrplot(pval_matrix_mim, colnames(s_mim$pairwise.tables$D))

# print table s3
data_mim <- s_mim$summary.table 
names(data_mim) <- gsub(" ", "_", names(data_mim))
data_mim <- data_mim %>%  
  mutate(adjust_p= p.adjust(`Pr_>_d`, method= "holm", n= 15))

write.csv(data_mim, "output_data_revision/pairwise_table_male.csv")



# Linear regression  ----------------------------------------------------------


shape_env <- shape_corrected %>%
  as.data.frame() %>%
  as_tibble() %>%
  mutate(stream_name= resi_record_all$stream_name) %>%
  left_join(mutate(as_data_frame(env_pca$x)[,1:4], stream_name= all_env$stream_name), 
            by="stream_name", suffix = c("", ".annoying_duplicate_column")) %>%
  select(-ends_with(".annoying_duplicate_column")) %>%
  mutate(sex= resi_record_all$sex) %>%
  mutate(stream_name= factor(stream_name, levels= levels(resi_record_all$site_name)))

shape_env_rrpp <- rrpp.data.frame(
  coords= shape_corrected,
  sex= shape_env$sex,
  PC1= shape_env$PC1,
  PC2= shape_env$PC2
)

l <- procD.lm(coords ~ sex*(PC1+PC2), data= shape_env_rrpp, SS.type="III", iter= 10000)
summary(l)
coef(l)


# PCA ------------------------------------------------------------------------

library(Morpho)
procrustes_pca <- prcomp(shape_corrected)
summary(procrustes_pca)

pca_data <- procrustes_pca$x %>%
  as.data.frame() %>%
  as_tibble() 

names(pca_data) <- gsub("V", "PC", names(pca_data))
pca_data <- pca_data %>%
  cbind(resi_record_all) 


# visualization using PCA
exvar <- summary(procrustes_pca)$importance[2,]
x_explain <- round(exvar[1], digits= 2)*100
y_explain <- round(exvar[2], digits= 2)*100

mean_Comp <- aggregate(cbind(PC1, PC2)~ site_name+sex, pca_data, mean) 

c25 <- c(
  "dodgerblue2", 
  "#E31A1C", # red
  "green4",
  "#FF7F00", # orange
  "#6A3D9A", # purple
  "gold1"
)

c25_outline <- c(
  "#3A7FB0",  # toned-down blue
  "#C73A3A",  # toned-down red
  "#2E8B57",  # toned-down green
  "#D97904",  # toned-down orange
  "#6A51A3",  # toned-down purple
  "#C9A400"   # toned-down yellow
)


c25_light <- c(
  "#4292C6",
  "#E6550D",
  "#31A354",
  "#FD8D3C",
  "#756BB1",
  "#FBC02D"
)

# FIGURE 4
ggplot(data= pca_data, aes(x= PC1, y= PC2, fill= site_name, color= site_name, shape= sex)) +
  geom_point(size= 3, alpha= 0.9) +
  geom_point(data= mean_Comp, size= 5, stroke= 2) +
  scale_shape_manual(values= c(21,24)) +
  scale_fill_manual(values = c25_light) +
  scale_color_manual(values = c25_outline) +
  xlab(paste0("PC1 (", x_explain, "%)")) + 
  ylab(paste0("PC2 (", y_explain, "%)")) +
  theme_bw() + # Apply the black and white theme
  theme(
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(color = "black", linewidth = 0.8),
    
    axis.title = element_blank(),
    axis.text = element_text(size=6),
    
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )

ggsave("output_data_revision/pca_plot.emf",  device = devEMF::emf)

# shape visualization along pc axis
link_c <- c(1,2,2,3,3,4,4,5,5,7,7,6,6,9,9,8,8,19,19,14,14,1,2,12,12,13,13,14,10,11,15,16,16,17,17,18,18,15)
a <- t(array(link_c, dim= c(2, length(link_c)/2)))

print_high_low_mean_pls <- function(adjust, resi, record, pc1, pc2, name)
{
  
  GP3 <- gridPar(pt.bg = adjustcolor( "gray", alpha.f = 0.2), pt.size= 1.5, tar.pt.bg = "red", 
                 tar.pt.size= 1.5, tar.link.lwd= 1, link.lwd= 1, n.col.cell=40) 
  n_10 <- 5
  
  site_name_list= c("seomgang", "palmi", "yulmun", "mancheon", "gongji", "yongdong_tributary")
  sex_list <- c("F", "M")
  new_sc <- resi
  
  for(site in site_name_list) {
    for(sex in sex_list) {
      ref <- mshape(adjust[,,
                           record$stream_name==site &
                             record$sex==sex])
      
      for (i in 1:dim(record)[1]) {
        if(record$stream_name[i]==site &
           record$sex[i]==sex) {
          new_sc[,,i] <- new_sc[,,i]+ref
        }
      }
    }
  }
  
  new_df <- new_sc
  ref <- mshape(new_df)
  v1 <- pc1
  
  v1_high <- sort(v1, decreasing = TRUE)[1]
  v1_low <- sort(v1, decreasing = FALSE)[1]
  
  h <- mshape(new_df[,,v1 %in% v1_high])
  l <- mshape(new_df[,,v1 %in% v1_low])
  
  par(mfcol= c(2,1))
  
  plotRefToTarget(ref, h, method="point", mag= 1.5, gridPars= GP3, links= a)
  title("Top 10% average shape")
  
  plotRefToTarget(ref, l, method="point", mag= 1.5, gridPars= GP3, links= a)
  title("bottom 10% average shape")
  
  for (sex in sex_list) {
    new_df <- new_sc[,,record$sex==sex]
    ref <- mshape(new_df)
    v1 <- pc2[record$sex==sex]

    v1_high <- sort(v1, decreasing = TRUE)[1]
    v1_low <- sort(v1, decreasing = FALSE)[1]

    h <- mshape(new_df[,,v1 %in% v1_high])
    l <- mshape(new_df[,,v1 %in% v1_low])

    par(mfcol= c(2,1))

    plotRefToTarget(ref, h, method="point", mag= 2, gridPars= GP3, links= a)
    title("Top 10% average shape")

    plotRefToTarget(ref, l, method="point", mag= 2, gridPars= GP3, links= a)
    title("bottom 10% average shape")
  }
}

print_high_low_mean_pls(adjust_resi, 
                        shape_corrected2, 
                        resi_record_all, 
                        pca_data$PC1, 
                        pca_data$PC2, 
                        resi_record_all$image_name)


# PCA - kruskal-wallis  ----------------------------------------------------------

kruskal.test(PC1~sex, pca_data)
kruskal.test(PC2~site_name, pca_data)


# two-block PLS  ----------------------------------------------------------

library(geomorph)

pls_data <- shape_env

names(pls_data)
pls_data_f <- filter(pls_data, sex=="F")
pls_data_mim <- filter(pls_data, sex=="M")


pls_result_f <- two.b.pls(pls_data_f[,1:38], pls_data_f[,c(40:41)], iter= 5000)
summary(pls_result_f)
plot(pls_result_f)

pls_result_f$svd$d
pls_result_f$svd$d/sum(pls_result_f$svd$d)

pls_axis1_f <- pls_result_f$XScores[,1]
pls_axis2_f <- pls_result_f$YScores[,1]

# FIGURE 5a
ggplot(pls_data_f, aes(x = pls_axis1_f, y = pls_axis2_f, fill = stream_name)) +
  geom_point(
    size = 3,
    alpha = 0.7,
    shape = 21,
    color= "black"
  ) +
  scale_color_manual(values = c25, name = "Population") +
  scale_fill_manual(values = c25, name = "Population") +
  theme_bw(base_size = 12) +   
  theme(
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(color = "black", linewidth = 0.8),
    
    axis.title = element_blank(),
    axis.text = element_text(size = 10),
    
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )


library(devEMF)
ggsave("output_data_revision/pls_f.emf",  device = devEMF::emf)


pls_result_mim <- two.b.pls(pls_data_mim[,1:38], pls_data_mim[,c(40:41)], iter= 5000)
summary(pls_result_mim)
plot(pls_result_mim)
pls_result_mim$svd$d
pls_result_mim$svd$d/sum(pls_result_mim$svd$d)

pls_axis1_mim <- pls_result_mim$XScores[,1]
pls_axis2_mim <- pls_result_mim$YScores[,1]

# FIGURE 5b
ggplot(pls_data_mim, aes(x = pls_axis1_mim, y = pls_axis2_mim, fill = stream_name)) +
  geom_point(
    size = 3,
    alpha = 0.7,
    shape = 21,
    color= "black"
  ) +
  scale_color_manual(values = c25, name = "Population") +
  scale_fill_manual(values = c25, name = "Population") +
  labs(
    x = "PLS1 (shape scores)",
    y = "PLS1 (environment scores)"
  ) +
  theme_bw(base_size = 12) +   
  theme(
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(color = "black", linewidth = 0.8),
    
    axis.title = element_blank(),
    axis.text = element_blank(),
    
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )

ggsave("../output_data_revision/pls_mim.emf",  device = devEMF::emf)

# compare effect size between female and male
compare.pls(pls_result_f, pls_result_mim)


# shape visualization along pls axis
link_c <- c(1,2,2,3,3,4,4,5,5,7,7,6,6,9,9,8,8,19,19,14,14,1,2,12,12,13,13,14,10,11,15,16,16,17,17,18,18,15)
a <- t(array(link_c, dim= c(2, length(link_c)/2)))

print_high_low_mean_pls <- function(adjust, resi, record, v, name)
{
  
  GP3 <- gridPar(pt.bg = adjustcolor( "gray", alpha.f = 0.2), pt.size= 1.5, tar.pt.bg = "red", 
                 tar.pt.size= 1.5, tar.link.lwd= 1, link.lwd= 1, n.col.cell=40) 
  n_10 <- 5
  
  site_name_list= c("seomgang", "palmi", "yulmun", "mancheon", "gongji", "yongdong_tributary")
  sex_list <- c("F", "M")
  new_sc <- resi
  
  for(site in site_name_list) {
    for(sex in sex_list) {
      ref <- mshape(adjust[,,
                           record$stream_name==site &
                             record$sex==sex])
      
      for (i in 1:dim(record)[1]) {
        if(record$stream_name[i]==site &
           record$sex[i]==sex) {
          new_sc[,,i] <- new_sc[,,i]+ref
        }
      }
    }
  }
  
  
  for (sex in sex_list) {
    new_df <- new_sc[,,record$sex==sex]
    ref <- mshape(new_df)
    v1 <- v[[sex]]
    
    v1_high <- sort(v1, decreasing = TRUE)[1]
    v1_low <- sort(v1, decreasing = FALSE)[1]
    
    h <- mshape(new_df[,,v1 %in% v1_high])
    l <- mshape(new_df[,,v1 %in% v1_low])
    
    
    # print(name[v %in% v1_high])
    # print(name[v %in% v1_low])
    # 
    # print(record$sex[v %in% v1_high])
    # print(record$sex[v %in% v1_low])
    
    par(mfcol= c(2,1))
    
    plotRefToTarget(ref, h, method="points", mag= 2, gridPars= GP3, links= a)
    title("Top 10% average shape")
    
    plotRefToTarget(ref, l, method="points", mag= 2, gridPars= GP3, links= a)
    title("bottom 10% average shape")
  }
}

print_high_low_mean_pls(adjust_resi, 
                        shape_corrected2, 
                        resi_record_all, 
                        list(
                          "F"= pls_axis1_f,
                          "M"= pls_axis1_mim
                        ), 
                        resi_record_all$image_name)


# mantel between Procrustes distance and geographical distance  ----------------------------------------------------------

library(geosphere)

mshape <- shape_corrected %>%
  as_tibble() %>%
  mutate(across(where(is.character), as.numeric)) %>%
  mutate(stream_name= resi_record_all$stream_name) %>%
  arrange(stream_name) %>%
  group_by(stream_name) %>%
  summarise_all(mean)
dist_mshape <- as.matrix(dist(mshape[,-1], upper= T, diag= T))

geo <- read.csv("input_data/stream/coordinate_data.csv", header = TRUE, fileEncoding = "CP949", encoding = "UTF-8") %>%
  mutate(population= factor(stream_name, levels= levels(mshape$population))) %>%
  select(population, mean_lon, mean_lat) %>%
  arrange(population)
dist_geo <- log(distm(geo[,-1]))

mantel(dist_mshape, dist_geo)




sessionInfo() 
pacman::p_load(tidyverse) 


env <- read.csv("input_data/stream/stream_data.csv") %>%
  mutate(coarse_sub= pebble+cobble+boulder, .keep="unused") %>%
  mutate(fine_sub= silt+sand+gravel, .keep= "unused")


library(PerformanceAnalytics)

env_matrix <- env %>%
  select(-stream_name) 
rownames(env_matrix) <- env$stream_name


# First plot -------------------------
chart.Correlation(as.matrix(env_matrix), method="pearson", histogram=TRUE, pch=30)


# Second plot -------------------------
library(corrplot)

cor_matrix <- cor(env_matrix, method = "pearson")
print(cor_matrix)

res1 <- cor.mtest(cor_matrix, conf.level = 0.05)

cp <- corrplot::corrplot(
  cor_matrix,
  method="color",
  col= colorRampPalette(c("blue","white","red"))(200),
  type="lower",
  diag=FALSE,
  order= "original",
  addCoef.col="black",
  number.cex = 1.2,  # font size
  tl.col="black", tl.srt=45,
  tl.cex = 1/par("cex"), cl.cex = 1/par("cex")
)

# 2) order of variables 
vars_plot <- colnames(cp$corr)

# 3) significant variable
pos <- as.data.frame(cp$corrPos)

# check error
stopifnot(all(c("x","y","xName","yName") %in% names(pos)))

# retain lower triangle
i_row <- match(pos$yName, vars_plot)
j_col <- match(pos$xName, vars_plot)
pos <- pos[i_row > j_col, , drop = FALSE]

# 4) match p-value 
p_plot <- res1$p[vars_plot, vars_plot]
pos$pval <- p_plot[cbind(match(pos$yName, vars_plot), match(pos$xName, vars_plot))]

# 5) add significance
pos$star <- ifelse(pos$pval < .001, "***",
                   ifelse(pos$pval < .01,  "**",
                          ifelse(pos$pval < .05, "*", "")))

# 6) relocate significance position
y_offset <- 0.3   
idx <- pos$star != ""
text(pos$x[idx], pos$y[idx] + y_offset,
     labels = pos$star[idx],
     col = "black", cex = 1.2)


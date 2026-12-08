#########################################
#### Created by: Sejal Dulal        #####
#### Created on: 11/19/2026         #####
#### Breast Cancer Project          #####
#########################################

library(ISLR)
library(plyr)
library(caret)

sra_run <- read.csv("C:/Users/sejal/Downloads/SraRunTable_24sample.csv")

set.seed(42)

# Full analysis for one k: PCA + logistic regression + cross-validation
#writing a function so that each k can be analyzed. 
#preliminary analysis found that for all k(2,3,4) 3 components explained most of the variance
#in the data; using 3 for logistic regression. 
analyze_k <- function(file, k, n_pc= 3, n_perm= 500) {
  cat("k =", k, "\n")
  
  #Load data and add labels 
  d <- read.csv(file, row.names = 1)
  d$sample_name <- sra_run$Sample.Name[match(rownames(d), sra_run$Run)]
  num <- sub(".*_", "", d$sample_name)
  d$patient <- factor(ifelse(d$class %in% c('ABC', 'ABCA'), paste0('P', num), 
                             d$sample_name))
  d$status <- factor(ifelse(d$class %in% c("ABC", "EBC"), 'cancer', 'noncancer'),
                     levels = c("noncancer", "cancer"))
  table(d$class, d$status)
  kmer_cols <- grep("^[ACGT]+$", names(d), value = TRUE)
  
  cat("\nSamples by status and patient:\n")
  print(table(d$status, d$patient))
  cat("Number of k-mers:", length(kmer_cols), "\n")
  
  #PCA 
  pca <- prcomp(d[, kmer_cols], center = TRUE, scale. = TRUE)
  var_exp <- pca$sdev^2 / sum(pca$sdev^2)
  
  cat("\nPCA: principal components")
  print(pca$rotation)
  
  cat("\nPCA: variance explained (PC1-PC6)\n")
  print(round(summary(pca)$importance[, 1:6], 3))
  
  cat("\n Top 10 k-mers driving PC1 (loadings) \n")
  load_pc1 <- pca$rotation[, "PC1"]
  print(round(load_pc1[order(-abs(load_pc1))][1:10], 3))
  
  # Scree plot
  plot(var_exp, type = "b", pch = 19,
       xlab = "Principal Component", ylab = "Proportion of variance explained",
       main = paste0("Scree plot, k = ", k))
  
  # PC1 vs PC3 plot, dashed lines join matched patient
  plot(pca$x[, 1], pca$x[, 3], pch = 19, cex = 1.4,
       col = ifelse(d$status == "cancer", "red", "blue"),
       xlab = paste0("PC1 (", round(var_exp[1] * 100, 1), "% of variance)"),
       ylab = paste0("PC3 (", round(var_exp[3] * 100, 1), "% of variance)"),
       main = paste0("PCA, k = ", k))
  for (p in levels(d$patient)) {
    idx <- which(d$patient == p)
    lines(pca$x[idx, 1], pca$x[idx, 3], col = "grey60", lty = 2)
  }
  text(pca$x[, 1], pca$x[, 3], labels = d$sample_name, pos = 3, cex = 0.7)
  legend("topright", c("noncancer (ABCA + BBT)", "cancer (ABC + EBC)"),
         col = c("blue", "red"), pch = 19, bty = "n")
  
  #Logistic regression on the PCs (all 24 samples)
  pc_df <- data.frame(pca$x[, 1:n_pc], status = d$status)
  logit <- glm(status ~ ., data = pc_df, family = binomial)
  
  cat("\nLogistic regression: status ~ PC1 +...+ PC", n_pc, " \n", sep = "")
  print(summary(logit))
  
  #lr: 
  lr <- logit$null.deviance - logit$deviance
  cat('\nOverall model test: ')
  
  cat("\n Odds ratios with 95% CI \n")
  print(round(exp(cbind(OR = coef(logit), confint.default(logit))), 3))
  
  #Cross-validation (PCA redone inside each fold)
  df <- d[, c(kmer_cols, "status")]
  fit_cv <- function(ctrl) {
    suppressWarnings(caret::train(status ~ ., data = df, method = "glm",
                                  family = "binomial",
                                  preProcess = c("center", "scale", "pca"), trControl = ctrl))
  }
  fit_loocv <- fit_cv(trainControl(method = "LOOCV",
                                   preProcOptions = list(pcaComp = n_pc),
                                   savePredictions = "final"))
  fit_pt  <- fit_cv(trainControl(method = "cv",
                                   index = groupKFold(d$patient, k = length(levels(d$patient))),
                                   preProcOptions = list(pcaComp = n_pc),
                                   savePredictions = "final"))
  
  cat("\n LOOCV (leave one sample out)\n")
  print(confusionMatrix(fit_loocv$pred$pred, fit_loocv$pred$obs, positive = "cancer"))
  
  cat("\n Leave-one-patient-out \n")
  print(confusionMatrix(fit_pt$pred$pred, fit_pt$pred$obs, positive = "cancer"))
  
  #Return a one-row summary
  invisible(list(
    summary= data.frame(
    k = k, n_kmers = length(kmer_cols),
    var_PC1_to_PCn = round(sum(var_exp[1:n_pc]) * 100, 1),
    model_p = round(pchisq(lr, df = n_pc, lower.tail = FALSE), 3),
    LOOCV_accuracy   = round(mean(fit_loocv$pred$pred == fit_loocv$pred$obs), 3),
    ptout_accuracy = round(mean(fit_pt$pred$pred  == fit_pt$pred$obs), 3)), 
    d= d, pca= pca, var_exp= var_exp, logit= logit))
}

# Run for k= 2, k = 3 and k = 4
res_2 <- analyze_k("C:/Users/sejal/Downloads/k2_s2e6_c4_freqs.csv", k = 2)
res_3 <- analyze_k("C:/Users/sejal/Downloads/k3_s2e6_c4_freqs.csv", k = 3)
res_4 <- analyze_k("C:/Users/sejal/Downloads/k4_s2e6_c4_freqs.csv", k = 4)

cat("\n Summary for each k: \n")
results <- rbind(res_2$summary, res_3$summary, res_4$summary)
print(results)

graphics.off()

#===========================================================
##generating images for presentation to follow the storytelling guidelines

png("pca_pc1_pc3_k2.png", width = 1600, height = 900, res = 170)
par(mar = c(6, 5, 5.5, 2), las = 1, col.axis = ink2, col.lab = ink)

d2 <- res_2$d
pca2 <- res_2$pca 
var_exp2 <- res_2$var_exp
logit2 <- res_2$logit

is_cancer <- d2$status == 'cancer'
pc1 <- pca2$x[, 1]
pc3 <- pca2$x[, 3]

#Changing the PC sign for better comprehension; signs are arbitrary anyways. 
b3 <- coef(logit2)["PC3"]
if (mean(pc3[is_cancer]) < 0){pc3 <- -pc3; b3 <- -b3}
or3 <- exp(b3)
    p3 <- summary(logit2)$coefficients['PC3', 'Pr(>|z|)']
    
#setting color theme: orange= cancer, blue= noncancer
orange <- "#f47230"; blue <- "#257de0"
ink <- "#1f1f1f"; ink2 <- "#5e5e5e"; grid_col <- "#e7e7e7"; axis_col <- "#c2c2c2"

#plot

plot(pc1, pc3, type= 'n', axes= FALSE, 
     xlim= range(pc1) + c(-0.5, 0.5), ylim= range(pc3) + c(-0.4, 0.6), 
     xlab= paste0('PC1 (', round(res_2$var_exp[1] *100, 1), '% of variance)'), 
     ylab= paste0('PC3 (', round(res_2$var_exp[3] * 100, 1), '% of variance)'))
abline(h= pretty(pc3), v= pretty(pc1), col= grid_col)
axis(1, col= axis_col); axis(2, col= NA)

#group means on PC3: comparison the title claims
m_c <- mean(pc3[is_cancer]); m_n <- mean(pc3[!is_cancer])
abline(h = m_c, col = orange, lty = 2, lwd = 2)
abline(h = m_n, col = blue,   lty = 2, lwd = 2)
text(max(pc1) + 0.5, m_c, "cancer mean",     adj= c(1.05, -0.5), cex = 0.75, col = ink2)
text(max(pc1) + 0.5, m_n, "non-cancer mean", adj= c(1.05, 1.5), cex = 0.75, col = ink2)

points(pc1, pc3, pch = ifelse(is_cancer, 17, 16),
       col = ifelse(is_cancer, orange, blue), cex = 1.6)

legend("topleft", bty = "n", text.col = ink, pt.cex = 1.4,
       legend = c("Cancer (ABC + EBC)", "Non-cancer (ABCA + BBT)"),
       pch = c(17, 16), col = c(orange, blue))

mtext("Cancer samples sit higher on PC3 than non-cancer samples",
      side = 3, line = 3, adj = 0, cex = 1.3, font = 2, col = ink)
mtext(paste0("PCA of k = 2 frequencies; PC3 predicts cancer status (OR = ",
             round(or3, 1), ", p = ", signif(p3, 2), "); dashed lines = group means"),
      side = 3, line = 1.6, adj = 0, cex = 0.9, col = ink2)
mtext(paste("Source: NCBI BioProject PRJNA1542155. n = 24 samples",
            "(6 ABC, 6 ABCA, 6 EBC, 6 BBT); none excluded."),
      side = 1, line = 4.5, adj = 0, cex = 0.65, col = ink2)

dev.off()

cat('Saved image in', getwd(),"\n")

graphics.off()
#===============================================
#combined scree plot, k= 2,3,4

# ---- % variance explained per PC, for each k ---------------
var_list <- list(res_2$var_exp, res_3$var_exp, res_4$var_exp)
var_list <- lapply(var_list, function(v) 100 * v)          
k_vals   <- c(2, 3, 4)
cum3     <- sapply(var_list, function(v) round(sum(v[1:3])))   # % in PC1-PC3
n_show   <- 8                                               # PCs to display

# ---- Colors ----------------------------------------------
# k is ordered (2 < 3 < 4), so one hue from dark to light does the single job
# "which k". Orange/blue stay reserved for cancer/non-cancer elsewhere.
cols <- c("#1D4E54", "#4E8E95", "#9FC5C9")                  # dark -> light teal
pchs <- c(16, 17, 15)                                       # circle, triangle, square
ink <- "#1f1f1f"; ink2 <- "#5e5e5e"; grid_col <- "#e7e7e7"; axis_col <- "#c2c2c2"

# ---- Plot-------------------------------
png("scree_all_k.png", width = 1600, height = 900, res = 170)
par(mar = c(6, 5, 5.5, 2), las = 1, col.axis = ink2, col.lab = ink)

plot(NA, xlim = c(0.8, n_show + 0.2), ylim = c(0, 70), axes = FALSE,
     xlab = "Principal component",
     ylab = "Variance explained (%)")                     
abline(h = seq(0, 70, 10), col = grid_col)                  # light grid
axis(1, at = 1:n_show, labels = paste0("PC", 1:n_show), col = axis_col)
axis(2, at = seq(0, 70, 10), labels = paste0(seq(0, 70, 10), "%"),
     col = NA, col.ticks = NA)

# Shade the 3 PCs used in every model 
rect(0.6, 0, 3.4, 70, col = adjustcolor(ink, 0.05), border = NA)
text(2, 67, "3 PCs used in every model", cex = 0.8, col = ink2)

# One line per k
for (i in 1:3) {
  lines(1:n_show, var_list[[i]][1:n_show], type = "o", lwd = 2,
        col = cols[i], pch = pchs[i], cex = 1.2)
}

# Legend also carries the comparison the title claims (% in PC1-PC3)
legend("topright", bty = "n", text.col = ink, lwd = 2, pt.cex = 1.2,
       col = cols, pch = pchs,
       legend = paste0("k = ", k_vals, "  (PC1-3: ", cum3, "%)"))

mtext("Longer k-mers spread the variance across more components",
      side = 3, line = 3, adj = 0, cex = 1.3, font = 2, col = ink)
mtext(paste0("First three PCs capture ", cum3[1], "% of variance at k = 2, ",
             cum3[2], "% at k = 3 and ", cum3[3], "% at k = 4"),
      side = 3, line = 1.6, adj = 0, cex = 0.9, col = ink2)

mtext(paste("Source: NCBI BioProject PRJNA1542155. n = 24 samples",
            "(6 ABC, 6 ABCA, 6 EBC, 6 BBT); none excluded."),
      side = 1, line = 4.5, adj = 0, cex = 0.65, col = ink2)

dev.off()                                                 
cat("Saved scree_all_k.png in", getwd(), "\n")

graphics.off()
#===========================================================================
#accuracy by k: LOOCV vs grouped CV

# ---- Collect results
get_sum <- function(r) if (is.data.frame(r)) r else r$summary
results <- rbind(get_sum(res_2), get_sum(res_3), get_sum(res_4))
print(results)

k_vals <- results$k
grp    <- 100 * results$ptout_accuracy    # grouped CV (patients kept together)
loocv  <- 100 * results$LOOCV_accuracy

# ---- Colors
violet <- "#E2CFEA"; ink <- "#1f1f1f"; ink2 <- "#5e5e5e"
grid_col <- "#e7e7e7"; axis_col <- "#c2c2c2"

png("accuracy_by_k.png", width = 1600, height = 900, res = 170)
par(mar = c(6, 5, 5.5, 2), las = 1, col.axis = ink2, col.lab = ink)

plot(NA, xlim = c(1.7, 4.5), ylim = c(30, 100), axes = FALSE,
     xlab = "k-mer length",
     ylab = "Accuracy on held-out samples (%)")       
abline(h = seq(30, 100, 10), col = grid_col)
axis(1, at = k_vals, labels = paste0("k = ", k_vals), col = axis_col)
axis(2, at = seq(30, 100, 10), labels = paste0(seq(30, 100, 10), "%"),
     col = NA, col.ticks = NA)

# chance line
usr <- par("usr")                                  # plot boundaries
text(usr[2], 50, "Chance (50%)", adj = c(1.05, -0.5), cex = 0.8, col = ink2)

# LOOCV (comparison): gray, open circles, labels below
lines(k_vals, loocv, col = axis_col, lwd = 2)
points(k_vals, loocv, pch = 1, col = ink2, cex = 1.5, lwd = 2)
text(k_vals, loocv, paste0(round(loocv), "%"), pos = 1, offset = 0.8, cex = 0.85, col = ink2)

# Grouped CV (main)
lines(k_vals, grp, col = violet, lwd = 2.5)
points(k_vals, grp, pch = 16, col = violet, cex = 1.7)
text(k_vals, grp, paste0(round(grp), "%"), pos = 3, offset = 0.8, cex = 0.9,
     col = ink, font = 2)

legend("topright", bty = "n", text.col = ink, lwd = c(2.5, 2), pt.cex = c(1.5, 1.3),
       legend = c("Grouped CV, patients held out together (main)",
                  "Leave-one-sample-out (LOOCV)"),
       pch = c(16, 1), col = c(violet, ink2))

mtext("Accuracy falls as k-mers get longer; k = 2 performs best",
      side = 3, line = 3, adj = 0, cex = 1.3, font = 2, col = ink)
mtext(paste0("Logistic regression on 3 PCs. Grouped CV accuracy: ",
             paste0(round(grp), "%", collapse = ", "), " for k = ",
             paste(k_vals, collapse = ", ")),
      side = 3, line = 1.6, adj = 0, cex = 0.9, col = ink2)
# rule 5
mtext(paste("Source: NCBI BioProject PRJNA1542155. n = 24 samples",
            "(6 ABC, 6 ABCA, 6 EBC, 6 BBT); none excluded."),
      side = 1, line = 4.5, adj = 0, cex = 0.65, col = ink2)

dev.off()                                           
cat("Saved accuracy_by_k.png in", getwd(), "\n")

graphics.off()
#=======================================================
#loading graphs

d2   <- res_2$d
pca2 <- res_2$pca
is_cancer <- d2$status == "cancer"

load3 <- pca2$rotation[, "PC3"]                       # weight of each k-mer on PC3
if (mean(pca2$x[is_cancer, 3]) < 0) load3 <- -load3   # same flip as the scatter plot
load3 <- sort(load3)                                  # smallest at bottom, largest at top


teal <- "#1F7A83"; light <- "#d9d9d9"
ink <- "#1f1f1f"; ink2 <- "#5e5e5e"; grid_col <- "#e7e7e7"
top  <- abs(load3) >= 0.25
cols <- ifelse(top, teal, light)

png("pc3_loadings_k2.png", width = 1000, height = 900, res = 170)   # half-slide size
par(mar = c(7.5, 4, 5.5, 2), las = 1, col.axis = ink2, col.lab = ink,
    cex.axis = 0.85, cex.lab = 0.9, mgp = c(3, 0.6, 0))

xl <- c(-0.6, 0.8)
# first pass: empty bars to set up the axes, then grid, then real bars on top
bp <- barplot(load3, horiz = TRUE, col = NA, border = NA, xlim = xl, axes = FALSE,
              names.arg = names(load3), cex.names = 0.8,
              xlab = " ")   # rule 2
abline(v = seq(-0.6, 0.8, 0.2), col = grid_col)
barplot(load3, horiz = TRUE, col = cols, border = NA, add = TRUE, axes = FALSE,
        names.arg = rep("", length(load3)))
abline(v = 0, col = ink2)
ticks <- seq(-0.6, 0.8, 0.2)
axis(1, at = ticks, labels = sprintf("%.1f", ticks), col = NA, col.ticks = ink2)

# direct labels on the highlighted bars only
text(load3[top], bp[top], sprintf("%+.2f", load3[top]),
     pos = ifelse(load3[top] > 0, 4, 2), cex = 0.8, col = ink)

# line 2: which direction is which
mtext("lowers PC3", side = 1, at = -0.4, line = 2.0, cex = 0.75, col = ink2)
mtext("raises PC3 (cancer side)", side = 1, at = 0.45, line = 2.0, cex = 0.75, col = ink2)
# line 3.6: axis title
mtext("Loading on PC3 (weight of each dinucleotide)", side = 1, line = 3.6,
      cex = 0.9, col = ink)
# line 5.6: source
mtext("Source: NCBI BioProject PRJNA1542155. n = 24 samples; none excluded.",
      side = 1, line = 5.6, adj = 0, cex = 0.6, col = ink2)

mtext("AC and TC raise PC3; TG and CT lower it",
      side = 3, line = 3, adj = 0, cex = 1.15, font = 2, col = ink)
mtext("PC3 loadings of k = 2. Higher PC3 = more cancer-like profile",
      side = 3, line = 1.6, adj = 0, cex = 0.8, col = ink2)

dev.off()
cat("Saved pc3_loadings_k2.png in", getwd(), "\n")
round(rev(load3), 2)   # check the values

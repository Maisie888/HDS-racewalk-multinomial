# HDS - MINI PROJECT

# MAKE SURE TO SET CORRECT WORKING DIRECTORY
# KEY POINT: USING NAMED METABOLITE DATA

######################################################################################
# CLEANING DATA
######################################################################################

# File names - edit to match your saved CSVs
files <- c("MSdata_ST003349_AN005485-AminoAcids-Derivatives.csv",
           "MSdata_ST003349_AN005486-Fatty&BileAcids.csv",
           "MSdata_ST003349_AN005487-OrganicAcids.csv",
           "MSdata_ST003349_AN005488-Gut-Microbiata.csv",
           "MSdata_ST003349_AN005489-Phospholipids-Acylcarnitines.csv",
           "MSdata_ST003349_AN005490-Sterols,Oxysterols&Diacylglycerols.csv")

# 1. Read each CSV from the data/ folder
datasets <- lapply(file.path("data", files), read.csv,
                   check.names = FALSE, stringsAsFactors = FALSE)

# 2. Keep obs names from the first file only, drop it from the rest
obs <- datasets[[1]][, c("Samples", "Factors")]
datasets  <- lapply(datasets, function(d) d[, names(d) != "Factors"])

# 3. Merge all panels by sample ID

# First make sure all datasets have samples in the same order
# order says row 39 is first - gives order of original dataset row
datasets[[1]]$Samples[39] # = 79_1
datasets[[1]]$Samples[58] # = 79_2
datasets[[1]]$Samples[order(datasets[[1]]$Samples)]
obs <- obs[order(datasets[[1]]$Samples),] # puts the Samples & corresponding Factors in order
datasets <- lapply(datasets, function(d) d[order(d$Samples), ]) # orders the rows in order of Samples

# Check correct and same order of Samples in each dataset before merging
sapply(datasets, function(d) identical(d$Samples, datasets[[1]]$Samples))
identical(obs$Samples, datasets[[1]]$Samples)

# now use cbind()
racewalk_full_data <- cbind(obs,
                            datasets[[1]][-1],
                            datasets[[2]][-1],
                            datasets[[3]][-1],
                            datasets[[4]][-1],
                            datasets[[5]][-1],
                            datasets[[6]][-1])

View(racewalk_full_data)

dim(racewalk_full_data) # = 76 x 878 (+ 2 extra columns for Samples & Factors)
# 876 feature columns are exactly 465 targeted metabolites + 411 targeted lipid


# 4. Find metabolites measured in more than one dataset/panel
repeated_metab <- unique(names(racewalk_full_data)[duplicated(names(racewalk_full_data))])
repeated_metab

# Check each repeated metabolite/lipid is only repeated at most twice
sapply(repeated_metab, function(m){
  sum(names(racewalk_full_data) == m)
})
# Yes, all only repeated for at most 2 different methods

# correlation between the two copies of each repeated metabolite
corr_repeated_metab <- sapply(repeated_metab, function(m) {
  cols <- racewalk_full_data[, names(racewalk_full_data) == m]
  cor(cols[, 1], cols[, 2])
})

# Make the cutoff for including repeated metabolites/lipids:
# abs(correlation of repeated cols) >= 0.9 (i.e. large corr between repeats)
pdf("repeated_metab_corr.pdf", width = 7, height = 4.5)
cols <- ifelse(abs(corr_repeated_metab) >= 0.9, "grey40", "purple")

par(mar = c(8, 3, 3, 1))                    # room for long names
bp <- barplot(corr_repeated_metab,
              ylim = c(-1, 1.1), col = cols, border = NA,
              las = 2, cex.names = 0.9,
              ylab = "Correlation",
              main = "Correlation between Repeated Metabolites/Lipids\n(Repeated Measurements using Different Methods)")

abline(h = c(0.9, -0.9), col = "red", lty = 2)
abline(h = 0, col = "grey70")
text(x = max(bp), y = c(0.9, -0.9), labels = c("r = 0.9", "r = -0.9"),
     pos = 3, col = "red", cex = 0.8)        # labels sit just above each line
legend(x = min(bp) - 0.8, y = -0.2,          # top-left corner of the legend
       legend = c("|r| >= 0.9: repeated metabolites/lipids\nremoved (one copy kept)",
                  "|r| < 0.9: both copies kept"),
       fill = c("grey40", "purple"), border = NULL,
       bty = "n", cex = 0.75, y.intersp = 1)
dev.off()
# The copies can disagree because the methods differ in extraction, column, 
# derivatisation and calibration standards. A compound can be measured precisely on the 
# panel designed around it and only roughly on another, especially if it’s near that method’s 
# detection limit.

# Rename repeated metabolite/lipid columns, as none were removed after cutoff
names(racewalk_full_data) <- make.unique(names(racewalk_full_data), sep = "_")
# "Capric acid", "Capric acid_1", ...
# Check col names are unqiue
sum(duplicated(names(racewalk_full_data)))

# The copies can disagree because the methods differ in extraction, column, 
# derivatisation and calibration standards. A compound can be measured precisely on the 
# panel designed around it and only roughly on another, especially if it’s near that method’s 
# detection limit.

# 5. Add athlete and time point from the sample ID (e.g. 79_2)
# sub(pattern, replacement, x) finds the first match of pattern in each string of x and replaces it with replacement
# _.* means “the underscore and everything after it”
racewalk_full_data$athlete <- factor(sub("_.*", "", racewalk_full_data$Samples))
racewalk_full_data$time    <- factor(sub(".*_", "", racewalk_full_data$Samples), levels = 1:4,
                                     labels = c("REST", "STAT", "REC3", "REC22"))
View(racewalk_full_data) # athlete and time are final 2 columns

# 6. Checks
dim(racewalk_full_data)                                  # 76 rows
table(racewalk_full_data$time)                           # 19 each
table(racewalk_full_data$time, racewalk_full_data$Factors)  # labels agree with Factors
sum(!sapply(racewalk_full_data, is.numeric))             # 4 (Samples, Factors, athlete, time)
sum(is.na(racewalk_full_data))                           # missing values
# One value was missing in the deposited data (not explained in the original paper) and was 
# imputed with the athlete’s mean across the other time points.

# Find the missing value
na_pos <- which(is.na(racewalk_full_data), arr.ind = TRUE)
r   <- na_pos[1, "row"]   # row = the sample
col <- na_pos[1, "col"]   # column = the metabolite
racewalk_full_data[r,col]

racewalk_full_data$Samples[r]       # which sample
names(racewalk_full_data)[col]      # which metabolite

# rows for the same athlete
same_athlete <- racewalk_full_data$athlete == racewalk_full_data$athlete[r]

# replace the NA with that athlete's mean of the other time points
racewalk_full_data[r, col] <- mean(racewalk_full_data[same_athlete, col], na.rm = TRUE)

# check
sum(is.na(racewalk_full_data))   # should be 0

View(racewalk_full_data)

# 7. X and Y for glmnet

# Create the covariates design matrix X being all columns of racewalk_full_data 
# except the time column.
id_cols <- c("Samples", "Factors", "athlete", "time")
X <- as.matrix(racewalk_full_data[, !names(racewalk_full_data) %in% id_cols])
# Create the response variable vector Y being the time column of racewalk_full_data
Y <- as.matrix(racewalk_full_data$time) # time is a Factor

dim(X)          # 76 x 876
is.numeric(X)   # should be TRUE

# Check for zeroes before log transforming
sum(X == 0, na.rm = TRUE)          # total number of zeros - no zeroes in dataset
sum(X < 0,  na.rm = TRUE)          # negatives (log can't handle these either)
sum(is.na(X))                      # missing values

zero_cols <- colSums(X == 0, na.rm = TRUE)
zero_cols[zero_cols > 0]           # which columns have zeros, and how many

# Need to log scale the data to reduce heteroscedasticity in metabolic data
X <- log(X)
X <- scale(X, center = TRUE, scale = TRUE)

# Checking rank of matrix
# Rank of X using the R function qr.
QRdecomp <- qr(X)
rankX <- QRdecomp$rank
rankX # = 75 (does not equal 76)
# calculate the inverse of matrix X^T X using the R function solve and observe that 
# the inverse does not exist due to singularity as n < p
solve(t(X)%*%X) # NOT INVERTIBLE

#################################################################################
# CORRELATION OF COVARIATES
#################################################################################
#Calculate the pairwise correlation between covariates (metabolites/lipids) 
# using the following line of code:
corrX <- cor(X)
# Try the following to get a histogram of the pairwise correlations 
#(rounded for some simplicity)
corrX <- round(corrX,4)
hist(corrX)

pdf("subset50metab_corr.pdf", width = 8, height = 8)
library(reshape2)
corrX <- corrX[1:50,1:50]
melted_corrX <- melt(corrX)
head(melted_corrX)
library(ggplot2)
print(
  ggplot(data = melted_corrX, aes(Var2, Var1, fill = value))+
    geom_tile(color = "white")+
    scale_fill_gradient2(low = "blue", high = "red", mid = "white",
                         midpoint = 0, limit = c(-1,1), space = "Lab",
                         name="Pearson\nCorrelation") +
    theme_minimal()+
    theme(axis.text.x = element_text(angle = 90, vjust = 0,
                                     size = 8, hjust = 0),
          axis.text.y = element_text(size = 8))+
    coord_fixed()
)
dev.off()

##################################################################################
# Multinomial Regression
##################################################################################
library(glmnet)

set.seed(123) # reproducible folds

athletes <- levels(racewalk_full_data$athlete)          # the 19 athletes (as athlete column is Factor)
K <- 5 # 5 folds
fold_of_athlete <- sample(rep(1:K, length.out = length(athletes)), replace=FALSE) # each athlete over all time points falls in same fold
# 5 has fewer observations than other 4 folds
names(fold_of_athlete) <- athletes # which athletes pair up with which fold 

foldid <- fold_of_athlete[as.character(racewalk_full_data$athlete)]
foldid <- as.integer(foldid)

table(foldid, racewalk_full_data$athlete)    # check: each athlete & time points in one fold only

#########################################################################################################
# Lasso regression (ungrouped multinomial)
# Lasso will give a sparse model - as it will shrink coeffcients to zero
model_cv_lasso <- cv.glmnet(
  X, Y,
  family           = "multinomial",   # 4-class outcome: REST, STAT, REC3, REC22
  alpha            = 1,               # alpha = 1 -> lasso penalty
  type.multinomial = "ungrouped",     # each beta_jl penalised separately: a metabolite can be
  # selected for one time point but zero for another
  lambda.min.ratio = 1e-7,            # smallest lambda = 1e-7 * lambda_max, extends the path
  # to weaker penalties
  foldid           = foldid,          # athlete-level folds: all 4 samples (time-points) of an athlete in 1 fold
  type.measure     = "deviance"       # CV loss = multinomial deviance (smoother than misclassification)
)

pdf("model_cv.glmnet_lasso-lambda_opt_lasso.pdf", width = 6, height = 5)
plot(model_cv_lasso)                  # CV deviance vs log(lambda), with lambda.min and lambda.1se marked
dev.off()

lambda_opt_lasso <- model_cv_lasso$lambda.min   # lambda with the smallest mean CV deviance
lambda_opt_lasso

# The coefficient profile plot with the different values of lambda from CV showing 
# the variable selection of lasso with different values of lambda:
pdf("model_cv_lasso-coef_profile_plot.pdf", width = 8, height = 5)
plot(model_cv_lasso$glmnet.fit, xvar="lambda")
dev.off()

# Fit the lasso regression with the CV optimal value of λ and to get the estimates of 
# parameters:
model_opt_lasso <- glmnet(X, Y, alpha=1,
                          family = "multinomial",
                          type.multinomial = "ungrouped",
                          lambda.min.ratio = 1e-7)
coef_list <- coef(model_cv_lasso, s = lambda_opt_lasso)   # list of 4 sparse matrices
names(coef_list)                                          # REST STAT REC3 REC22

betahat_lasso <- as.data.frame(as.matrix(cbind(coef_list[["REST"]],
                                               coef_list[["STAT"]],
                                               coef_list[["REC3"]],
                                               coef_list[["REC22"]])))
colnames(betahat_lasso) <- c("REST", "STAT", "REC3", "REC22")
head(betahat_lasso)
betahat_lasso_nointercepts <- betahat_lasso[-1,] # ignoring the intercept from the beta 
head(betahat_lasso_nointercepts)

# Investigate number of zero coefs for each of the 4 classes model
pdf("lasso_zero_coefs_barplot.pdf", width = 7, height = 4.5)
zero_coefs <- colSums(betahat_lasso_nointercepts == 0)
p <- nrow(betahat_lasso_nointercepts)                 # total number of metabolites/lipids

bar_cols <- c("grey60", "tomato", "orange", "steelblue")   # one colour per time point

bp <- barplot(zero_coefs,
              col    = bar_cols,
              border = NA,
              ylim   = c(0, p * 1.1),                  # headroom for the labels
              ylab   = "Number of Zero Coefficients",
              xlab   = "Time Point",
              main   = "Lasso Multinomial Logistic Regression:\nZero Coefficients per Class")

abline(h = p, lty = 2, col = "grey40")                 # reference line: all p coefficients
text(bp, zero_coefs, labels = zero_coefs, pos = 3, cex = 0.9)   # counts above bars

dev.off()

# Now look at only those coefs that are non-zero
# keep only metabolites selected for at least one time point (drop intercept)
selected_lasso <- betahat_lasso_nointercepts[rowSums(betahat_lasso_nointercepts != 0) > 0, ]
nrow(selected_lasso)       # number of selected metabolites - there are 69 selected metabolites
selected_lasso

# Look at the non-zero coefs for each class
rest_lasso <- rownames(selected_lasso)[selected_lasso$REST != 0]
stat_lasso <- rownames(selected_lasso)[selected_lasso$STAT != 0]
rec3_lasso <- rownames(selected_lasso)[selected_lasso$REC3 != 0]
rec22_lasso <- rownames(selected_lasso)[selected_lasso$REC22 != 0]

selected_by_class <- lapply(names(selected_lasso),
                            function(b) rownames(selected_lasso)[selected_lasso[[b]] != 0])
names(selected_by_class) <- names(selected_lasso)   # label the list REST, STAT, REC3, REC22

nonzero_coefs <- sapply(selected_by_class, length)  # how many selected per time point

# Investigate number of non-zero coefs for each of the 4 classes model
pdf("lasso_non-zero_coefs_barplot.pdf", width = 7, height = 4.5)
p <- nrow(betahat_lasso_nointercepts)                 # total number of metabolites/lipids

bar_cols <- c("grey60", "tomato", "orange", "steelblue")   # one colour per time point

bp <- barplot(nonzero_coefs,
              col    = bar_cols,
              border = NA,
              ylim   = c(0, max(nonzero_coefs) * 1.15),   # headroom for the labels
              ylab   = "Number of Non-Zero Coefficients",
              xlab   = "Time Point",
              main   = paste0("Lasso Multinomial Logistic Regression:\n",
                              "Non-Zero Coefficients per Class (Out of p = ", p, ")"))

text(bp, nonzero_coefs, labels = nonzero_coefs, pos = 3, cex = 0.9)   # counts above bars

dev.off()

# Compare coefs lists for each class
rest_stat <- setdiff(rest_lasso,stat_lasso)
length(rest_stat)/(length(rest_lasso) + length(stat_lasso)) # Percentage different

rest_rec3 <- setdiff(rest_lasso,rec3_lasso)
length(rest_rec3)/(length(rest_lasso) + length(rec3_lasso)) # Percentage different

rest_rec22 <- setdiff(rest_lasso,rec22_lasso)
length(rest_rec22)/(length(rest_lasso) + length(rec22_lasso)) # Percentage different

stat_rec3 <- setdiff(stat_lasso,rec3_lasso)
length(stat_rec3)/(length(stat_lasso) + length(rec3_lasso)) # Percentage different

stat_rec22 <- setdiff(stat_lasso,rec22_lasso)
length(stat_rec22)/(length(stat_lasso) + length(rec22_lasso)) # Percentage different

rec3_rec22 <- setdiff(rec3_lasso,rec22_lasso)
length(rec3_rec22)/(length(rec3_lasso) + length(rec22_lasso)) # Percentage different

# Comparing magnitude/size of coefs

### 1
# difference STAT - REST for each selected metabolite (keeps rownames)
diff_stat <- selected_lasso$STAT - selected_lasso$REST
names(diff_stat) <- rownames(selected_lasso)

# top 5 by absolute size, showing the signed value (+ = higher after exercise)
top5_stat <- diff_stat[order(-abs(diff_stat))][1:5]
top5_stat

# as a tidy table with REST and STAT coefficients alongside
top_names <- names(top5_stat)
diff_stat_tab <- data.frame(selected_lasso[top_names, c("REST", "STAT")],
                            STAT_minus_REST = round(top5_stat, 3))

### 2
# difference REC3 - REST for each selected metabolite (keeps rownames)
diff_rec3 <- selected_lasso$REC3 - selected_lasso$REST
names(diff_rec3) <- rownames(selected_lasso)

# top 5 by absolute size, showing the signed value (+ = higher after exercise)
top5_rec3 <- diff_rec3[order(-abs(diff_rec3))][1:5]
top5_rec3

# as a tidy table with REST and REC3 coefficients alongside
top_names <- names(top5_rec3)
data.frame(selected_lasso[top_names, c("REST", "REC3")],
           REC3_minus_REST = round(top5_rec3, 3))

### 3
# difference REC22 - REST for each selected metabolite (keeps rownames)
diff_rec22 <- selected_lasso$REC22 - selected_lasso$REST
names(diff_rec22) <- rownames(selected_lasso)

# top 5 by absolute size, showing the signed value (+ = higher after exercise)
top5_rec22 <- diff_rec22[order(-abs(diff_rec22))][1:5]
top5_rec22

# as a tidy table with REST and REC22 coefficients alongside
top_names <- names(top5_rec22)
data.frame(selected_lasso[top_names, c("REST", "REC22")],
           REC22_minus_REST = round(top5_rec22, 3))

# top n metabolites for one time point, relative to REST
top_vs_rest <- function(tp, n = 5) {
  d <- selected_lasso[[tp]] - selected_lasso$REST
  names(d) <- rownames(selected_lasso)
  top <- d[order(-abs(d))][1:n]
  out <- data.frame(selected_lasso[names(top), c("REST", tp)], top)
  names(out)[3] <- paste0(tp, "_minus_REST")
  round(out, 3)
}

top_vs_rest("STAT")
top_vs_rest("REC3")
top_vs_rest("REC22")

# top n metabolites for one time point, relative to STAT
top_vs_stat <- function(tp, n = 5) {
  d <- selected_lasso[[tp]] - selected_lasso$STAT
  names(d) <- rownames(selected_lasso)
  top <- d[order(-abs(d))][1:n]
  out <- data.frame(selected_lasso[names(top), c("STAT", tp)], top)
  names(out)[3] <- paste0(tp, "_minus_STAT")
  round(out, 3)
}

top_vs_stat("REC3")
top_vs_stat("REC22")

# top n metabolites for one time point, relative to REC3
top_vs_rec3 <- function(tp, n = 5) {
  d <- selected_lasso[[tp]] - selected_lasso$REC3
  names(d) <- rownames(selected_lasso)
  top <- d[order(-abs(d))][1:n]
  out <- data.frame(selected_lasso[names(top), c("REC3", tp)], top)
  names(out)[3] <- paste0(tp, "_minus_REC3")
  round(out, 3)
}

top_vs_rec3("REC22")

# signed differences tp - ref for the top n metabolites
top_vs <- function(tp, ref, n = 8, coefs = selected_lasso) {
  d <- coefs[[tp]] - coefs[[ref]] # beta_ell - beta_ref (which is REST class)
  names(d) <- rownames(coefs)
  d <- d[d != 0] # remove zero coefs
  top <- d[order(-abs(d))][1:min(n, length(d))] # take n NON-ZERO top metabolite differences (may be fewer than n if lots of differences of zero)
  rev(top)   # horizontal barplot draws the first bar at the bottom,
  # so reverse to put the largest at the top
}

plot_top <- function(tp, ref, n = 8) {
  top <- top_vs(tp, ref, n)
  barplot(top, horiz = TRUE, las = 1, border = NA,
          col  = ifelse(top > 0, "tomato", "steelblue"),
          xlab = "Difference in Coefficients (log-odds)",
          main = paste(tp, "vs", ref), cex.names = 1.0)
  abline(v = 0, col = "grey40")
}

pdf("top_vs_rest_bars.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 11, 3, 1))   # wide left margin for names
for (tp in c("STAT", "REC3", "REC22")) plot_top(tp, "REST")
dev.off()

pdf("top_vs_stat&rec_bars.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 14, 3, 1))   # wide left margin for names
for (tp in c("REC3", "REC22")) plot_top(tp, "STAT")
plot_top("REC22", "REC3")           # REC22 - REC3, lasso
dev.off()

##############################################################################################
# Ridge regression (ungrouped multinomial)
# Ridge shrinks coefficients towards zero, but never to exactly zero (for any finite λ). 
# So every metabolite stays in the model, just with a smaller coefficient.

# Using same 5 fold cross-validation method as used for lasso previously
model_cv_ridge <- cv.glmnet(
  X, Y,
  family           = "multinomial",   # 4-class outcome: REST, STAT, REC3, REC22
  alpha            = 0,               # alpha = 0 -> ridge penalty
  # NOTE: type.multinomial not needed here as no zero coefs for ridge 
  lambda.min.ratio = 1e-7,            # smallest lambda = 1e-7 * lambda_max, extends the path
  # lambda_opt_ridge == min(model_cv_ridge$lambda)   # TRUE means it hit the boundary (for 1e-5)
  # to weaker penalties
  foldid           = foldid,          # athlete-level folds: all 4 samples (time-points) of an athlete in 1 fold
  type.measure     = "deviance"       # CV loss = multinomial deviance (smoother than misclassification)
)

pdf("model_cv.glmnet_ridge-lambda_opt_ridge.pdf", width = 6, height = 5)
plot(model_cv_ridge)                  # CV deviance vs log(lambda), with lambda.min and lambda.1se marked
dev.off()

lambda_opt_ridge <- model_cv_ridge$lambda.min   # lambda with the smallest mean CV deviance
lambda_opt_ridge

# The coefficient profile plot with the different values of lambda from CV showing 
# shrinkage of ridge coefficients:
pdf("model_cv_ridge-coef_profile_plot.pdf", width = 8, height = 5)
plot(model_cv_ridge$glmnet.fit, xvar="lambda")
dev.off()

# Fit the ridge regression with the CV optimal value of λ and to get the estimates of 
# parameters:
model_opt_ridge <- glmnet(X, Y, alpha=0,
                          family = "multinomial",
                          lambda.min.ratio = 1e-7)
coef_list <- coef(model_cv_ridge, s = lambda_opt_ridge)   # list of 4 sparse matrices
names(coef_list)                                          # REST STAT REC3 REC22

# Checking model_cv_ridge and model_opt_ridge give same coefs for lambda_opt_ridge - they do!!
a <- coef(model_cv_ridge,  s = lambda_opt_ridge)
b <- coef(model_opt_ridge, s = lambda_opt_ridge)
mapply(function(x, y) isTRUE(all.equal(as.matrix(x), as.matrix(y))), a, b)

betahat_ridge <- as.data.frame(as.matrix(cbind(coef_list[["REST"]],
                                               coef_list[["STAT"]],
                                               coef_list[["REC3"]],
                                               coef_list[["REC22"]])))
colnames(betahat_ridge) <- c("REST", "STAT", "REC3", "REC22")
head(betahat_ridge)
betahat_ridge_nointercepts <- betahat_ridge[-1,] # ignoring the intercept from the beta 
head(betahat_ridge_nointercepts)

# signed differences tp - ref for the top n metabolites
top_vs_ridge <- function(tp, ref, n = 8, coefs = betahat_ridge_nointercepts) {
  d <- coefs[[tp]] - coefs[[ref]] # beta_ell - beta_ref (which is REST class)
  names(d) <- rownames(coefs)
  d <- d[d != 0] # remove zero coefs
  top <- d[order(-abs(d))][1:min(n, length(d))] # take n NON-ZERO top metabolite differences (may be fewer than n if lots of differences of zero)
  rev(top)   # horizontal barplot draws the first bar at the bottom,
  # so reverse to put the largest at the top
}

plot_top_ridge <- function(tp, ref, n = 8) {
  top <- top_vs_ridge(tp, ref, n)
  barplot(top, horiz = TRUE, las = 1, border = NA,
          col  = ifelse(top > 0, "tomato", "steelblue"),
          xlab = "Difference in Coefficients (log-odds)",
          main = paste(tp, "vs", ref), cex.names = 1.0)
  abline(v = 0, col = "grey40")
}

pdf("top_vs_rest_bars-Ridge.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 11, 3, 1))   # wide left margin for names
for (tp in c("STAT", "REC3", "REC22")) plot_top_ridge(tp, "REST")
dev.off()

pdf("top_vs_stat&rec_bars-Ridge.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 14, 3, 1))   # wide left margin for names
for (tp in c("REC3", "REC22")) plot_top_ridge(tp, "STAT")
plot_top_ridge("REC22", "REC3")     # REC22 - REC3
dev.off()

lambda_opt_ridge == min(model_cv_ridge$lambda)   # should be FALSE

########################################################################################
# Elastic Net - Practical 2 (Q2e&f)


# ---- Elastic net: tune alpha by cross-validation ----
alphas <- seq(0, 1, by = 0.1)            # 11 values: 0 = ridge, 1 = lasso
models_enet <- list()

for (a in alphas) {
  name <- paste0("alpha", a)
  models_enet[[name]] <- cv.glmnet(
    X, Y,
    family           = "multinomial",
    alpha            = a,
    type.multinomial = "ungrouped",
    lambda.min.ratio = 1e-7,
    foldid           = foldid,          # SAME folds for every alpha -> same as lasso/ridge 
    type.measure     = "deviance"
  )
}

# CV deviance at lambda.min for each alpha
results_enet <- data.frame(
  alpha      = alphas,
  cv_dev     = sapply(models_enet, function(m) min(m$cvm)), # minimised deviance for each elastic net over different alpha values
  cv_se      = sapply(models_enet, function(m) m$cvsd[which.min(m$cvm)]),
  lambda_min = sapply(models_enet, function(m) m$lambda.min),
  n_selected = sapply(models_enet, function(m) {
    B <- do.call(cbind, lapply(coef(m, s = "lambda.min"), as.numeric))[-1, ]
    sum(rowSums(B != 0) > 0) # number of non-zero coefficients for each elastic net model
  })
)
results_enet

# best alpha = smallest CV deviance
best <- results_enet[which.min(results_enet$cv_dev), ]
best
model_cv_enet <- models_enet[[paste0("alpha", best$alpha)]]

# plot CV deviance against alpha
pdf("elasticnet_alpha_tuning.pdf", width = 6, height = 4.5)
plot(results_enet$alpha, results_enet$cv_dev, type = "b", pch = 19,
     xlab = expression(alpha), ylab = "CV Multinomial Deviance (at lambda.min)",
     main = "Elastic Net: Choosing Alpha by Minimising \n Multinomial Deviance")
arrows(results_enet$alpha, results_enet$cv_dev - results_enet$cv_se,
       results_enet$alpha, results_enet$cv_dev + results_enet$cv_se,
       angle = 90, code = 3, length = 0.03, col = "grey50")
abline(v = best$alpha, lty = 2, col = "red")
dev.off()

# Check everything matches
min(model_cv_lasso$cvm) # alpha = 1
min(model_cv_ridge$cvm) # alpha = 0
min(model_cv_enet$cvm) # alpha = 0.6
results_enet

# Elastic net regression (ungrouped multinomial)
model_cv_enet <- cv.glmnet(
  X, Y,
  family           = "multinomial",   # 4-class outcome: REST, STAT, REC3, REC22
  alpha            = 0.6,             # optimal alpha = 0.6
  type.multinomial = "ungrouped",     # each beta_jl penalised separately: a metabolite can be
  # selected for one time point but zero for another
  lambda.min.ratio = 1e-7,            # smallest lambda = 1e-7 * lambda_max, extends the path
  # to weaker penalties
  foldid           = foldid,          # athlete-level folds: all 4 samples (time-points) of an athlete in 1 fold
  type.measure     = "deviance"      # CV loss = multinomial deviance (smoother than misclassification)
)

pdf("model_cv.glmnet_dpan-lambda_opt_enet.pdf", width = 6, height = 5)
plot(model_cv_enet)                  # CV deviance vs log(lambda), with lambda.min and lambda.1se marked
dev.off()

lambda_opt_enet <- model_cv_enet$lambda.min   # lambda with the smallest mean CV deviance
lambda_opt_enet

# The coefficient profile plot with the different values of lambda from CV showing 
# the variable selection of DPan lasso with different values of lambda:
pdf("model_cv_enet-coef_profile_plot.pdf", width = 8, height = 5)
plot(model_cv_enet$glmnet.fit, xvar="lambda")
dev.off()

# Fit the DPan lasso regression with the CV optimal value of λ and to get the estimates of 
# parameters:
model_opt_enet <- glmnet(X, Y, alpha=0.6, # optimal alpha = 0.6
                         family = "multinomial",
                         type.multinomial = "ungrouped",
                         lambda.min.ratio = 1e-7)
coef_list <- coef(model_cv_enet, s = lambda_opt_enet)   # list of 4 sparse matrices
names(coef_list)                                          # REST STAT REC3 REC22

betahat_enet <- as.data.frame(as.matrix(cbind(coef_list[["REST"]],
                                              coef_list[["STAT"]],
                                              coef_list[["REC3"]],
                                              coef_list[["REC22"]])))
colnames(betahat_enet) <- c("REST", "STAT", "REC3", "REC22")
head(betahat_enet)
betahat_enet_nointercepts <- betahat_enet[-1,] # ignoring the intercept from the beta 
head(betahat_enet_nointercepts)

# Now look at only those coefs that are non-zero
# keep only metabolites selected for at least one time point (drop intercept)
selected_enet <- betahat_enet_nointercepts[rowSums(betahat_enet_nointercepts != 0) > 0, ]
nrow(selected_enet)       # number of selected metabolites - there are 20 selected metabolites
selected_enet

# Look at the non-zero coefs for each class
selected_by_class <- lapply(names(selected_enet),
                            function(b) rownames(selected_enet)[selected_enet[[b]] != 0])
names(selected_by_class) <- names(selected_enet)   # label the list REST, STAT, REC3, REC22

nonzero_coefs <- sapply(selected_by_class, length)  # how many selected per time point

# Investigate number of non-zero coefs for each of the 4 classes model
pdf("enet_non-zero_coefs_barplot.pdf", width = 7, height = 4.5)
p <- nrow(betahat_dpan_nointercepts)                 # total number of metabolites/lipids

bar_cols <- c("grey60", "tomato", "orange", "steelblue")   # one colour per time point

bp <- barplot(nonzero_coefs,
              col    = bar_cols,
              border = NA,
              ylim   = c(0, max(nonzero_coefs) * 1.15),   # headroom for the labels
              ylab   = "Number of Non-Zero Coefficients",
              xlab   = "Time Point",
              main   = paste0("Elastic net Multinomial Logistic Regression:\n",
                              "Non-Zero Coefficients per Class (Out of p = ", p, ")"))

text(bp, nonzero_coefs, labels = nonzero_coefs, pos = 3, cex = 0.9)   # counts above bars

dev.off()

# Comparing between time-points

# signed differences tp - ref for the top n metabolites
top_vs_enet <- function(tp, ref, n = 8, coefs = selected_enet) {
  d <- coefs[[tp]] - coefs[[ref]] # beta_ell - beta_ref (which is REST class)
  names(d) <- rownames(coefs)
  d <- d[d != 0] # remove zero coefs
  top <- d[order(-abs(d))][1:min(n, length(d))] # take n NON-ZERO top metabolite differences (may be fewer than n if lots of differences of zero)
  rev(top)   # horizontal barplot draws the first bar at the bottom,
  # so reverse to put the largest at the top
}

plot_top_enet <- function(tp, ref, n = 8) {
  top <- top_vs_enet(tp, ref, n)
  barplot(top, horiz = TRUE, las = 1, border = NA,
          col  = ifelse(top > 0, "tomato", "steelblue"),
          xlab = "Difference in Coefficients (log-odds)",
          main = paste(tp, "vs", ref), cex.names = 1.0)
  abline(v = 0, col = "grey40")
}

pdf("top_vs_rest_bars-enet.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 11, 3, 1))   # wide left margin for names
for (tp in c("STAT", "REC3", "REC22")) plot_top_enet(tp, "REST")
dev.off()


########################################################################################
# Discriminative power lasso (DP-lasso) for categorical outcomes
########################################################################################

# Adapted from get_ANOVA_index in https://github.com/montnelia/DP.lasso/blob/main/R/functions.R
# (weights changed to log(1 + 1/F) to match Fuetterer et al. 2025, eq. 21)

# Analysis of variance (ANOVA) based measure of DP
get_ANOVA_index <- function(X, Y) {
  # For each metabolite k, fit a one-way ANOVA (a linear model with time point as a factor):
  #   metab_i = mu + alpha_time(i) + eps_i
  #     mu            = overall mean level of the metabolite
  #     alpha_time(i) = shift in mean for the time point of sample i (REST, STAT, REC3, REC22)
  #     eps_i         = random noise
  # The F statistic tests H0: all alpha's = 0 (same mean at every time point).
  # Large F -> metabolite separates the time points well -> small weight -> smaller penalty.
  F_stat <- numeric(ncol(X))
  for (k in 1:ncol(X)) {
    data <- data.frame(metab = X[, k], Y = Y)
    anov <- summary(aov(metab ~ Y, data = data))   # response (metabolite level) ~ grouping factor (time point)
    F_stat[k] <- anov[[1]]$`F value`[1]
  }
  w <- log(1 + 1 / F_stat)        # DPan weight, Fuetterer et al. (2025) eq. (21)
  names(w) <- colnames(X)
  w
}

w_dpan <- get_ANOVA_index(X, Y)
summary(w_dpan)                   # check: no NA / Inf

# Lasso regression (ungrouped multinomial) with DPan weights on coefficients
model_cv_dpan <- cv.glmnet(
  X, Y,
  family           = "multinomial",   # 4-class outcome: REST, STAT, REC3, REC22
  alpha            = 1,               # alpha = 1 -> lasso penalty
  type.multinomial = "ungrouped",     # each beta_jl penalised separately: a metabolite can be
  # selected for one time point but zero for another
  lambda.min.ratio = 1e-7,            # smallest lambda = 1e-7 * lambda_max, extends the path
  # to weaker penalties
  foldid           = foldid,          # athlete-level folds: all 4 samples (time-points) of an athlete in 1 fold
  type.measure     = "deviance",      # CV loss = multinomial deviance (smoother than misclassification)
  penalty.factor = w_dpan             # DPan weights on coefficients/ one weight per column of X
)

pdf("model_cv.glmnet_dpan-lambda_opt_dpan.pdf", width = 6, height = 5)
plot(model_cv_dpan)                  # CV deviance vs log(lambda), with lambda.min and lambda.1se marked
dev.off()

lambda_opt_dpan <- model_cv_dpan$lambda.min   # lambda with the smallest mean CV deviance
lambda_opt_dpan

# The coefficient profile plot with the different values of lambda from CV showing 
# the variable selection of DPan lasso with different values of lambda:
pdf("model_cv_dpan-coef_profile_plot.pdf", width = 8, height = 5)
plot(model_cv_dpan$glmnet.fit, xvar="lambda")
dev.off()

# Fit the DPan lasso regression with the CV optimal value of λ and to get the estimates of 
# parameters:
model_opt_dpan <- glmnet(X, Y, alpha=1,
                          family = "multinomial",
                          type.multinomial = "ungrouped",
                          lambda.min.ratio = 1e-7,
                          penalty.factor = w_dpan)
coef_list <- coef(model_cv_dpan, s = lambda_opt_dpan)   # list of 4 sparse matrices
names(coef_list)                                          # REST STAT REC3 REC22

betahat_dpan <- as.data.frame(as.matrix(cbind(coef_list[["REST"]],
                                               coef_list[["STAT"]],
                                               coef_list[["REC3"]],
                                               coef_list[["REC22"]])))
colnames(betahat_dpan) <- c("REST", "STAT", "REC3", "REC22")
head(betahat_dpan)
betahat_dpan_nointercepts <- betahat_dpan[-1,] # ignoring the intercept from the beta 
head(betahat_dpan_nointercepts)

# Now look at only those coefs that are non-zero
# keep only metabolites selected for at least one time point (drop intercept)
selected_dpan <- betahat_dpan_nointercepts[rowSums(betahat_dpan_nointercepts != 0) > 0, ]
nrow(selected_dpan)       # number of selected metabolites - there are 20 selected metabolites
selected_dpan

# Look at the non-zero coefs for each class
selected_by_class <- lapply(names(selected_dpan),
                            function(b) rownames(selected_dpan)[selected_dpan[[b]] != 0])
names(selected_by_class) <- names(selected_dpan)   # label the list REST, STAT, REC3, REC22

nonzero_coefs <- sapply(selected_by_class, length)  # how many selected per time point

# Investigate number of non-zero coefs for each of the 4 classes model
pdf("DPan_non-zero_coefs_barplot.pdf", width = 7, height = 4.5)
p <- nrow(betahat_dpan_nointercepts)                 # total number of metabolites/lipids

bar_cols <- c("grey60", "tomato", "orange", "steelblue")   # one colour per time point

bp <- barplot(nonzero_coefs,
              col    = bar_cols,
              border = NA,
              ylim   = c(0, max(nonzero_coefs) * 1.15),   # headroom for the labels
              ylab   = "Number of Non-Zero Coefficients",
              xlab   = "Time Point",
              main   = paste0("DPan lasso Multinomial Logistic Regression:\n",
                              "Non-Zero Coefficients per Class (Out of p = ", p, ")"))

text(bp, nonzero_coefs, labels = nonzero_coefs, pos = 3, cex = 0.9)   # counts above bars

dev.off()

# Comparing between time-points

# signed differences tp - ref for the top n metabolites
top_vs_dpan <- function(tp, ref, n = 8, coefs = selected_dpan) {
  d <- coefs[[tp]] - coefs[[ref]] # beta_ell - beta_ref (which is REST class)
  names(d) <- rownames(coefs)
  d <- d[d != 0] # remove zero coefs
  top <- d[order(-abs(d))][1:min(n, length(d))] # take n NON-ZERO top metabolite differences (may be fewer than n if lots of differences of zero)
  rev(top)   # horizontal barplot draws the first bar at the bottom,
  # so reverse to put the largest at the top
}

plot_top_dpan <- function(tp, ref, n = 8) {
  top <- top_vs_dpan(tp, ref, n)
  barplot(top, horiz = TRUE, las = 1, border = NA,
          col  = ifelse(top > 0, "tomato", "steelblue"),
          xlab = "Difference in Coefficients (log-odds)",
          main = paste(tp, "vs", ref), cex.names = 1.0)
  abline(v = 0, col = "grey40")
}

pdf("top_vs_rest_bars-dpan.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 11, 3, 1))   # wide left margin for names
for (tp in c("STAT", "REC3", "REC22")) plot_top_dpan(tp, "REST")
dev.off()

pdf("top_vs_stat&rec_bars-dpan.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 11, 3, 1))   # wide left margin for names
for (tp in c("REC3", "REC22")) plot_top_dpan(tp, "STAT")
plot_top_dpan("REC22", "REC3")           # REC22 - REC3, DPan
dev.off()

# NOTE for comparison table
min(model_cv_dpan$cvm) # the CV deviance
nrow(selected_dpan) # 20 selected

#######################################################################################

# Davies-Bouldin (DB) Index
# Higher DB index => metabolite/lipid j less effective at separating classes (time-points)

library(clusterSim)   # for index.DB()

# Adapted from get_DB_index in https://github.com/montnelia/DP.lasso/blob/main/R/functions.R
get_DB_index <- function(X, Y) {
  # For each metabolite k, compute the Davies-Bouldin (DB) index, treating the 4 time points
  # (REST, STAT, REC3, REC22) as clusters.
  Y_class <- as.integer(factor(Y, levels = c("REST", "STAT", "REC3", "REC22")))  # 1-4 labels & cluster labels must be integers
  DB <- numeric(ncol(X))
  for (k in 1:ncol(X)) {
    DB[k] <- index.DB(X[, k], Y_class)$DB   
  }
  names(DB) <- colnames(X)
  DB                               # DPdb weight, Fuetterer et al. (2025) eq. (22): w_j = DB_j
}

w_dpdb <- get_DB_index(X, Y)
summary(w_dpdb)                   # check: no NA / Inf

# Lasso regression (ungrouped multinomial) with DPdb weights on coefficients
model_cv_dpdb <- cv.glmnet(
  X, Y,
  family           = "multinomial",   # 4-class outcome: REST, STAT, REC3, REC22
  alpha            = 1,               # alpha = 1 -> lasso penalty
  type.multinomial = "ungrouped",     # each beta_jl penalised separately: a metabolite can be
  # selected for one time point but zero for another
  lambda.min.ratio = 1e-7,            # smallest lambda = 1e-7 * lambda_max, extends the path
  # to weaker penalties
  foldid           = foldid,          # athlete-level folds: all 4 samples (time-points) of an athlete in 1 fold
  type.measure     = "deviance",      # CV loss = multinomial deviance (smoother than misclassification)
  penalty.factor   = w_dpdb           # DPdb weights on coefficients/ one weight per column of X
)

pdf("model_cv.glmnet_dpdb-lambda_opt_dpdb.pdf", width = 6, height = 5)
plot(model_cv_dpdb)                  # CV deviance vs log(lambda), with lambda.min and lambda.1se marked
dev.off()

lambda_opt_dpdb <- model_cv_dpdb$lambda.min   # lambda with the smallest mean CV deviance
lambda_opt_dpdb
lambda_opt_dpdb == min(model_cv_dpdb$lambda)  # TRUE = lambda.min at the end of the lambda sequence
min(model_cv_dpdb$cvm)                        # CV deviance for the comparison table

# The coefficient profile plot with the different values of lambda from CV showing
# the variable selection of DPdb lasso with different values of lambda:
pdf("model_cv_dpdb-coef_profile_plot.pdf", width = 8, height = 5)
plot(model_cv_dpdb$glmnet.fit, xvar="lambda")
dev.off()

# Estimates of parameters at the CV optimal value of lambda:
coef_list_dpdb <- coef(model_cv_dpdb, s = lambda_opt_dpdb)   # list of 4 sparse matrices
names(coef_list_dpdb)                                          # REST STAT REC3 REC22

betahat_dpdb <- as.data.frame(as.matrix(cbind(coef_list_dpdb[["REST"]],
                                              coef_list_dpdb[["STAT"]],
                                              coef_list_dpdb[["REC3"]],
                                              coef_list_dpdb[["REC22"]])))
colnames(betahat_dpdb) <- c("REST", "STAT", "REC3", "REC22")
head(betahat_dpdb)
betahat_dpdb_nointercepts <- betahat_dpdb[-1,] # ignoring the intercept from the beta
head(betahat_dpdb_nointercepts)

# Now look at only those coefs that are non-zero
# keep only metabolites selected for at least one time point (drop intercept)
selected_dpdb <- betahat_dpdb_nointercepts[rowSums(betahat_dpdb_nointercepts != 0) > 0, ]
nrow(selected_dpdb)       # number of selected metabolites = 25
selected_dpdb

# Look at the non-zero coefs for each class
selected_by_class_dpdb <- lapply(names(selected_dpdb),
                                 function(b) rownames(selected_dpdb)[selected_dpdb[[b]] != 0])
names(selected_by_class_dpdb) <- names(selected_dpdb)   # label the list REST, STAT, REC3, REC22

nonzero_coefs_dpdb <- sapply(selected_by_class_dpdb, length)  # how many selected per time point

# Investigate number of non-zero coefs for each of the 4 classes model
pdf("DPdb_non-zero_coefs_barplot.pdf", width = 7, height = 4.5)
p <- nrow(betahat_dpdb_nointercepts)                 # total number of metabolites/lipids

bar_cols <- c("grey60", "tomato", "orange", "steelblue")   # one colour per time point

bp <- barplot(nonzero_coefs_dpdb,
              col    = bar_cols,
              border = NA,
              ylim   = c(0, max(nonzero_coefs_dpdb) * 1.15),   # headroom for the labels
              ylab   = "Number of Non-Zero Coefficients",
              xlab   = "Time Point",
              main   = paste0("DPdb lasso Multinomial Logistic Regression:\n",
                              "Non-Zero Coefficients per Class (Out of p = ", p, ")"))

text(bp, nonzero_coefs_dpdb, labels = nonzero_coefs_dpdb, pos = 3, cex = 0.9)   # counts above bars

dev.off()

# Comparing between time-points

# signed differences tp - ref for the top n metabolites
top_vs_dpdb <- function(tp, ref, n = 8, coefs = selected_dpdb) {
  d <- coefs[[tp]] - coefs[[ref]] # beta_ell - beta_ref (which is REST class)
  names(d) <- rownames(coefs)
  d <- d[d != 0] # remove zero coefs
  top <- d[order(-abs(d))][1:min(n, length(d))] # take n NON-ZERO top metabolite differences (may be fewer than n if lots of differences of zero)
  rev(top)   # horizontal barplot draws the first bar at the bottom,
  # so reverse to put the largest at the top
}

plot_top_dpdb <- function(tp, ref, n = 8) {
  top <- top_vs_dpdb(tp, ref, n)
  barplot(top, horiz = TRUE, las = 1, border = NA,
          col  = ifelse(top > 0, "tomato", "steelblue"),
          xlab = "Difference in Coefficients (log-odds)",
          main = paste(tp, "vs", ref), cex.names = 1.0)
  abline(v = 0, col = "grey40")
}

pdf("top_vs_rest_bars-dpdb.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 14, 3, 1))   # wide left margin for names
for (tp in c("STAT", "REC3", "REC22")) plot_top_dpdb(tp, "REST")
dev.off()

pdf("top_vs_stat&rec_bars-dpdb.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 14, 3, 1))   # wide left margin for names
for (tp in c("REC3", "REC22")) plot_top_dpdb(tp, "STAT")
plot_top_dpdb("REC22", "REC3")           # REC22 - REC3, DPdb
dev.off()

# NOTE for comparison table
min(model_cv_dpdb$cvm) # the CV deviance
nrow(selected_dpdb) # 25 selected


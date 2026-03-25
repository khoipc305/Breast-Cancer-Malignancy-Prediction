# ----- DATA LOADING  -----


setwd("/Users/khoinguyenpham/Library/CloudStorage/OneDrive-CalPolyPomona/STA 4350/Final project")
bre<- read.csv("Breast Cancer Wisconsin (Diagnostic).csv")
str(bre)

# Y = 1 if malignant - M 
# Y = 0 if benign - B
summary(bre)

n_total <- nrow(bre); n_total

# Clean dataset
bre$id <- NULL
bre$X  <- NULL   # if it's all NA
lapply(bre,anyNA)

# EDA:

# univariate summaries of some variables:

# summary statistics and histogram
# QUANTITATIVE/NUMERICAL:
summary(bre$radius_mean)
hist(bre$radius_mean, main = "radius_mean")
anyNA(bre$radius_mean) # always check for missing values

summary(bre$area_mean)
hist(bre$area_mean, main = "area_mean")

summary(bre$texture_mean)
hist(bre$texture_mean , main = "texture_mean")
anyNA(bre$texture_mean) # always check for missing values

summary(bre$compactness_se)
hist(bre$compactness_se , main = "compactness_se ")

summary(bre$concave.points_worst)
hist(bre$concave.points_worst, main = "concave.points_worst)")
anyNA(bre$concave.points_worst) # always check for missing values

summary(bre$symmetry_worst)
hist(bre$symmetry_worst, main = "symmetry_worst")
anyNA(bre$symmetry_worst) # always check for missing values

# frequency table and barplot since bre$Cancer / diagnosis is QUALITATIVE/CATEGORICAL:
bre$Cancer <- ifelse(bre$diagnosis == "M", 1, 0)
table(bre$Cancer)
prop.table(table(bre$Cancer))
barplot(table(bre$Cancer))
anyNA(bre$Cancer) # always check for missing values


# aligned boxplots by Cancer
bre$CancerRadiMean <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(radius_mean ~ CancerRadiMean, data = bre,
        xlab = "Cancer status",
        ylab = "radius_mean",
        main = "radius_mean by cancer status")

bre$CancerAreaMean <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(area_mean ~ CancerAreaMean, data = bre,
        xlab = "Cancer status",
        ylab = "area_mean",
        main = "area_mean by cancer status")

bre$CancerAreaMean <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(concave.points_worst ~ CancerAreaMean, data = bre,
        xlab = "Cancer status",
        ylab = "concave.points_worst",
        main = "concave.points_worst by cancer status")
        
bre$CancerAreaMean <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(symmetry_worst ~ CancerAreaMean, data = bre,
        xlab = "Cancer status",
        ylab = "symmetry_worst",
        main = "symmetry_worst by cancer status")        
        
bre$CancerSymSE <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(symmetry_se ~ CancerSymSE, data = bre,
        xlab = "Cancer status",
        ylab = "symmetry_se",
        main = "symmetry_se by cancer status")   
        
# simple logistic regression:
# radius_mean
CanRadm <- glm(Cancer ~ radius_mean,data = bre,family=binomial)
CanRadm
summary(CanRadm)
coefs_radm <- summary(CanRadm)$coefficients
coefs_radm
# Hypotheses:
# H0: β_radm = 0  --> radius_mean is not associated with cancer status
# HA: β_radm ≠ 0  --> radius_mean is associated with cancer status

beta_radm_hat <- coefs_radm["radius_mean", "Estimate"]
SE_beta_radm <- coefs_radm["radius_mean", "Std. Error"]

z_ts_radm <- beta_radm_hat / SE_beta_radm
z_ts_radm

p_val_radm <- 2 * pnorm(abs(z_ts_radm), lower.tail = FALSE)
p_val_radm
# Check with summary():
summary(CanRadm)

# If p < 0.05, reject H0 so radius_mean is associated with cancer status.
#There is extremely strong statistical evidence that radius mean is associated with cancer status. 
# Tumors with larger radius mean are much more likely to be malignant.
# 95% CI for beta_radm (on log-odds scale)
CI_beta_radm <- beta_radm_hat + c(-1, 1) * qnorm(0.975) * SE_beta_radm
CI_beta_radm

#A 1-unit change in radius about 5, so use ΔX = 5:
OR_CI_radm <- exp(5 * CI_beta_radm)
OR_CI_radm

#area_mean
CanArea <- glm(Cancer ~ area_mean,data = bre,family=binomial)
CanArea
summary(CanArea)

coefs_am <- summary(CanArea)$coefficients
coefs_am
# Hypotheses:
# H0: β_am = 0  --> area_mean is not associated with cancer status
# HA: β_am ≠ 0  --> area_mean is associated with cancer status

beta_am_hat <- coefs_am["area_mean", "Estimate"]
SE_am_area  <- coefs_am["area_mean", "Std. Error"]

z_ts_am <- beta_area_hat / SE_beta_area
z_ts_am

p_val_am <- 2 * pnorm(abs(z_ts_am), lower.tail = FALSE)
p_val_am

# Check with summary():
summary(CanArea)
# If p < 0.05, reject H0 so area_mean is associated with cancer status.
#There is extremely strong statistical evidence that mean cell area is associated with cancer status. 
# Tumors with larger area_mean are much more likely to be malignant.
# 95% CI for beta_area (on log-odds scale)
CI_beta_am <- beta_am_hat + c(-1, 1) * qnorm(0.975) * SE_am_area 
CI_beta_am

#A 1-unit change in area is tiny, so use ΔX = 100:
OR_CI_am <- exp(100 * CI_beta_am)
OR_CI_am

#concave.points_worst
Can_conpw <- glm(Cancer ~ concave.points_worst,data = bre,family=binomial)
Can_conpw
summary(Can_conpw)

coefs_conpw <- summary(Can_conpw)$coefficients
coefs_conpw
# Hypotheses:
# H0: β_conpw = 0  --> Maximum number of concave portions on any nucleus is not associated with cancer status
# HA: β_conpw ≠ 0  --> Maximum number of concave portions on any nucleus is associated with cancer status

beta_conpw_hat <- coefs_conpw["concave.points_worst", "Estimate"]
SE_beta_conpw  <- coefs_conpw["concave.points_worst", "Std. Error"]

z_ts_conpw <- beta_conpw_hat / SE_beta_conpw
z_ts_conpw

p_val_conpw <- 2 * pnorm(abs(z_ts_conpw), lower.tail = FALSE)
p_val_conpw

# Check with summary():
summary(Can_conpw)
# If p < 0.05, reject H0 so maximum number of concave portions on any nucleus is associated with cancer status.
#There is extremely strong statistical evidence that Maximum number of concave portions on any nucleus is associated with cancer status. 

# 95% CI for beta_conpw (on log-odds scale)
CI_beta_conpw <- beta_conpw_hat + c(-1, 1) * qnorm(0.975) * SE_beta_conpw
CI_beta_conpw

#A 1-unit change in Maximum number of concave portions on any nucleus is tiny, so use ΔX = 0.05:
OR_CI_conpw <- exp(0.05 * CI_beta_conpw)
OR_CI_conpw

#symmetry_worst
Can_symw <- glm(Cancer ~ symmetry_worst,data = bre,family=binomial)
Can_symw
summary(Can_symw)

coefs_symw <- summary(Can_symw)$coefficients
coefs_symw
# Hypotheses:
# H0: β_symw = 0  --> worst symmetry value is not associated with cancer status
# HA: β_symw ≠ 0  --> worst symmetry value is associated with cancer status

beta_symw_hat <- coefs_symw["symmetry_worst", "Estimate"]
SE_beta_symw <- coefs_symw["symmetry_worst", "Std. Error"]

z_ts_symw <- beta_symw_hat / SE_beta_symw
z_ts_symw

p_val_symw <- 2 * pnorm(abs(z_ts_symw), lower.tail = FALSE)
p_val_symw

# Check with summary():
summary(Can_symw)
# If p < 0.05, reject H0 so worst symmetry value is associated with cancer status.
#There is extremely strong statistical evidence that worst symmetry value  is associated with cancer status. 

# 95% CI for beta_symw (on log-odds scale)
CI_beta_symw <- beta_symw_hat + c(-1, 1) * qnorm(0.975) * SE_beta_symw
CI_beta_symw

#A 1-unit change in worst symmetry value is tiny, so use ΔX = 0.1:
OR_CI_symw <- exp(0.05 * CI_beta_symw)
OR_CI_symw

# multiple logistic regression using three predictors:
mlr1 <- glm(Cancer ~ area_mean+ scale(concave.points_mean),
            data = bre, family = binomial)
summary(mlr1)

mlr2 <- glm(Cancer ~ area_mean +
           scale(texture_mean) +
           scale(concave.points_mean) +
           scale(symmetry_mean) +
           scale(concave.points_worst) +
           scale(symmetry_worst),
            data = bre, family = binomial)
summary(mlr2)
# Likelihood Ratio Test (LRT) manually:

# get predicted probabilities from the smaller model:
pre1 <- predict(mlr1, type="response")
head(pre1, 10) 

# log likelihood from smaller model:
y <- bre$Cancer
l1 <- sum(log(pre1^y*(1-pre1)^(1-y))); l1
# deviance from the smaller model:
d1 <- -2*l1; d1

# do the same for the bigger model:
pre2 <- predict(mlr2, type="response")
head(pre2, 10) 
l2 <- sum(log(pre2^y*(1-pre2)^(1-y))); l2
d2 <- -2*l2; d2

# test statistic:
ts <- d1-d2; ts

# p-value:
p_val <- pchisq(ts,1,lower.tail=FALSE); p_val

make_roc <- function(y,ph,clr="red",new_plot=TRUE,dt=0.001) {

	# sequence of tau values at which to evaluate and plot (fpr(tau),sens(tau)):
	taus <- seq(0,1,dt)

	# create vectors to store the sensitivity and fpr values for each tau value:
	sens <- numeric(length(taus))
	fpr <- numeric(length(taus))

	# calculate the sensitivity and fpr values:
	for (i in seq_along(taus)) {
		sens[i] <- mean(ph[y==1] > taus[i])
		fpr[i] <- mean(ph[y==0] > taus[i])
	}

	# if the user wants a new plotting window, make one:
	if (new_plot) {
	  plot(NA,NA,type="n",xlim=c(0,1),ylim=c(0,1),
	       xlab="False Positive Rate",ylab="Sensitivity")
	  abline(h=c(0,1),v=c(0,1),a=0,b=1)
	}

	# draw the ROC curve:
	lines(fpr,sens,col=clr,lwd=3)

}

make_roc(bre$Cancer, pre2, clr = "orange", new_plot=TRUE)

n_total
set.seed(4350)
niter <- 1000
for (i in 1:niter) {

  # training data set:
  train <- sample(n_total,n_total*0.7)

  # test data set:
  test <- seq_len(n_total)[-train]
 fit_train<- glm(Cancer ~  area_mean+ scale(concave.points_mean) +  scale(symmetry_mean) + scale(concave.points_worst) + scale(symmetry_worst),data=bre[train, ], family = binomial)
   # predict on the training data:
  pre_resp_train <- predict(fit_train,type="response")
  
  # predict on the test data:
  pre_resp_test <- predict(fit_train,type="response",newdata=bre[test, ])

  # add the training and test ROC curves (with transparency) to the current plot
  make_roc(bre$Cancer[train],pre_resp_train,clr=rgb(1,0,0,0.02),new_plot=FALSE)
  make_roc(bre$Cancer[test],pre_resp_test ,clr=rgb(0,0,1,0.02),new_plot=FALSE)

}
pre1 <- predict(mlr1, type="response")
pre2 <- predict(mlr2, type="response")
make_roc(bre$Cancer, pre1, clr = "red", new_plot=TRUE)
make_roc(bre$Cancer, pre2, clr = "blue", new_plot=FALSE)

get_roc_points <- function(y, ph, dt = 0.001) {
  # sequence of tau values:
  taus <- seq(0, 1, dt)

  sens <- numeric(length(taus))
  fpr  <- numeric(length(taus))

  for (i in seq_along(taus)) {
    sens[i] <- mean(ph[y == 1] > taus[i])
    fpr[i]  <- mean(ph[y == 0] > taus[i])
  }

  # return as a list
  list(fpr = fpr, sens = sens)
}

auc_from_roc <- function(fpr, sens) {
  # sort by FPR (just to be safe)
  ord  <- order(fpr)
  fpr  <- fpr[ord]
  sens <- sens[ord]

  # trapezoidal rule: sum over intervals
  dx   <- diff(fpr)
  avg_y <- (head(sens, -1) + tail(sens, -1)) / 2

  sum(dx * avg_y)
}
# ROC points for model 1
roc1 <- get_roc_points(bre$Cancer, pre1)
auc_mlr1 <- auc_from_roc(roc1$fpr, roc1$sens)

# ROC points for model 2
roc2 <- get_roc_points(bre$Cancer, pre2)
auc_mlr2 <- auc_from_roc(roc2$fpr, roc2$sens)

auc_mlr1
auc_mlr2
# after you compute pi_hat_cv in LOOCV:
roc_cv  <- get_roc_points(bre$Cancer, pi_hat_cv)
auc_cv  <- auc_from_roc(roc_cv$fpr, roc_cv$sens)
auc_cv

auc_mlr1 <- auc(bre$Cancer, pre1)
auc_mlr2 <- auc(bre$Cancer, pre2)

auc_mlr1
auc_mlr2

flo<- Cancer ~  area_mean+ scale(concave.points_mean) +  scale(symmetry_mean) + scale(concave.points_worst) + scale(symmetry_worst)
pi_hat_cv<-numeric(n_total)
system.time(
  for (i in 1:n_total) {

    # fit model excluding observation i:
    fit_cv <- glm(final_formula, family = binomial,
                  data = bre, subset = -i)

    # predict on observation i:
    pi_hat_cv[i] <- predict(fit_cv,
                            newdata = bre[i, , drop = FALSE],
                            type   = "response")
  }
)
# classify with tau = 0.5
tau <- 0.5
y_hat_cv <- as.numeric(pi_hat_cv > tau)

# LOOCV accuracy:
acc_cv <- mean(y_hat_cv == bre$Cancer)
acc_cv

# LOOCV AUC:
auc_cv <- auc(bre$Cancer, pi_hat_cv)
auc_cv
# You can say:
# "LOOCV accuracy was ..., and LOOCV AUC was ..."


# ===================================================================
#     NON-CV (APPARENT) ACCURACY & AUC FOR COMPARISON (mlr2)
# ===================================================================

pi_full <- predict(mlr2, type = "response")
y_hat_full <- as.numeric(pi_full > tau)

acc_full <- mean(y_hat_full == bre$Cancer)
acc_full

auc_full <- auc(bre$Cancer, pi_full)
auc_full
# As in the heart lab, acc_full and auc_full should be slightly
# higher than acc_cv and auc_cv (optimistic, no cross-validation).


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
# since radius_mean, texture_se and area_worst are QUANTITATIVE/NUMERICAL:
summary(bre$radius_mean)
hist(bre$radius_mean, main = "radius_mean")
anyNA(bre$radius_mean) # always check for missing values

summary(bre$texture_se)
hist(bre$texture_se, main = "texture_se")
anyNA(bre$texture_se) # always check for missing values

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
bre$CancerRadMean <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(radius_mean ~ CancerRadMean, data = bre,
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
        
bre$CancerCompactSe <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(compactness_se ~ CancerCompactSe, data = bre,
        xlab = "Cancer status",
        ylab = "compactness_se",
        main = "compactness_se by cancer status")
bre$CancerAreaMean <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(symmetry_worst ~ CancerAreaMean, data = bre,
        xlab = "Cancer status",
        ylab = "symmetry_worst",
        main = "symmetry_worst by cancer status")        
      
 bre$CancerSymSe <- factor(bre$Cancer, levels = c(0,1),
                      labels = c("Benign (0)", "Malignant (1)"))
boxplot(symmetry_se ~ CancerSymSe, data = bre,
        xlab = "Cancer status",
        ylab = "symmetry_se",
        main = "symmetry_se by cancer status")        
        
## ----- helper function (use once for all models) -----
logistic <- function(x) exp(x) / (1 + exp(x))


## =========================
## 1) radius_mean as predictor
## =========================
# Y = Cancer (1 = malignant, 0 = benign)
# X = radius_mean
CanRadm <- glm(Cancer ~ radius_mean, data = bre, family = binomial)
summary(CanRadm)

# intercept interpretation:
beta0_r <- coef(CanRadm)["(Intercept)"]
logistic(beta0_r)
# The predicted probability of malignancy for a tumor with radius_mean = 0
# is logistic(beta0_r). This radius value is not realistic, so the intercept
# is not scientifically meaningful.

# slope interpretation:
beta1_r <- coef(CanRadm)["radius_mean"]
deltaX_r <- 5  # look at a 5-unit increase in mean radius

beta1_r * deltaX_r           # change in log-odds for +5 units
exp(beta1_r * deltaX_r)      # odds ratio for +5 units

# Interpretation:
# When radius_mean is higher by 5 units, the odds of malignancy are
# multiplied by exp(5 * beta1_r) ≈ exp(5 * 1.03) ≈ 170–430.
# So a tumor with radius_mean larger by 5 units has *much* higher odds
# of being malignant, holding everything else the same (in this simple model).


## =========================
## 2) area_mean as predictor
## =========================
# Y = Cancer (1 = malignant, 0 = benign)
# X = area_mean
CanArea <- glm(Cancer ~ area_mean, data = bre, family = binomial)
summary(CanArea)

# intercept interpretation:
beta0_a <- coef(CanArea)["(Intercept)"]
logistic(beta0_a)
# Probability at area_mean = 0; again, 0 area is not realistic, so the
# intercept itself is not meaningful.

# slope interpretation:
beta1_a  <- coef(CanArea)["area_mean"]
deltaX_a <- 100   # look at a 100-unit increase in mean area

beta1_a * deltaX_a          # change in log-odds for +100 units
exp(beta1_a * deltaX_a)     # odds ratio for +100 units

# Interpretation:
# When area_mean is higher by 100 units, the odds of malignancy are
# multiplied by exp(100 * beta1_a) ≈ 2.6–4.0.
# So increasing mean cell area by 100 μm² (units in dataset) roughly
# doubles to quadruples the odds of a malignant tumor.


## ==========================================
## 3) concave.points_worst as predictor
## ==========================================
# Y = Cancer (1 = malignant, 0 = benign)
# X = concave.points_worst
Can_conpw <- glm(Cancer ~ concave.points_worst, data = bre, family = binomial)
summary(Can_conpw)

# intercept interpretation:
beta0_cpw <- coef(Can_conpw)["(Intercept)"]
logistic(beta0_cpw)
# Probability at concave.points_worst = 0: this corresponds to a lesion
# with no concave regions on the border. That’s possible, so this intercept
# is interpretable: it gives the baseline malignancy risk when there are
# essentially no concave points.

# slope interpretation:
beta1_cpw  <- coef(Can_conpw)["concave.points_worst"]
deltaX_cpw <- 0.05  # a small increase in concave.points_worst

beta1_cpw * deltaX_cpw         # change in log-odds for +0.05
exp(beta1_cpw * deltaX_cpw)    # odds ratio for +0.05

# Interpretation:
# When concave.points_worst increases by 0.05, the odds of malignancy are
# multiplied by exp(0.05 * beta1_cpw) ≈ 13–38.
# So even a modest increase in the maximum number of concave regions on the
# cell borders is associated with a very large increase in the odds that
# the tumor is malignant.


## ==================================
## 4) symmetry_worst as predictor
## ==================================
# Y = Cancer (1 = malignant, 0 = benign)
# X = symmetry_worst
Can_symw <- glm(Cancer ~ symmetry_worst, data = bre, family = binomial)
summary(Can_symw)

# intercept interpretation:
beta0_sw <- coef(Can_symw)["(Intercept)"]
logistic(beta0_sw)
# This is the predicted probability of malignancy when symmetry_worst = 0,
# which is below the observed range, so again the intercept is not very
# meaningful on its own.

# slope interpretation:
beta1_sw  <- coef(Can_symw)["symmetry_worst"]
deltaX_sw <- 0.05   # look at a 0.05 increase in symmetry_worst

beta1_sw * deltaX_sw        # change in log-odds for +0.05
exp(beta1_sw * deltaX_sw)   # odds ratio for +0.05

# Interpretation:
# When symmetry_worst is higher by 0.05, the odds of malignancy are
# multiplied by exp(0.05 * beta1_sw) ≈ 2.0–3.0.
# So less symmetric (more irregular) cell nuclei are associated with
# substantially higher odds that the tumor is malignant.
exp(beta_symw_hat*0.1)
exp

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
pre_larger<- predict(mlr2, type = "response")
make_roc(bre$Cancer, pre_larger, clr = "orange", new_plot=TRUE)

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

make_roc(bre$Cancer, pre1, new_plot=TRUE)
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


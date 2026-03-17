#===========================================================
# Year 0 T-learner RSF model
# Variable importance + AUC + Calibration + DCA
# PN vs RN in RCC
#===========================================================

rm(list = ls())

library(dplyr)
library(survival)
library(randomForestSRC)
library(caret)
library(ggplot2)
library(timeROC)
library(rmda)
library(scales)

seedvalue <- 16

set.seed(seedvalue)

#===========================================================
# 1. Read data
#===========================================================

setwd("D:\\HenanWorks\\G1wendi\\S5test")

internal_train <- readRDS("internal_train.rds")
internal_test  <- readRDS("internal_test.rds")
external_test  <- readRDS("external_test.rds")

fit_pn <- readRDS("rsf_pn_year0.rds")
fit_rn <- readRDS("rsf_rn_year0.rds")


test_pn <- internal_test %>% filter(Treatment == "PN")
test_rn <- internal_test %>% filter(Treatment == "RN")

#===========================================================
# 10. Predict 5-year survival / death risk
#===========================================================

timepoint <- 3

pred_pn <- predict(fit_pn, newdata = test_pn)
pred_rn <- predict(fit_rn, newdata = test_rn)

col_pn <- which.min(abs(pred_pn$time.interest - timepoint))
col_rn <- which.min(abs(pred_rn$time.interest - timepoint))

test_pn$pred_surv_3y <- pred_pn$survival[, col_pn]
test_rn$pred_surv_3y <- pred_rn$survival[, col_rn]

test_pn$pred_risk_3y <- 1 - test_pn$pred_surv_3y
test_rn$pred_risk_3y <- 1 - test_rn$pred_surv_3y

cat("\nPrediction summary: PN model\n")
print(summary(test_pn$pred_risk_3y))

cat("\nPrediction summary: RN model\n")
print(summary(test_rn$pred_risk_3y))

#===========================================================
# Calibration curve at 5 years 
#===========================================================

get_calibration_df <- function(data, pred_col, time_col = "OSTime", event_col = "OS",
                               timepoint = 3, groups = 3){
  
  d <- data[, c(pred_col, time_col, event_col)]
  d <- d[complete.cases(d), ]
  colnames(d) <- c("pred", "time", "event")
  
  # avoid duplicated break problems
  probs <- seq(0, 1, length.out = groups + 1)
  cuts <- quantile(d$pred, probs = probs, na.rm = TRUE)
  
  # if too many duplicated quantiles, use unique cuts
  cuts <- unique(cuts)
  
  if(length(cuts) < 3){
    d$group <- 1
  } else {
    d$group <- cut(d$pred, breaks = cuts, include.lowest = TRUE, labels = FALSE)
  }
  
  cal_list <- lapply(sort(unique(d$group)), function(g){
    sub <- d[d$group == g, ]
    fit <- survfit(Surv(time, event) ~ 1, data = sub)
    
    s <- summary(fit, times = timepoint, extend = TRUE)
    obs_surv <- s$surv[1]
    if(is.null(obs_surv) || length(obs_surv) == 0 || is.na(obs_surv)){
      obs_surv <- NA
    }
    
    data.frame(
      group = g,
      n = nrow(sub),
      pred_mean = mean(sub$pred, na.rm = TRUE),
      obs_risk = 1 - obs_surv
    )
  })
  
  do.call(rbind, cal_list)
}

cal_pn <- get_calibration_df(
  data = test_pn,
  pred_col = "pred_risk_3y",
  time_col = "OSTime",
  event_col = "OS",
  timepoint = timepoint,
  groups = 3
)

cal_rn <- get_calibration_df(
  data = test_rn,
  pred_col = "pred_risk_3y",
  time_col = "OSTime",
  event_col = "OS",
  timepoint = timepoint,
  groups = 3
)

p_cal_pn <- ggplot(cal_pn, aes(x = pred_mean, y = obs_risk)) +
  geom_point(size = 3, color = "#1B9E77") +
  geom_line(color = "#1B9E77") +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "gray50") +
  coord_cartesian(xlim = c(0, 0.1), ylim = c(0, 0.1)) +
  theme_bw(base_size = 14) +
  labs(
    title = paste0("Calibration of PN model at ", timepoint, " years"),
    x = paste0("Mean predicted ", timepoint, "-year death risk"),
    y = paste0("Observed ", timepoint, "-year death risk")
  )

p_cal_rn <- ggplot(cal_rn, aes(x = pred_mean, y = obs_risk)) +
  geom_point(size = 3, color = "#D95F02") +
  geom_line(color = "#D95F02") +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "gray50") +
  coord_cartesian(xlim = c(0, 0.4), ylim = c(0, 0.4)) +
  theme_bw(base_size = 14) +
  labs(
    title = paste0("Calibration of RN model at ", timepoint, " years"),
    x = paste0("Mean predicted ", timepoint, "-year death risk"),
    y = paste0("Observed ", timepoint, "-year death risk")
  )

print(p_cal_pn)
print(p_cal_rn)

getwd()

print(cal_pn)
print(cal_rn)

setwd("D:\\HenanWorks\\G1wendi\\S4train")

pdf(file = '2pn_cali.pdf', height = 5, width = 5)
print(p_cal_pn)
dev.off()


pdf(file = '2rn_cali.pdf', height = 5, width = 5)
print(p_cal_rn)
dev.off()

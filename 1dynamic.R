#===========================================================
# Baseline T-learner survival model for individualized benefit
# PN vs RN in RCC
# Outcome: Overall survival
# Model: Random Survival Forest (survival machine learning)
#===========================================================

rm(list = ls())


library(dplyr)
library(survival)
library(randomForestSRC)
library(caret)
library(ggplot2)
library(survminer)
library(timeROC)
library(survcomp)
library(tidyr)
library(ggsci)
library(flextable)
library(officer)
library(flextable)
library(compareGroups)

#===========================================================
# 1. Read data
#===========================================================



seedvalue <- 16
  
setwd("D:\\HenanWorks\\G1wendi\\S1data")
seer <- read.csv("DataAna.csv", header = TRUE, row.names = 1, check.names = FALSE)

setwd("D:\\HenanWorks\\G1wendi\\S5test")
henan <- read.csv("henan.csv", header = TRUE, row.names = 1, check.names = FALSE)

cat("SEER N =", nrow(seer), "\n")
cat("Henan N =", nrow(henan), "\n")

# 共同列，按 SEER 顺序保留
commonnames <- names(seer)[names(seer) %in% names(henan)]

seer  <- seer[, commonnames, drop = FALSE]
henan <- henan[, commonnames, drop = FALSE]

stopifnot(identical(names(seer), names(henan)))

seer$dataset  <- "SEER"
henan$dataset <- "HN"

#===========================================================
# 1. Unified preprocessing
#===========================================================
preprocess_data <- function(dat){
  
  # PN/RN only
  dat <- dat %>%
    filter(Surg %in% c("PN", "RN"))
  
  vars_keep <- c(
    "Age", "Sex", "MS", "Laterality", "Histype", "Grade",
    "Size", "Tstage", "Nstage", "Mstage", "Stage",
    "TimeDelay", "Chemotherapy", "Radiotherapy",
    "OSTime", "OS", "Surg", "dataset"
  )
  
  vars_keep <- intersect(vars_keep, colnames(dat))
  dat <- dat[, vars_keep, drop = FALSE]
  
  dat <- na.omit(dat)
  
  dat <- dat %>%
    mutate(
      Age         = as.numeric(Age),
      Size        = as.numeric(Size),
      TimeDelay   = as.numeric(TimeDelay),
      OSTime      = as.numeric(OSTime),
      OS          = as.numeric(OS),
      
      Sex         = as.character(Sex),
      MS          = as.character(MS),
      Laterality  = as.character(Laterality),
      Histype     = as.character(Histype),
      Grade       = as.character(Grade),
      Tstage      = as.character(Tstage),
      Nstage      = as.character(Nstage),
      Mstage      = as.character(Mstage),
      Stage       = as.character(Stage),
      Chemotherapy= as.character(Chemotherapy),
      Radiotherapy= as.character(Radiotherapy),
      Surg        = as.character(Surg),
      dataset     = as.character(dataset)
    )
  
  dat$Treatment <- dat$Surg
  return(dat)
}

seer  <- preprocess_data(seer)
henan <- preprocess_data(henan)

cat("After preprocessing:\n")
cat("SEER N =", nrow(seer), "\n")
cat("Henan N =", nrow(henan), "\n")
print(table(seer$Surg))
print(table(henan$Surg))

#===========================================================
# 2. Trim continuous vars based on SEER only
#===========================================================
get_trim_limits <- function(x, lower = 0.01, upper = 0.99){
  quantile(x, probs = c(lower, upper), na.rm = TRUE)
}

apply_trim_limits <- function(x, q){
  x[x < q[1]] <- q[1]
  x[x > q[2]] <- q[2]
  x
}

age_q  <- get_trim_limits(seer$Age,  0.01, 0.99)
size_q <- get_trim_limits(seer$Size, 0.01, 0.99)

seer$Age   <- apply_trim_limits(seer$Age, age_q)
seer$Size  <- apply_trim_limits(seer$Size, size_q)

henan$Age  <- apply_trim_limits(henan$Age, age_q)
henan$Size <- apply_trim_limits(henan$Size, size_q)


#===========================================================
# 3. Harmonize factor levels
#===========================================================
factor_vars <- c(
  "Sex", "MS", "Laterality", "Histype", "Grade",
  "Tstage", "Nstage", "Mstage", "Stage",
  "Chemotherapy", "Radiotherapy", "Surg", "Treatment"
)

for(v in factor_vars){
  lv <- union(unique(seer[[v]]), unique(henan[[v]]))
  seer[[v]]  <- factor(seer[[v]], levels = lv)
  henan[[v]] <- factor(henan[[v]], levels = lv)
}

# ordered factors
seer$Grade  <- factor(seer$Grade, levels = sort(unique(as.character(seer$Grade))), ordered = TRUE)
seer$Tstage <- factor(seer$Tstage, levels = sort(unique(as.character(seer$Tstage))), ordered = TRUE)

henan$Grade  <- factor(henan$Grade, levels = levels(seer$Grade), ordered = TRUE)
henan$Tstage <- factor(henan$Tstage, levels = levels(seer$Tstage), ordered = TRUE)

# Surgery order
seer$Surg      <- factor(seer$Surg, levels = c("RN", "PN"))
seer$Treatment <- factor(seer$Treatment, levels = c("RN", "PN"))
henan$Surg      <- factor(henan$Surg, levels = c("RN", "PN"))
henan$Treatment <- factor(henan$Treatment, levels = c("RN", "PN"))


#===========================================================
# 4. RSF formula
#===========================================================
xvars <- c(
  "Age", "Sex", "MS", "Laterality", "Histype",
  "Grade", "Size", "Tstage", "Nstage", "Mstage",
  "Stage", "TimeDelay", "Chemotherapy", "Radiotherapy"
)

rsf_formula <- as.formula(
  paste0("Surv(OSTime, OS) ~ ", paste(xvars, collapse = " + "))
)

print(rsf_formula)


#===========================================================
# 5. Evaluation function
#===========================================================
evaluate_dataset <- function(test, fit_pn, fit_rn, auc_times){
  
  pred_pn <- predict(fit_pn, newdata = test)
  pred_rn <- predict(fit_rn, newdata = test)
  
  test$riskscore_pn <- as.numeric(pred_pn$predicted)
  test$riskscore_rn <- as.numeric(pred_rn$predicted)
  
  test$factual_risk <- ifelse(
    test$Treatment == "PN",
    test$riskscore_pn,
    test$riskscore_rn
  )
  
  cindex <- concordance.index(
    x = test$factual_risk,
    surv.time = test$OSTime,
    surv.event = test$OS
  )$c.index
  
  valid_times <- auc_times[auc_times < max(test$OSTime, na.rm = TRUE)]
  
  if(length(valid_times) == 0){
    mean_auc <- NA
  } else {
    roc <- timeROC::timeROC(
      T = test$OSTime,
      delta = test$OS,
      marker = test$factual_risk,
      cause = 1,
      times = valid_times,
      weighting = "marginal"
    )
    mean_auc <- mean(roc$AUC, na.rm = TRUE)
  }
  
  list(
    data = test,
    cindex = cindex,
    mean_auc = mean_auc
  )
}


#===========================================================
# 6. Landmark model
#===========================================================

run_landmark_model <- function(seer_data, ext_data, landmark_time, auc_times){
  
  cat("\n==============================\n")
  cat("Landmark:", landmark_time, "years\n")
  cat("==============================\n")
  
  #----------------------------------------
  # 1 Landmark filtering
  #----------------------------------------
  seer_lm <- seer_data %>%
    filter(OSTime > landmark_time)
  
  ext_lm <- ext_data %>%
    filter(OSTime > landmark_time)
  
  seer_lm$OSTime <- seer_lm$OSTime - landmark_time
  ext_lm$OSTime  <- ext_lm$OSTime - landmark_time
  
  cat("SEER patients:", nrow(seer_lm), "\n")
  cat("Henan patients:", nrow(ext_lm), "\n")
  
  #----------------------------------------
  # 2 SEER train/test split only
  #----------------------------------------
  set.seed(seedvalue)
  train_id <- caret::createDataPartition(seer_lm$OS, p = 0.8, list = FALSE)
  
  train <- seer_lm[train_id, ]
  test_internal <- seer_lm[-train_id, ]
  
  train_plot <- train
  train_plot$dataset <- "0train"
  
  internal_plot <- test_internal
  internal_plot$dataset <- "1internal_test"
  
  external_plot <- ext_lm
  external_plot$dataset <- "2external_test"
  
  data_plot <- rbind(train_plot, internal_plot, external_plot)
  
  base_tab <- NULL
  
  if (landmark_time == 0) {
    
    cg <- compareGroups(dataset ~ ., data = data_plot)
    
    base_tab <- createTable(cg)
    
    print(base_tab)
    
    export2word(base_tab, file = "ALL.docx")
    
  }
  
  #----------------------------------------
  # 3 T-learner split in SEER-train
  #----------------------------------------
  train_pn <- train %>% filter(Treatment == "PN")
  train_rn <- train %>% filter(Treatment == "RN")
  
  cat("Train PN:", nrow(train_pn), " Events:", sum(train_pn$OS == 1), "\n")
  cat("Train RN:", nrow(train_rn), " Events:", sum(train_rn$OS == 1), "\n")
  
  #----------------------------------------
  # 4 Fit RSF on SEER-train only
  #----------------------------------------
 
  
  fit_pn <- randomForestSRC::rfsrc(
    formula = rsf_formula,
    data = train_pn,
    ntree = 500,
    nodesize = 10,
    splitrule = "logrank",
    importance = FALSE
  )
  
  fit_rn <- randomForestSRC::rfsrc(
    formula = rsf_formula,
    data = train_rn,
    ntree = 500,
    nodesize = 10,
    splitrule = "logrank",
    importance = FALSE
  )
  
  
  #----------------------------------------
  # 5 Internal validation: SEER test
  #----------------------------------------
  eval_internal <- evaluate_dataset(
    test = test_internal,
    fit_pn = fit_pn,
    fit_rn = fit_rn,
    auc_times = auc_times
  )
  
  #----------------------------------------
  # 6 External validation: Henan
  #----------------------------------------
  eval_external <- evaluate_dataset(
    test = ext_lm,
    fit_pn = fit_pn,
    fit_rn = fit_rn,
    auc_times = auc_times
  )
  
  cat("Internal C-index:", round(eval_internal$cindex, 3), "\n")
  cat("Internal Mean AUC:", round(eval_internal$mean_auc, 3), "\n")
  cat("External C-index:", round(eval_external$cindex, 3), "\n")
  cat("External Mean AUC:", round(eval_external$mean_auc, 3), "\n")
  
  return(list(
    summary = data.frame(
      Landmark = landmark_time,
      InternalPatients = nrow(test_internal),
      ExternalPatients = nrow(ext_lm),
      InternalCindex = eval_internal$cindex,
      InternalMeanAUC = eval_internal$mean_auc,
      ExternalCindex = eval_external$cindex,
      ExternalMeanAUC = eval_external$mean_auc
    ),
    
    base_tab = base_tab,
    
    fit_pn = fit_pn,
    fit_rn = fit_rn,
    
    train_data = train,
    internal_data = eval_internal$data,
    external_data = eval_external$data
  ))
}

#===========================================================
# 7. Run
#===========================================================

res_year0 <- run_landmark_model(seer, henan, landmark_time = 0, auc_times = c(1,2,3,4,5))
res_year1 <- run_landmark_model(seer, henan, landmark_time = 1, auc_times = c(1,2,3,4))
res_year2 <- run_landmark_model(seer, henan, landmark_time = 2, auc_times = c(1,2,3))
res_year3 <- run_landmark_model(seer, henan, landmark_time = 3, auc_times = c(1,2))
res_year4 <- run_landmark_model(seer, henan, landmark_time = 4, auc_times = c(1))
res_year5 <- run_landmark_model(seer, henan, landmark_time = 5, auc_times = c(1))

fit_pn_year0 <- res_year0$fit_pn
fit_rn_year0 <- res_year0$fit_rn

saveRDS(fit_pn_year0, file = "rsf_pn_year0.rds")
saveRDS(fit_rn_year0, file = "rsf_rn_year0.rds")

internal_train <- res_year0$train_data
internal_test <- res_year0$internal_data
external_test <- res_year0$external_data

saveRDS(internal_train, file = "internal_train.rds")
saveRDS(internal_test, file = "internal_test.rds")
saveRDS(external_test, file = "external_test.rds")


res_df <- rbind(
  res_year0$summary,
  res_year1$summary,
  res_year2$summary,
  res_year3$summary,
  res_year4$summary,
  res_year5$summary
)

print(res_df)


plot_df <- res_df %>%
  select(Landmark, InternalCindex, InternalMeanAUC, ExternalCindex, ExternalMeanAUC) %>%
  pivot_longer(
    cols = -Landmark,
    names_to = "Type",
    values_to = "Value"
  ) %>%
  mutate(
    Validation = ifelse(grepl("^Internal", Type), "Internal", "External"),
    Metric = ifelse(grepl("Cindex", Type), "C-index", "Mean AUC")
  )

print(plot_df)

#-----------------------------------------
# 1. 整理数据
#-----------------------------------------

plot_df_internal <- plot_df %>%
  filter(Validation == "Internal") %>%
  mutate(
    Metric = factor(Metric, levels = c("C-index", "Mean AUC")),
    Landmark = factor(Landmark, levels = c(0, 1, 2, 3, 4, 5))
  )

plot_df_external <- plot_df %>%
  filter(Validation == "External", Landmark != 5) %>%
  mutate(
    Metric = factor(Metric, levels = c("C-index", "Mean AUC")),
    Landmark = factor(Landmark, levels = c(0, 1, 2, 3, 4))
  )

#-----------------------------------------
# 2. Internal plot
#-----------------------------------------

setwd("D:\\HenanWorks\\G1wendi\\S4train")

p_internal <- ggplot(
  plot_df_internal,
  aes(x = Landmark, y = Value, fill = Metric)
) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = sprintf("%.3f", Value)),
    position = position_dodge(width = 0.72),
    vjust = -0.55,
    size = 4.2,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "C-index" = "#018790",
      "Mean AUC" = "#F77754"
    )) +
  scale_y_continuous(
    limits = c(0, 0.9),
    breaks = seq(0, 0.9, 0.1),
    expand = c(0, 0)
  ) +
  labs(
    title = "Internal validation",
    x = "Landmark year",
    y = "Model performance",
    fill = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.6),
    legend.position = "top",
    legend.text = element_text(size = 13),
    plot.margin = margin(10, 15, 10, 10)
  )

p_internal

pdf(file = '1internal_AUC.pdf', height = 6, width = 8)
print(p_internal)
dev.off()

#-----------------------------------------
# 3. External plot
#-----------------------------------------
p_external <- ggplot(
  plot_df_external,
  aes(x = Landmark, y = Value, fill = Metric)
) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = sprintf("%.3f", Value)),
    position = position_dodge(width = 0.72),
    vjust = -0.55,
    size = 4.2,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "C-index" = "#018790",
      "Mean AUC" = "#F77754"
    )) +
  scale_y_continuous(
    limits = c(0, 0.9),
    breaks = seq(0, 0.9, 0.1),
    expand = c(0, 0)
  ) +
  labs(
    title = "External validation",
    x = "Landmark year",
    y = "Model performance",
    fill = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.6),
    legend.position = "top",
    legend.text = element_text(size = 13),
    plot.margin = margin(10, 15, 10, 10)
  )

p_external


pdf(file = '1external_AUC.pdf', height = 6, width = 8)
print(p_external)
dev.off()


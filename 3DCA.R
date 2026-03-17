#=======================================================
# 清空环境并加载包
#=======================================================
rm(list = ls())

library(ggplot2)
library(survival)
library(dplyr)
library(tidyr)

#=======================================================
# 读取数据和模型
#=======================================================
setwd("D:/HenanWorks/G1wendi/S5test")

internal_train <- readRDS("internal_train.rds")
external_test  <- readRDS("internal_test.rds")

fit_pn <- readRDS("rsf_pn_year0.rds")
fit_rn <- readRDS("rsf_rn_year0.rds")

#=======================================================
# 设置时间点
#=======================================================
timevalue <- 3

#=======================================================
# RN模型预测：提取timevalue时点的生存概率
#=======================================================
pred_rn <- predict(
  fit_rn,
  newdata = external_test,
  times = timevalue
)

surv_rn_mat <- pred_rn$survival
target_col_rn <- which(abs(pred_rn$time.interest - timevalue) < 1e-6)

if (length(target_col_rn) == 0) {
  stop("RN模型预测结果中没有找到 timevalue 对应的时间点，请检查 pred_rn$time.interest")
}

surv_rn <- surv_rn_mat[, target_col_rn]
external_test$surv_rn <- surv_rn

#=======================================================
# PN模型预测：提取timevalue时点的生存概率
#=======================================================
pred_pn <- predict(
  fit_pn,
  newdata = external_test,
  times = timevalue
)

surv_pn_mat <- pred_pn$survival
target_col_pn <- which(abs(pred_pn$time.interest - timevalue) < 1e-6)

if (length(target_col_pn) == 0) {
  stop("PN模型预测结果中没有找到 timevalue 对应的时间点，请检查 pred_pn$time.interest")
}

surv_pn <- surv_pn_mat[, target_col_pn]
external_test$surv_pn <- surv_pn

#=======================================================
# 仅保留后续分析所需变量
#=======================================================
external_test <- external_test %>%
  dplyr::select(Surg, Stage, Age, surv_rn, surv_pn, OS, OSTime)

#=======================================================
# 载入DCA函数
#=======================================================
setwd("D:/HenanWorks/G1wendi/S4train")
source("stdca.R")

#=======================================================
# 分别构建单因素Cox模型
#=======================================================
cox_fit1 <- coxph(Surv(OSTime, OS) ~ Surg,    data = external_test, x = TRUE)
cox_fit4 <- coxph(Surv(OSTime, OS) ~ Age,     data = external_test, x = TRUE)
cox_fit5 <- coxph(Surv(OSTime, OS) ~ Stage,   data = external_test, x = TRUE)
cox_fit6 <- coxph(Surv(OSTime, OS) ~ surv_rn, data = external_test, x = TRUE)
cox_fit7 <- coxph(Surv(OSTime, OS) ~ surv_pn, data = external_test, x = TRUE)

#=======================================================
# 定义函数：提取指定时间点的个体事件发生概率
# event probability = 1 - survival probability
#=======================================================
get_event_prob <- function(fit, newdata, timepoint) {
  s <- summary(
    survfit(fit, newdata = newdata),
    times = timepoint
  )
  
  surv_prob <- as.vector(s$surv)
  
  if (length(surv_prob) != nrow(newdata)) {
    stop(
      paste0(
        "提取到的生存概率个数(", length(surv_prob),
        ")与数据行数(", nrow(newdata), ")不一致。"
      )
    )
  }
  
  return(1 - surv_prob)
}

#=======================================================
# 计算各模型在timevalue时点的事件发生概率
#=======================================================
external_test$Surg_value  <- get_event_prob(cox_fit1, external_test, timevalue)
external_test$Age_value   <- get_event_prob(cox_fit4, external_test, timevalue)
external_test$Stage_value <- get_event_prob(cox_fit5, external_test, timevalue)
external_test$RN_value    <- get_event_prob(cox_fit6, external_test, timevalue)
external_test$PN_value    <- get_event_prob(cox_fit7, external_test, timevalue)

#=======================================================
# 运行DCA并保存结果
#=======================================================
dca_res <- stdca(
  data = external_test,
  outcome = "OS",
  ttoutcome = "OSTime",
  timepoint = timevalue,
  predictors = c("Surg_value", "Age_value", "Stage_value", "RN_value", "PN_value"),
  smooth = TRUE
)

#=======================================================
# 自动提取 stdca 结果为 ggplot 可用数据框
#=======================================================
extract_stdca_df <- function(dca_obj) {
  
  #------------------------------------------
  # 情况1：直接返回 data.frame
  #------------------------------------------
  if (is.data.frame(dca_obj)) {
    df0 <- dca_obj
  } else {
    possible_names <- c(
      "net.benefit",
      "net_benefit",
      "derived.data",
      "derived_data",
      "dca",
      "results",
      "stdca"
    )
    
    hit_name <- possible_names[possible_names %in% names(dca_obj)][1]
    
    if (is.na(hit_name)) {
      stop("无法自动识别 stdca() 返回结构，请先运行 str(dca_res) 查看。")
    }
    
    df0 <- dca_obj[[hit_name]]
  }
  
  if (!is.data.frame(df0)) {
    stop("提取出的 stdca 结果不是 data.frame，请运行 str(dca_res) 查看结构。")
  }
  
  #------------------------------------------
  # 自动识别 threshold 列
  #------------------------------------------
  threshold_candidates <- c(
    "threshold", "thresholds", "pt", "prob.threshold", "risk.threshold", "x"
  )
  
  threshold_col <- threshold_candidates[threshold_candidates %in% colnames(df0)][1]
  
  if (is.na(threshold_col)) {
    numeric_cols <- names(df0)[sapply(df0, is.numeric)]
    numeric_cols_ok <- numeric_cols[sapply(df0[numeric_cols], function(z) {
      all(is.na(z) | (z >= 0 & z <= 1)) && length(unique(na.omit(z))) > 10
    })]
    
    if (length(numeric_cols_ok) == 0) {
      stop("无法识别 threshold 列，请运行 str(dca_res) 查看返回结构。")
    }
    
    threshold_col <- numeric_cols_ok[1]
  }
  
  #------------------------------------------
  # 自动识别模型列
  #------------------------------------------
  possible_model_cols <- c(
    "Surg_value", "Age_value", "Stage_value", "RN_value", "PN_value",
    "all", "none", "All", "None",
    "intervention.all", "intervention.none",
    "treat.all", "treat.none"
  )
  
  existing_model_cols <- intersect(possible_model_cols, colnames(df0))
  
  if (length(existing_model_cols) == 0) {
    numeric_cols <- names(df0)[sapply(df0, is.numeric)]
    existing_model_cols <- setdiff(numeric_cols, threshold_col)
  }
  
  if (length(existing_model_cols) == 0) {
    stop("无法识别 net benefit 列，请运行 str(dca_res) 查看结构。")
  }
  
  plot_df <- df0 %>%
    dplyr::select(all_of(c(threshold_col, existing_model_cols))) %>%
    dplyr::rename(threshold = all_of(threshold_col)) %>%
    tidyr::pivot_longer(
      cols = -threshold,
      names_to = "Model",
      values_to = "NetBenefit"
    )
  
  plot_df$Model <- dplyr::recode(
    plot_df$Model,
    "Surg_value" = "Surgery",
    "Age_value" = "Age",
    "Stage_value" = "Stage",
    "RN_value" = "RN model",
    "PN_value" = "PN model",
    "all" = "Treat all",
    "none" = "Treat none",
    "All" = "Treat all",
    "None" = "Treat none",
    "intervention.all" = "Treat all",
    "intervention.none" = "Treat none",
    "treat.all" = "Treat all",
    "treat.none" = "Treat none"
  )
  
  plot_df <- plot_df %>%
    filter(!is.na(threshold), !is.na(NetBenefit))
  
  return(plot_df)
}

#=======================================================
# 提取绘图数据
#=======================================================
plot_df <- extract_stdca_df(dca_res)

# 可根据需要修改横轴范围
plot_df <- plot_df %>%
  filter(threshold >= 0, threshold <= 0.6)

plot_df$Model <- factor(
  plot_df$Model,
  levels = c("Treat none", "Treat all", "Surgery", "Age", "Stage", "RN model", "PN model")
)

#=======================================================
# ggplot 绘制 DCA
#=======================================================

plot_df$Model <- factor(
  plot_df$Model,
  levels = c("Treat none", "Treat all", "Surgery", "Age", "Stage", "RN model", "PN model")
)

#=======================================================
# 更美观的论文风格 DCA
#=======================================================
p <- ggplot(plot_df, aes(x = threshold, y = NetBenefit, color = Model, linetype = Model)) +
  geom_line(
    aes(linewidth = Model),
    lineend = "round",
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = c(
      "Treat none" = "#8C8C8C",
      "Treat all"  = "#000000",
      "Surgery"    = "#4E79A7",
      "Age"        = "#F28E2B",
      "Stage"      = "#E15759",
      "RN model"   = "#76B7B2",
      "PN model"   = "#59A14F"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Treat none" = "dashed",
      "Treat all"  = "dashed",
      "Surgery"    = "solid",
      "Age"        = "solid",
      "Stage"      = "solid",
      "RN model"   = "solid",
      "PN model"   = "solid"
    )
  ) +
  scale_linewidth_manual(
    values = c(
      "Treat none" = 0.9,
      "Treat all"  = 1.2,
      "Surgery"    = 1.2,
      "Age"        = 1.2,
      "Stage"      = 1.2,
      "RN model"   = 1.5,
      "PN model"   = 1.5
    )
  ) +
  labs(
    title = "Decision Curve Analysis",
    subtitle = paste0("Time point = ", timevalue, "-year"),
    x = "Threshold probability",
    y = "Net benefit",
    color = NULL,
    linetype = NULL,
    linewidth = NULL
  ) +
  coord_cartesian(
    xlim = c(0.01, 0.42),
    ylim = c(-0.02, 0.09)
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.4, by = 0.1),
    expand = c(0.01, 0.01)
  ) +
  scale_y_continuous(
    breaks = seq(-0.02, 0.08, by = 0.02),
    expand = c(0.01, 0.01)
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 13),
    axis.title = element_text(face = "bold", size = 16, color = "black"),
    axis.text = element_text(size = 13, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    axis.ticks.length = unit(0.18, "cm"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.text = element_text(size = 12),
    legend.key.width = unit(1.5, "cm"),
    legend.margin = margin(t = 4, b = 2),
    plot.margin = margin(12, 16, 8, 10)
  )

print(p)

setwd('D:\\HenanWorks\\G1wendi\\S4train')

ggsave(
  filename = "3DCA.pdf",
  plot = p,
  width = 8.2,
  height = 6.2,
  units = "in"
)

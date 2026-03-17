#===========================================================
# Year 0 T-learner RSF model
# Variable importance only
# PN vs RN in RCC
# Randomly sample 5000 rows from saved internal_train
#===========================================================

rm(list = ls())

library(dplyr)
library(survival)
library(randomForestSRC)
library(ggplot2)

#===========================================================
# 1. Read saved training data
#===========================================================
setwd("D:\\HenanWorks\\G1wendi\\S5test")

internal_train <- readRDS("internal_train.rds")

cat("Internal train N =", nrow(internal_train), "\n")
cat("Original treatment distribution:\n")
print(table(internal_train$Treatment))

#===========================================================
# 2. Randomly sample 5000 rows
#===========================================================
set.seed(16)

n_sample <- min(5000, nrow(internal_train))

train_sample <- internal_train %>%
  slice_sample(n = n_sample)

cat("\nSampled N =", nrow(train_sample), "\n")
cat("Sampled treatment distribution:\n")
print(table(train_sample$Treatment))

#===========================================================
# 3. Define formula again
#===========================================================
xvars <- c(
  "Age", "Sex", "MS", "Laterality", "Histype",
  "Grade", "Size", "Tstage", "Nstage", "Mstage",
  "Stage", "TimeDelay", "Chemotherapy", "Radiotherapy"
)

rsf_formula <- as.formula(
  paste0("Surv(OSTime, OS) ~ ", paste(xvars, collapse = " + "))
)

cat("\nRSF formula:\n")
print(rsf_formula)

#===========================================================
# 4. Split PN and RN from sampled year 0 train data
#===========================================================
train_pn <- train_sample %>% filter(Treatment == "PN")
train_rn <- train_sample %>% filter(Treatment == "RN")

cat("\nTrain PN:", nrow(train_pn), " Events:", sum(train_pn$OS == 1), "\n")
cat("Train RN:", nrow(train_rn), " Events:", sum(train_rn$OS == 1), "\n")

# Optional safety check
if (nrow(train_pn) < 50 || nrow(train_rn) < 50) {
  stop("Sampled PN or RN group is too small for stable RSF modeling.")
}

if (sum(train_pn$OS == 1) < 10 || sum(train_rn$OS == 1) < 10) {
  stop("Too few events in sampled PN or RN group for stable RSF modeling.")
}

#===========================================================
# 5. Refit year 0 model with variable importance
#===========================================================
fit_pn_vimp <- randomForestSRC::rfsrc(
  formula = rsf_formula,
  data = train_pn,
  ntree = 300,
  nodesize = 10,
  splitrule = "logrank",
  importance = TRUE
)

fit_rn_vimp <- randomForestSRC::rfsrc(
  formula = rsf_formula,
  data = train_rn,
  ntree = 300,
  nodesize = 10,
  splitrule = "logrank",
  importance = TRUE
)

#===========================================================
# 6. Extract variable importance
#===========================================================
vimp_pn <- data.frame(
  Variable = names(fit_pn_vimp$importance),
  Importance = as.numeric(fit_pn_vimp$importance),
  Model = "PN model",
  row.names = NULL
) %>%
  arrange(desc(Importance))

vimp_rn <- data.frame(
  Variable = names(fit_rn_vimp$importance),
  Importance = as.numeric(fit_rn_vimp$importance),
  Model = "RN model",
  row.names = NULL
) %>%
  arrange(desc(Importance))

cat("\nVariable importance: PN model\n")
print(vimp_pn)

cat("\nVariable importance: RN model\n")
print(vimp_rn)

# Save tables
write.csv(vimp_pn, "vimp_pn_year0.csv", row.names = FALSE)
write.csv(vimp_rn, "vimp_rn_year0.csv", row.names = FALSE)

#===========================================================
# 7. Plot top 10 variable importance
#===========================================================
top_pn <- vimp_pn[1:min(10, nrow(vimp_pn)), ]
top_rn <- vimp_rn[1:min(10, nrow(vimp_rn)), ]

p_vimp_pn <- ggplot(
  top_pn,
  aes(x = reorder(Variable, Importance), y = Importance)
) +
  geom_col(fill = "#1B9E77") +
  coord_flip() +
  theme_bw(base_size = 14) +
  labs(
    title = "PN model: variable importance",
    x = "",
    y = "Variable importance"
  )

print(p_vimp_pn)

p_vimp_rn <- ggplot(
  top_rn,
  aes(x = reorder(Variable, Importance), y = Importance)
) +
  geom_col(fill = "#D95F02") +
  coord_flip() +
  theme_bw(base_size = 14) +
  labs(
    title = "RN model: variable importance",
    x = "",
    y = "Variable importance"
  )

print(p_vimp_rn)

#===========================================================
# 8. Save models and plots
#===========================================================

setwd("D:\\HenanWorks\\G1wendi\\S4train")

pdf("4vimp_pn.pdf", width = 6, height = 5)
print(p_vimp_pn)
dev.off()

pdf("4vimp_rn.pdf", width = 6, height = 5)
print(p_vimp_rn)
dev.off()


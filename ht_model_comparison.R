# ht_model_comparison.R
# This script trains multiple Machine Learning algorithms (Logistic Regression, 
# Random Forest, XGBoost, and SVM) for hormone therapy prediction using the 
# BRCA Metabric dataset. It uses a 5-fold cross-validation approach.

library(caret)
library(dplyr)
library(randomForest)
library(xgboost)
library(kernlab)

# Set seed for reproducibility
set.seed(42)

# Load datasets
dat <- readRDS("integrated_dat.RDS")

# Convert any character columns to factors
dat[] <- lapply(dat, function(x) if(is.character(x)) as.factor(x) else x)

labels <- readRDS("integrated_labels.RDS")

# Prepare target variable with valid R names for class probabilities
y <- factor(labels, levels = c("NO", "YES"), labels = c("No", "Yes"))

# Ensure GENOMIC_SCORE is the first predictor if it exists
if ("GENOMIC_SCORE" %in% colnames(dat)) {
  dat <- dat %>% select(GENOMIC_SCORE, everything())
}

# Create dummy variables for all factors since xgboost requires numeric inputs mostly
# and sometimes caret's internal formula conversion fails for xgbTree
dummy_model <- dummyVars(~ ., data = dat, fullRank = TRUE)
dat_numeric <- data.frame(predict(dummy_model, newdata = dat))

# Ensure valid R column names since XGBoost may fail on spaces, dashes, etc.
colnames(dat_numeric) <- make.names(colnames(dat_numeric))

# Create Train/Test partition (80/20 split)
train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
train_x <- dat_numeric[train_idx, , drop = FALSE]
test_x <- dat_numeric[-train_idx, , drop = FALSE]
train_y <- y[train_idx]
test_y <- y[-train_idx]

# Save the test set for evaluation in ht_evaluation.R
saveRDS(list(test_x = test_x, test_y = test_y), "test_data.RDS")
saveRDS(dummy_model, "dummy_model.RDS")

# Define training control wrapper 
# Using 5-fold CV, saving probabilities and applying twoClassSummary for ROC
tc <- trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final"
)

cat("Training Logistic Regression...\n")
model_lr <- train(
  x = train_x, y = train_y,
  method = "glm",
  family = "binomial",
  trControl = tc,
  metric = "ROC"
)

cat("Training Random Forest...\n")
model_rf <- train(
  x = train_x, y = train_y,
  method = "rf",
  trControl = tc,
  metric = "ROC",
  tuneLength = 3
)

cat("Training Gradient Boosting Machine (GBM)...\n")
model_xgb <- train(
  x = train_x, y = train_y,
  method = "gbm",
  trControl = tc,
  metric = "ROC",
  tuneLength = 1,
  verbose = FALSE
)

cat("Training SVM (RBF)...\n")
model_svm <- train(
  x = train_x, y = train_y,
  method = "svmRadial",
  trControl = tc,
  metric = "ROC",
  tuneLength = 3
)

# Collect resamples to compare training cross-validation metrics
models_list <- list(
  LR = model_lr,
  RF = model_rf,
  XGBoost = model_xgb,
  SVM = model_svm
)

res <- resamples(models_list)

# Print a comparison table side by side for cross-validation results
cat("=== Algorithm Cross-Validation Comparison ===\n")
summary(res)

# Save the 4 trained models as requested
saveRDS(models_list, "model_comparison.RDS")
cat("Saved 4 trained models to model_comparison.RDS\n")
# ht_evaluation.R
# This script loads 4 trained models, evaluates them on a held-out 20% test 
# set, extracts Accuracy, Precision, Recall, F1, and ROC-AUC. It saves the 
# results to a CSV and generates an overlaid ROC curve plot.

library(caret)
library(pROC)
library(dplyr)
library(ggplot2)

cat("Loading test data and trained models...\n")
models_list <- readRDS("model_comparison.RDS")
test_data <- readRDS("test_data.RDS")

test_x <- test_data$test_x
test_y <- test_data$test_y

# Set up storage for final results and ROC objects
eval_results <- data.frame(
  Model = character(),
  Accuracy = numeric(),
  Precision = numeric(),
  Recall = numeric(),
  F1 = numeric(),
  ROC_AUC = numeric(),
  stringsAsFactors = FALSE
)

roc_objs <- list()

cat("Evaluating models on 20% test set...\n")

for (i in 1:length(models_list)) {
  mod_name <- names(models_list)[i]
  mod <- models_list[[i]]
  
  # Predict classes (No/Yes)
  pred_class <- predict(mod, newdata = test_x)
  
  # Predict probabilities (specifically of "Yes" for the ROC)
  pred_prob <- predict(mod, newdata = test_x, type = "prob")[["Yes"]]
  
  # Get confusion matrix info
  cm <- confusionMatrix(pred_class, test_y, positive = "Yes")
  
  # ROC AUC calculation
  roc_curve <- roc(response = test_y, predictor = pred_prob, levels = c("No", "Yes"), direction = "<")
  auc_score <- as.numeric(auc(roc_curve))
  
  roc_objs[[mod_name]] <- roc_curve
  
  # Extract relevant metrics
  acc <- cm$overall["Accuracy"]
  prec <- cm$byClass["Precision"]
  rec <- cm$byClass["Recall"]
  f1 <- cm$byClass["F1"]
  
  eval_results <- rbind(eval_results, data.frame(
    Model = mod_name,
    Accuracy = acc,
    Precision = prec,
    Recall = rec,
    F1 = f1,
    ROC_AUC = auc_score,
    stringsAsFactors = FALSE
  ))
}

rownames(eval_results) <- NULL

cat("=== Evaluation Results ===\n")
print(eval_results)

# Save result table to CSV
write.csv(eval_results, "eval_results.csv", row.names = FALSE)
cat("Saved to eval_results.csv\n")

cat("Generating combined ROC Curve...\n")
auc_labels <- sapply(names(roc_objs), function(n) {
  paste0(n, " (AUC = ", round(eval_results$ROC_AUC[eval_results$Model == n], 3), ")")
})

# Overlay ROC curves using ggroc and ggplot2
roc_plot <- ggroc(roc_objs) +
  geom_line(size = 1.0) +
  theme_minimal() +
  labs(
    title = "ROC Curve Comparison (Test Set)",
    x = "Specificity",
    y = "Sensitivity",
    color = "Models"
  ) +
  scale_color_discrete(labels = auc_labels)

# Save the overlaid ROC chart
ggsave("roc_comparison.png", plot = roc_plot, width = 8, height = 6, dpi = 300)
cat("Saved overlaid ROC curve plot to roc_comparison.png\n")
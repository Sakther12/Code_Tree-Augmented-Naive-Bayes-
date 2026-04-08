#install.packages("tidyverse")
library(tidyverse)    
library(corrplot)   

df <- read_csv("F:/Dengue paper/Dengue-Dataset.csv")
head(df)
library(stringr)
library(dplyr)

df <- df |>
  rename_with(~ .x |>
                str_trim() |>
                str_replace_all("\\s*\\([^()]*\\)\\s*", "") |>
                str_replace_all("%", "percent"))

# See the new column names
cat("\nCleaned columns:\n")
names(df)

# Define numeric columns (using the cleaned names)
numeric_cols <- c(
  "Age",
  "Hemoglobin",
  "Neutrophils",
  "Lymphocytes",
  "Monocytes",
  "Eosinophils",
  "RBC",
  "HCT",
  "MCV",
  "MCH",
  "MCHC",
  "RDW-CV",
  "Total Platelet Count",
  "MPV",
  "PDW",
  "PCT",
  "Total WBC count"
)

# Convert selected columns to numeric
df <- df |>
  mutate(across(all_of(numeric_cols), as.numeric))

#Checking missing value
total_missing <- sum(is.na(df))
cat("\nTotal missing values in dataset:", total_missing, "\n")


library(tidyr)
# Correlation heatmap
df_long <- df |>
  select(all_of(numeric_cols)) |>
  cor(use = "pairwise.complete.obs") |>
  as.data.frame() |>
  rownames_to_column("var1") |>
  pivot_longer(-var1, names_to = "var2", values_to = "correlation")

ggplot(df_long, aes(var1, var2, fill = correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", correlation)), size = 3) +
  scale_fill_gradient2(low = "navy", mid = "white", high = "darkred",
                       midpoint = 0, limit = c(-1,1)) +
  coord_fixed() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        axis.title = element_blank(),
        panel.grid = element_blank()) 


# Required packages

library(tidyverse)    
library(readr)
library(writexl)      

# ───────────────────────────────────────────────────────────────
# Helper: gender-specific binning
# ───────────────────────────────────────────────────────────────
bin_gender_specific <- function(series, male_bins, female_bins, labels) {
  
  gender_lower <- str_to_lower(df$Gender)
  
  mask_m <- str_detect(gender_lower, "^m|male")
  mask_f <- str_detect(gender_lower, "^f|female")
  
  result <- rep(NA_character_, length(series))
  
  result[mask_m] <- as.character(
    cut(series[mask_m], breaks = male_bins, labels = labels, right = FALSE)
  )
  
  result[mask_f] <- as.character(
    cut(series[mask_f], breaks = female_bins, labels = labels, right = FALSE)
  )
  
  # Fallback: unknown/missing gender → use male reference intervals
  na_idx <- is.na(result)
  if (any(na_idx)) {
    result[na_idx] <- as.character(
      cut(series[na_idx], breaks = male_bins, labels = labels, right = FALSE)
    )
  }
  
  factor(result, levels = labels)
}

# ───────────────────────────────────────────────────────────────
# Create discretized copy
# ───────────────────────────────────────────────────────────────
discretized_df <- df |> mutate(
  
  # Age
  Age = cut(Age,
            breaks = c(0, 30, 50, Inf),
            labels = c("<30", "30–50", ">50"),
            right = FALSE),
  
  # Hemoglobin (gender-specific)
  Hemoglobin = bin_gender_specific(
    Hemoglobin,
    male_bins   = c(0, 13, 18, Inf),
    female_bins = c(0, 11.5, 16.5, Inf),
    labels      = c("Low", "Normal", "High")
  ),
  
  # Hematocrit / HCT
  HCT = bin_gender_specific(
    HCT,
    male_bins   = c(0, 40, 54, Inf),
    female_bins = c(0, 37, 47, Inf),
    labels      = c("Low", "Normal", "High")
  ),
  
  # Total WBC count   ← adjust bins / labels according to your preference
  Total_WBC_count = cut(`Total WBC count`,
                        breaks = c(0, 4000, 5000, Inf),
                        labels = c("<4000", "4000–5000", "≥5000"),
                        right = FALSE),
  # Platelet count (two-category version – most common in dengue literature)
  Platelet_count = cut(`Total Platelet Count`,
                       breaks = c(0, 150000, Inf),           # or 100000 if you prefer
                       labels = c("<150k (Thrombocytopenia)", "≥150k"),
                       right = FALSE),
  
  # Differential counts
  Neutrophils = cut(Neutrophils,
                    breaks = c(0, 40, 70,Inf),
                    labels = c("Low", "Normal","High"),
                    right = FALSE),
  Lymphocytes = cut(Lymphocytes,
                    breaks = c(0, 20, 50,Inf),
                    labels = c("Low","Normal", "High"),
                    right = FALSE),
  Monocytes    = cut(Monocytes,    c(0, 2,10,    Inf), labels = c("Low","Normal", "High"),        right = FALSE),
  Eosinophils  = cut(Eosinophils,  c(0,1, 6,     Inf), labels = c("Low","Normal", "High"),        right = FALSE),
  
  # RBC count (gender-specific)
  RBC = bin_gender_specific(
    RBC,
    male_bins   = c(0, 4.5, 6.5, Inf),
    female_bins = c(0, 3.8, 5.5, Inf),
    labels      = c("Low", "Normal", "High")
  ),
  
  # RBC indices
  MCV = cut(MCV,
            breaks = c(0, 76, 94,Inf),
            labels = c("Low","Normal", "High"),
            right = FALSE),
  MCH   = cut(MCH,   c(0, 27, 32, Inf), labels = c("Low", "Normal", "High"), right = FALSE),
  MCHC  = cut(MCHC,  c(0, 29, 34, Inf), labels = c("Low", "Normal", "High"), right = FALSE),
  RDWCV = cut(`RDW-CV`, c(0,10, 16, Inf), labels = c("Low","Normal", "High"), right = FALSE),
  
  # Platelet indices (exploratory)
  MPV = cut(MPV,
            breaks = c(0, 7, 11, Inf),
            labels = c("Low","Normal", "High"),
            right = FALSE),
  PDW = cut(PDW, c(0, 10,18,    Inf), labels = c("Low","Normal", "High"), right = FALSE),
  PCT = cut(PCT, c(0, 0.1, 0.2, Inf), labels = c("Low", "Normal", "High"), right = FALSE)
)

# ───────────────────────────────────────────────────────────────
# Table-ready dataset
# ───────────────────────────────────────────────────────────────
bn_cols <- c(
  "Gender", "Age", "Hemoglobin", "HCT", "Total_WBC_count",
  "Neutrophils", "Lymphocytes", "Monocytes", "Eosinophils",
  "RBC", "MCV", "MCH", "MCHC", "RDWCV",
  "Platelet_count", "MPV", "PDW", "PCT", "Result"
)

bn_df <- discretized_df |>
  select(all_of(bn_cols)) |>
  rename(dengue_positive = Result) |>               
  mutate(
    dengue_positive = as.integer(dengue_positive == "positive"),   
  ) |>
  mutate(across(-dengue_positive, as.factor))

# Convert all predictors to factor (important for table & modelling)
bn_df <- bn_df |>
  mutate(across(-dengue_positive, as.factor))

# Quick look
glimpse(bn_df)

print("Platelet count distribution:")
table(bn_df$Platelet_count, useNA = "always")

# Save
write_csv(bn_df, "final_data8.csv")

# ───────────────────────────────────────────────────────────────
# BN-ready dataset + cleaning unnecessary symbols
# ───────────────────────────────────────────────────────────────
bn_cols <- c(
  "Gender", "Age", "Hemoglobin", "HCT", "Total_WBC_count",
  "Neutrophils", "Lymphocytes", "Monocytes", "Eosinophils",
  "RBC", "MCV", "MCH", "MCHC", "RDWCV",
  "Platelet_count", "MPV", "PDW", "PCT", "Result"
)


bn_df <- discretized_df |>
  select(all_of(bn_cols)) |>
  rename(dengue_positive = Result) |>               
  mutate(
    dengue_positive = as.integer(dengue_positive == "positive"),
    
    # ─── Clean unnecessary/garbled symbols across all categorical columns ───
    across(
      where(is.factor) | where(is.character),
      ~ {
        x <- as.character(.x)  # Work with characters for cleaning
        
        # Replace en-dash with regular hyphen
        x <- str_replace_all(x, "–", "-")
        
        # Replace ≥ with >=
        x <- str_replace_all(x, "≥", ">=")
        
        # Remove common garbled artifacts (from encoding issues)
        x <- str_replace_all(x, "[â€Þ\"']", "")
        
        # Trim any extra spaces
        x <- str_trim(x)
        
        factor(x)  # Back to factor
      }
    )
  )


bn_df <- bn_df |>
  mutate(
    Age = fct_recode(Age,
                     "<30"   = "<30",
                     "30-50" = "30–50", "30-50" = "30-50", "30-50" = "30â€“50",  # Covers variants
                     ">50"   = ">50"
    ),
    
    Total_WBC_count = fct_recode(Total_WBC_count,
                                 "<4000"      = "<4000",
                                 "4000-5000"  = "4000–5000", "4000-5000" = "4000-5000", "4000-5000" = "4000â€“5000",
                                 "≥5000" = "≥5000"
                                 
    ),
    
    Platelet_count = fct_recode(Platelet_count,
                                "<150k (Thrombocytopenia)" = "<150k (Thrombocytopenia)",
                                "<150k (Thrombocytopenia)" = "<150k (Thr",  # If truncated/garbled
                                ">=150k"                           = "≥150k", ">=150k" = "â‰¥150k"
    )
  )

# Convert all predictors to factor (important for table & modelling)
bn_df <- bn_df |>
  mutate(across(-dengue_positive, as.factor))

# Quick look at cleaned data
glimpse(bn_df)

print("Cleaned Platelet count distribution:")
table(bn_df$Platelet_count, useNA = "always")

print("Cleaned Age distribution:")
table(bn_df$Age, useNA = "always")

print("Cleaned Total WBC count distribution:")
table(bn_df$Total_WBC_count, useNA = "always")

# Save cleaned version with UTF-8 encoding
write_csv(bn_df, "final_data9.csv")



##Descriptive table

library(tidyverse)
install.packages("janitor")
library(janitor)
library(scales)

make_dengue_table <- function(data, var, outcome = "dengue_positive") {
  
  data |>
    filter(!is.na(.data[[var]])) |>
    count(
      !!sym(var),
      !!sym(outcome),
      name = "n"
    ) |>
    group_by(!!sym(var)) |>
    mutate(
      row_total = sum(n),
      percent = round(100 * n / row_total, 1),
      label = paste0(n, " (", percent, "%)")
    ) |>
    ungroup() |>
    select(!!sym(var), !!sym(outcome), label, row_total) |>
    pivot_wider(
      names_from  = !!sym(outcome),
      values_from = label,
      values_fill = "0 (0%)"
    ) |>
    rename(
      Category = !!sym(var),
      Dengue_Negative = `0`,
      Dengue_Positive = `1`
    ) |>
    mutate(
      Total = paste0(row_total, " (100%)")
    ) |>
    select(Category, Dengue_Positive, Dengue_Negative, Total)
}
predictor_vars <- setdiff(names(bn_df), "dengue_positive")

all_tables <- map(
  predictor_vars,
  ~ make_dengue_table(bn_df, .x) |>
    mutate(Variable = .x, .before = 1)
)

final_table <- bind_rows(all_tables)
final_table
write_csv(final_table, "Table1_Descriptive_Dengue.csv")


pvalue_list <- map_dfr(predictor_vars, ~ {
  tab <- table(bn_df[[.x]], bn_df$dengue_positive, useNA = "no")
  if (nrow(tab) < 2 || ncol(tab) < 2) {
    return(tibble(Variable = .x, p_value = NA_real_))
  }
  chi <- chisq.test(tab)
  tibble(
    Variable  = .x,
    Chi2      = round(chi$statistic, 2),
    df        = chi$parameter,
    p_value   = chi$p.value,
    p_fmt     = if_else(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))
  )
})

pvalue_list |> arrange(p_value) |> print(n = Inf)


###################### Boruta algorithm ######################


#install.packages("Boruta")
library(Boruta)
# Convert dengue_positive to factor if it's not already
final_data9$dengue_positive <- as.factor(final_data9$dengue_positive)

# Run Boruta algorithm for feature selection
set.seed(123)  # For reproducibility


boruta_result <- Boruta(dengue_positive ~ ., 
                        data = final_data9,
                        doTrace = 2,  # Shows progress
                        maxRuns = 100)  # Maximum number of iterations

# Print the Boruta result
print(boruta_result)

# Plot the Boruta feature importance
plot(boruta_result, 
     cex.axis = 0.7, 
     las = 2, 
     xlab = "")


# Get the list of confirmed important features
confirmed_features <- getSelectedAttributes(boruta_result, withTentative = FALSE)
print("Confirmed important features:")
print(confirmed_features)

# include tentative features as well
all_important_features <- getSelectedAttributes(boruta_result, withTentative = TRUE)
print("All important features (including tentative):")
print(all_important_features)



# ============================================
# PACKAGE LOADING
# ============================================
required_packages <- c("bnlearn", "caret", "pROC", "corrplot", "vcd", "gRain", 
                       "MASS", "rpart", "e1071", "class", "dplyr", "Matrix",
                       "PMCMRplus", "tidyr")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}
# Install BiocManager packages if needed
if (!require("Rgraphviz")) {
  if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("Rgraphviz")
}
library(PMCMRplus)
# ───────────────────────────────────────────────────────────────
# DATA PREPARATION 
# ───────────────────────────────────────────────────────────────
data <- as.data.frame(lapply(final_data9, as.factor))
data$dengue_positive <- factor(data$dengue_positive, levels = c("0", "1"))

selected_features <- c("HCT", "Total_WBC_count",
                       "Neutrophils","Eosinophils",  "RBC", "MCHC",
                       "Platelet_count", "PCT","RDWCV")
model_data <- data[, c("dengue_positive", selected_features)]
model_data <- model_data[, sapply(model_data, function(x) length(unique(x)) > 1)]

# 10-fold CV setup
set.seed(123)
folds <- createFolds(model_data$dengue_positive, k = 10, list = TRUE, returnTrain = FALSE)

# Store fold-wise results for Friedman + Nemenyi test

fold_results <- data.frame(
  Fold = integer(),
  Model = character(),
  Balanced_Accuracy = numeric(),
  AUC = numeric(),
  stringsAsFactors = FALSE
)

get_fold_metrics <- function(actual, pred_class, pred_prob, model_name, fold_id) {
  cm <- confusionMatrix(pred_class, actual, positive = "1")
  
  sens <- as.numeric(cm$byClass["Sensitivity"])
  spec <- as.numeric(cm$byClass["Specificity"])
  bac  <- (sens + spec) / 2
  
  auc_val <- tryCatch(
    as.numeric(auc(roc(actual, pred_prob, levels = c("0", "1"), quiet = TRUE))),
    error = function(e) NA_real_
  )
  
  data.frame(
    Fold = fold_id,
    Model = model_name,
    Balanced_Accuracy = bac,
    AUC = auc_val
  )
}
# Initialize storage for all models
nb_preds_class  <- factor(rep(NA, nrow(model_data)), levels = c("0", "1"))
nb_preds_prob   <- rep(NA_real_, nrow(model_data))
tan_preds_class <- factor(rep(NA, nrow(model_data)), levels = c("0", "1"))
tan_preds_prob  <- rep(NA_real_, nrow(model_data))
lr_preds_class  <- factor(rep(NA, nrow(model_data)), levels = c("0", "1"))
lr_preds_prob   <- rep(NA_real_, nrow(model_data))
lda_preds_class <- factor(rep(NA, nrow(model_data)), levels = c("0", "1"))
lda_preds_prob  <- rep(NA_real_, nrow(model_data))
svm_preds_class <- factor(rep(NA, nrow(model_data)), levels = c("0", "1"))
svm_preds_prob  <- rep(NA_real_, nrow(model_data))
knn_preds_class <- factor(rep(NA, nrow(model_data)), levels = c("0", "1"))
knn_preds_prob  <- rep(NA_real_, nrow(model_data))

# ───────────────────────────────────────────────────────────────
# CROSS-VALIDATION LOOP (All Models)
# ───────────────────────────────────────────────────────────────
for (i in seq_along(folds)) {
  test_idx   <- folds[[i]]
  train_data <- model_data[-test_idx, ]
  test_data  <- model_data[test_idx, ]
  
  cat("Fold", i, "/10\n")
  
  # 1. Naive Bayes
  nb_bn <- naive.bayes(train_data, "dengue_positive")
  nb_fit <- bn.fit(nb_bn, train_data, method = "bayes", iss = 1)
  pred_nb_class <- predict(nb_fit, test_data)
  pred_nb_prob  <- attr(predict(nb_fit, test_data, prob = TRUE), "prob")["1", ]
  nb_preds_class[test_idx] <- factor(pred_nb_class, levels = c("0", "1"))
  nb_preds_prob[test_idx]  <- pred_nb_prob
  fold_results <- bind_rows(
    fold_results,
    get_fold_metrics(
      actual = test_data$dengue_positive,
      pred_class = nb_preds_class[test_idx],
      pred_prob = nb_preds_prob[test_idx],
      model_name = "NB",
      fold_id = i
    )
  )
  
  # 2. TAN
  tan_bn <- tree.bayes(train_data, "dengue_positive")
  tan_fit <- bn.fit(tan_bn, train_data, method = "bayes", iss = 1)
  pred_tan_class <- predict(tan_fit, test_data)
  pred_tan_prob  <- attr(predict(tan_fit, test_data, prob = TRUE), "prob")["1", ]
  tan_preds_class[test_idx] <- factor(pred_tan_class, levels = c("0", "1"))
  tan_preds_prob[test_idx]  <- pred_tan_prob
  fold_results <- bind_rows(
    fold_results,
    get_fold_metrics(
      actual = test_data$dengue_positive,
      pred_class = tan_preds_class[test_idx],
      pred_prob = tan_preds_prob[test_idx],
      model_name = "TAN",
      fold_id = i
    )
  )
  
  # 3. Logistic Regression
  lr_model <- glm(dengue_positive ~ ., data = train_data, family = binomial)
  pred_lr_prob <- predict(lr_model, test_data, type = "response")
  pred_lr_class <- factor(ifelse(pred_lr_prob >= 0.5, "1", "0"), levels = c("0", "1"))
  lr_preds_class[test_idx] <- pred_lr_class
  lr_preds_prob[test_idx]  <- pred_lr_prob
  fold_results <- bind_rows(
    fold_results,
    get_fold_metrics(
      actual = test_data$dengue_positive,
      pred_class = lr_preds_class[test_idx],
      pred_prob = lr_preds_prob[test_idx],
      model_name = "LR",
      fold_id = i
    )
  )
  
  # 4. Linear Discriminant Analysis (LDA)
  lda_model <- lda(dengue_positive ~ ., data = train_data)
  pred_lda_prob <- predict(lda_model, test_data)$posterior[, "1"]
  pred_lda_class <- factor(ifelse(pred_lda_prob >= 0.5, "1", "0"), levels = c("0", "1"))
  lda_preds_class[test_idx] <- pred_lda_class
  lda_preds_prob[test_idx]  <- pred_lda_prob
  fold_results <- bind_rows(
    fold_results,
    get_fold_metrics(
      actual = test_data$dengue_positive,
      pred_class = lda_preds_class[test_idx],
      pred_prob = lda_preds_prob[test_idx],
      model_name = "LDA",
      fold_id = i
    )
  )
  
  # 5. SVM (Radial)
  svm_model <- svm(dengue_positive ~ ., data = train_data, probability = TRUE, kernel = "radial")
  pred_svm_prob_list <- predict(svm_model, test_data, probability = TRUE)
  pred_svm_prob_mat <- attr(pred_svm_prob_list, "probabilities")
  pred_svm_prob <- if (!is.null(pred_svm_prob_mat)) pred_svm_prob_mat[, "1"] else 0.5
  pred_svm_class <- predict(svm_model, test_data)
  svm_preds_class[test_idx] <- factor(pred_svm_class, levels = c("0", "1"))
  svm_preds_prob[test_idx]  <- pred_svm_prob
  fold_results <- bind_rows(
    fold_results,
    get_fold_metrics(
      actual = test_data$dengue_positive,
      pred_class = svm_preds_class[test_idx],
      pred_prob = svm_preds_prob[test_idx],
      model_name = "SVM",
      fold_id = i
    )
  )
  # 6. KNN
  train_num <- model.matrix(~ . - dengue_positive, train_data)
  test_num  <- model.matrix(~ . - dengue_positive, test_data)
  y_train <- as.numeric(train_data$dengue_positive) - 1
  k_val <- max(3, min(20, round(sqrt(nrow(train_num)))))
  pred_knn <- knn(train = train_num, test = test_num, cl = factor(y_train), k = k_val, prob = TRUE)
  pred_knn_prob_adj <- ifelse(as.numeric(as.character(pred_knn)) == 1, attr(pred_knn, "prob"), 1 - attr(pred_knn, "prob"))
  knn_preds_class[test_idx] <- factor(as.character(as.numeric(as.character(pred_knn))), levels = c("0", "1"))
  knn_preds_prob[test_idx]  <- pred_knn_prob_adj
  fold_results <- bind_rows(
    fold_results,
    get_fold_metrics(
      actual = test_data$dengue_positive,
      pred_class = knn_preds_class[test_idx],
      pred_prob = knn_preds_prob[test_idx],
      model_name = "KNN",
      fold_id = i
    )
  )
}

# Ensure factor levels
preds_list <- list(nb_preds_class, tan_preds_class, lr_preds_class, lda_preds_class, 
                   svm_preds_class, knn_preds_class)
for (p in preds_list) p <- factor(p, levels = c("0", "1"))

actuals <- model_data$dengue_positive

# ───────────────────────────────────────────────────────────────
# IMPROVED PERFORMANCE METRICS FUNCTION 
# ───────────────────────────────────────────────────────────────
compute_metrics <- function(pred_class, pred_prob, actuals, model_name) {
  
  conf <- confusionMatrix(pred_class, actuals, positive = "1")
  
  # Extract needed values
  sens <- conf$byClass["Sensitivity"]
  spec <- conf$byClass["Specificity"]
  prec <- conf$byClass["Pos Pred Value"]   # Precision for positive class
  
  # Balanced Accuracy
  balanced_acc <- (sens + spec) / 2
  
  # F1-score for positive class
  f1 <- 2 * (prec * sens) / (prec + sens)
  if (is.na(f1)) f1 <- 0  # rare edge case
  
  # AUC
  auc_val <- NA
  if (!any(is.na(pred_prob)) && length(unique(pred_prob)) > 1) {
    auc_val <- tryCatch(
      auc(roc(actuals, pred_prob, levels = c("0", "1"), quiet = TRUE)),
      error = function(e) NA
    )
  }
  
  list(
    Accuracy         = conf$overall["Accuracy"],
    Sensitivity      = sens,
    Specificity      = spec,
    Precision        = prec,
    Balanced_Accuracy = balanced_acc,
    F1_Score         = f1,
    AUC              = auc_val,
    Confusion_Matrix = conf$table
  )
}

# ───────────────────────────────────────────────────────────────
# Re-calculate metrics for all models 
# ───────────────────────────────────────────────────────────────
metrics <- list(
  "Naive Bayes"         = compute_metrics(nb_preds_class,   nb_preds_prob,   actuals, "Naive Bayes"),
  "TAN"                 = compute_metrics(tan_preds_class,  tan_preds_prob,  actuals, "TAN"),
  "Logistic Regression" = compute_metrics(lr_preds_class,   lr_preds_prob,   actuals, "Logistic Regression"),
  "LDA"                 = compute_metrics(lda_preds_class,  lda_preds_prob,  actuals, "LDA"),
  "SVM"                 = compute_metrics(svm_preds_class,  svm_preds_prob,  actuals, "SVM"),
  "KNN"                 = compute_metrics(knn_preds_class,  knn_preds_prob,  actuals, "KNN")
  
)

# ───────────────────────────────────────────────────────────────
# FINAL RESULTS TABLE WITH BALANCED METRICS
# ───────────────────────────────────────────────────────────────
metrics_table_final <- data.frame(
  Model              = names(metrics),
  Accuracy           = round(sapply(metrics, function(m) m$Accuracy),          3),
  Sensitivity        = round(sapply(metrics, function(m) m$Sensitivity),       3),
  Specificity        = round(sapply(metrics, function(m) m$Specificity),       3),
  Precision          = round(sapply(metrics, function(m) m$Precision),         3),
  Balanced_Accuracy  = round(sapply(metrics, function(m) m$Balanced_Accuracy), 3),
  F1_Score           = round(sapply(metrics, function(m) m$F1_Score),          3),
  AUC                = round(sapply(metrics, function(m) m$AUC),               3)
)

# sort by Balanced Accuracy or AUC descending
metrics_table_final <- metrics_table_final[order(-metrics_table_final$Balanced_Accuracy), ]

print("=== COMPREHENSIVE PERFORMANCE METRICS (10-fold CV) ===")
print(metrics_table_final)

library(PMCMRplus)
library(dplyr)
library(tidyr)


bac_long <- fold_results %>%
  filter(!is.na(Balanced_Accuracy)) %>%
  mutate(
    Fold = factor(Fold),
    Model = factor(Model)
  )

print(bac_long)

# Friedman test
friedman_bac <- friedman.test(Balanced_Accuracy ~ Model | Fold, data = bac_long)
print(friedman_bac)

# Nemenyi post-hoc test
nemenyi_bac <- frdAllPairsNemenyiTest(Balanced_Accuracy ~ Model | Fold, data = bac_long)
print(nemenyi_bac)
print(nemenyi_bac$p.value)
nemenyi_bac$p.value["SVM", "TAN"]

# ---- AUC ----
auc_wide <- fold_results %>%
  select(Fold, Model, AUC) %>%
  pivot_wider(names_from = Model, values_from = AUC) %>%
  arrange(Fold)

auc_matrix <- as.matrix(auc_wide[, -1])

cat("\n=== Friedman Test for AUC ===\n")
friedman_auc <- friedman.test(auc_matrix)
print(friedman_auc)

cat("\n=== Nemenyi Post-hoc Test for AUC ===\n")
nemenyi_auc <- frdAllPairsNemenyiTest(auc_matrix)
print(nemenyi_auc)

cat("\n=== TAN vs SVM p-value (AUC) ===\n")
print(nemenyi_auc$p.value)
# Load the required library
library(pROC)


roc_tan <- roc(actuals, tan_preds_prob)
roc_nb  <- roc(actuals, nb_preds_prob)
roc_lr  <- roc(actuals, lr_preds_prob)
roc_lda <- roc(actuals, lda_preds_prob)
roc_svm <- roc(actuals, svm_preds_prob)
roc_knn <- roc(actuals, knn_preds_prob)

model_names <- c("TAN", "NB", "LR", 
                 "LDA", "SVM", "KNN")

auc_values <- c(
  auc(roc_tan),
  auc(roc_nb),
  auc(roc_lr),
  auc(roc_lda),
  auc(roc_svm),
  auc(roc_knn)
)


legend_labels <- paste0(model_names, " (AUC = ", round(auc_values, 3), ")")

colors <- c("red", "blue", "green", "orange", "pink", "cyan")


plot(roc_tan, col = colors[1],
     legacy.axes = TRUE)   # legacy.axes = TRUE → uses 1-Specificity on x-axis (common style)

plot(roc_nb,  add = TRUE, col = colors[2])
plot(roc_lr,  add = TRUE, col = colors[3])
plot(roc_lda, add = TRUE, col = colors[4])
plot(roc_svm, add = TRUE, col = colors[5])
plot(roc_knn, add = TRUE, col = colors[6])


legend("bottomright", 
       legend = legend_labels,
       col    = colors,
       lwd    = 2,
       cex    = 0.9,        
       bty    = "n")          
library(pROC)



# NETWORK STRUCTURE PLOTS


library(bnlearn)
library(Rgraphviz)


nb_bn  <- naive.bayes(model_data, "dengue_positive")
tan_bn <- tree.bayes(model_data, training = "dengue_positive")

# --------------------------------------------
# Naive Bayes Structure
# --------------------------------------------
graphviz.plot(
  nb_bn,
  layout = "circo",
  sub  = paste("Nodes:", length(nodes(nb_bn)),
               "| Arcs:", nrow(arcs(nb_bn))),
  shape = "rectangle",
  fontsize = 12
)

# --------------------------------------------
# TAN Structure
# --------------------------------------------
graphviz.plot(
  tan_bn,
  layout = "dot",
  sub  = paste("Nodes:", length(nodes(tan_bn)),
               "| Arcs:", nrow(arcs(tan_bn))),
  shape = "rectangle",
  fontsize = 12
)


# ARC STRENGTH ANALYSIS (DESCRIPTIVE)


library(bnlearn)
library(Rgraphviz)


#Compute arc strengths using Mutual Information

tan_strength <- arc.strength(
  tan_bn,
  data = model_data,
  criterion = "mi"
)

cat("\nArc strength summary:\n")
print(summary(tan_strength$strength))


# Remove zero-strength arcs 

tan_strength_nz <- tan_strength[tan_strength$strength > 0, ]

# --------------------------------------------
# Identify strong arcs (top 25%)
# --------------------------------------------
threshold <- quantile(tan_strength_nz$strength, 0.75)
strong_arcs <- tan_strength_nz[tan_strength_nz$strength >= threshold, ]

# Fallback if too few arcs
if (nrow(strong_arcs) == 0) {
  threshold <- quantile(tan_strength_nz$strength, 0.50)
  strong_arcs <- tan_strength_nz[tan_strength_nz$strength >= threshold, ]
}

# --------------------------------------------
# Prepare arc matrix for highlighting
# --------------------------------------------
strong_arc_matrix <- as.matrix(strong_arcs[, c("from", "to")])

cat("\nNumber of strong arcs highlighted:", nrow(strong_arc_matrix), "\n")

# --------------------------------------------
# Plot TAN with highlighted strong arcs
# --------------------------------------------
graphviz.plot(
  tan_bn,
  layout = "dot",
  sub  = paste(
    "Highlighted arcs: High mutual information dependencies",
    "(threshold ≥", round(threshold, 3), ")"
  ),
  shape = "rectangle",
  fontsize = 12,
  highlight = list(
    arcs = strong_arc_matrix,  # from–to matrix
    col  = "red",              # MUST be single color
    lwd  = 2                   # MUST be single line width
  )
)





# Multicollinearity check using VIF

# Select only numeric variables used in the correlation heatmap
vif_data <- df %>%
  select(all_of(numeric_cols)) %>%
  na.omit()


str(vif_data)

# Function to compute VIF manually
compute_vif <- function(data) {
  vif_values <- sapply(names(data), function(var) {
    
    # Response = current variable
    y <- data[[var]]
    
    # Predictors = all other variables
    x <- data[, setdiff(names(data), var), drop = FALSE]
    
    # Fit regression model
    model <- lm(y ~ ., data = x)
    
    # Get R-squared
    r2 <- summary(model)$r.squared
    
    # Compute VIF
    vif <- 1 / (1 - r2)
    return(vif)
  })
  
  data.frame(
    Variable = names(vif_values),
    VIF = round(as.numeric(vif_values), 3),
    Tolerance = round(1 / as.numeric(vif_values), 3)
  )
}

# Run VIF calculation
vif_results <- compute_vif(vif_data)

# Print results
cat("\nVariance Inflation Factor (VIF) Results:\n")
print(vif_results)

# save table
write_csv(vif_results, "VIF_results.csv")


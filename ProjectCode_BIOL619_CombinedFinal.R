# Importing Libraries

library(haven)        # read_xpt
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)    # combine plots into one figure
library(broom)        # tidy model output
library(randomForest) # random forest models
library(cluster)      # silhouette
library(mclust)       # adjustedRandIndex for cluster stability
library(gtsummary)    # cluster comparison table
library(gt)

set.seed(123)  # so the results are the same every time

##############################################################
# Configuring color-blind, publishing appropriate figures

# Color-blind-friendly colors (Okabe-Ito palette)
sex_colors   <- c("Male" = "#0072B2", "Female" = "#E69F00")
race_colors  <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")
model_colors <- c("Linear (demographics)" = "#0072B2",
                  "Linear (full)"         = "#E69F00",
                  "Random forest (full)"  = "#009E73")
cluster_colors <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
                    "#56B4E9", "#D55E00", "#F0E442", "#999999")

# One theme for every figure
theme_set(theme_minimal(base_size = 12))
theme_update(strip.text = element_text(face = "bold"),
             plot.tag = element_text(face = "bold"))

# Folder for saved figures
dir.create("figures", showWarnings = FALSE)


#################################################################
# PART 1: LOAD DATA

demographics <- read_xpt("DEMO_J.xpt")
blood_data   <- read_xpt("CBC_J.xpt")
diabetes     <- read_xpt("DIQ_J.xpt")
smoking      <- read_xpt("SMQRTU_J.xpt")
medical      <- read_xpt("MCQ_J.xpt")
weight       <- read_xpt("WHQ_J.xpt")
crp          <- read_xpt("HSCRP_J.xpt")


#################################################################
# PART 2: PRELIMINARY DISTRIBUTIONS (FIGURE 1)

# combine using SEQN (patient identifier)
nhanes <- inner_join(demographics, blood_data, by = "SEQN")

# selecting relevant columns
nhanes_selected <- nhanes %>%
  select(
    SEQN,
    RIDAGEYR,
    RIAGENDR,
    RIDRETH3,
    DMDHHSIZ,
    LBDBANO,
    LBDEONO,
    LBDLYMNO,
    LBDMONO,
    LBDNENO,
    LBXHGB,
    LBXRBCSI,
    LBXPLTSI,
    LBXWBCSI)

# Add readable demographic labels
nhanes_selected <- nhanes_selected %>%
  mutate(
    Sex = factor(RIAGENDR,
                 levels = c(1, 2),
                 labels = c("Male", "Female")),
    Race = factor(
      RIDRETH3,
      levels = c(1, 2, 3, 4, 6, 7),
      labels = c("Mexican American",
                 "Other Hispanic",
                 "Non-Hispanic White",
                 "Non-Hispanic Black",
                 "Non-Hispanic Asian",
                 "Other / Multiracial")
    )
  )

# Summary statistics for each blood measurement
summary(nhanes_selected)

# Reshape the blood measurements into long format (removing NA values)
blood_long <- nhanes_selected %>%
  select(
    LBDBANO, LBDEONO, LBDLYMNO,
    LBDMONO, LBDNENO, LBXHGB,
    LBXRBCSI, LBXPLTSI, LBXWBCSI
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Measurement",
    values_to = "Value"
  ) %>%
  filter(!is.na(Value))

# Remove outliers separately for each measurement using the 1.5*IQR rule
blood_long <- blood_long %>%
  group_by(Measurement) %>%
  mutate(
    Q1 = quantile(Value, 0.25),
    Q3 = quantile(Value, 0.75),
    IQR_value = Q3 - Q1
  ) %>%
  filter(
    Value >= Q1 - 1.5 * IQR_value,
    Value <= Q3 + 1.5 * IQR_value
  ) %>%
  ungroup()

# Create descriptive labels (and put them in a sensible order for the plot)
blood_long <- blood_long %>%
  mutate(
    Measurement = recode(
      Measurement,
      LBDBANO = "Basophils",
      LBDEONO = "Eosinophils",
      LBDLYMNO = "Lymphocytes",
      LBDMONO = "Monocytes",
      LBDNENO = "Neutrophils",
      LBXHGB = "Hemoglobin",
      LBXRBCSI = "Red Blood Cells",
      LBXPLTSI = "Platelets",
      LBXWBCSI = "Total White Blood Cells"
    ),
    Measurement = factor(Measurement,
                         levels = c("Total White Blood Cells", "Neutrophils",
                                    "Lymphocytes", "Monocytes", "Eosinophils",
                                    "Basophils", "Red Blood Cells",
                                    "Hemoglobin", "Platelets"))
  )

# FIGURE 1: distributions after outlier removal
fig1 <- ggplot(blood_long, aes(x = Value)) +
  geom_histogram(bins = 35, fill = "#0072B2", color = "white", linewidth = 0.2) +
  facet_wrap(~Measurement, scales = "free", ncol = 3) +
  labs(x = "Measured value (units vary by measurement)",
       y = "Number of participants")

fig1
#ggsave("figures/figure1_distributions.png", fig1, width = 8, height = 7, dpi = 300)


#####################################################################
# PART 3: PREPARE THE ANALYSIS DATA
# adding smoking, BMI, CRP, and chronic disease info

# Smoking: SMQ681 = smoked tobacco in the last 5 days (1 = yes, 2 = no)
smoking_small <- smoking %>%
  select(SEQN, SMQ681) %>%
  mutate(Smoker = factor(SMQ681,
                         levels = c(2, 1),
                         labels = c("No", "Yes")))   # 7 and 9 become NA automatically

# BMI from self-reported height (inches) and weight (pounds)
# 7777 and 9999 mean "refused" or "don't know", so those are set to NA
weight_small <- weight %>%
  select(SEQN, WHD010, WHD020) %>%
  mutate(
    height_in = ifelse(WHD010 %in% c(7777, 9999), NA, WHD010),
    weight_lb = ifelse(WHD020 %in% c(7777, 9999), NA, WHD020),
    BMI = 703 * weight_lb / (height_in^2),
    BMI = ifelse(BMI < 10 | BMI > 80, NA, BMI)   # drop impossible BMIs
  ) %>%
  select(SEQN, BMI)

# CRP (mg/L). It is very right skewed so I use the log
crp_small <- crp %>%
  select(SEQN, CRP = LBXHSCRP) %>%
  mutate(log_CRP = log(CRP))

# Chronic conditions: count how many "yes" answers (1 = yes)
# MCQ010 asthma, MCQ160B heart failure, MCQ160C coronary heart disease,
# MCQ160E heart attack, MCQ160F stroke, MCQ160O COPD, MCQ220 cancer, DIQ010 diabetes
conditions <- medical %>%
  select(SEQN, MCQ010, MCQ160B, MCQ160C, MCQ160E, MCQ160F, MCQ160O, MCQ220) %>%
  left_join(select(diabetes, SEQN, DIQ010), by = "SEQN") %>%
  mutate(
    Chronic_Count = rowSums(
      across(c(MCQ010, MCQ160B, MCQ160C, MCQ160E, MCQ160F, MCQ160O, MCQ220, DIQ010),
             ~ .x == 1),
      na.rm = TRUE),
    Any_Chronic = factor(ifelse(Chronic_Count > 0, "Yes", "No"),
                         levels = c("No", "Yes"))
  ) %>%
  select(SEQN, Chronic_Count, Any_Chronic)

# Merge everything together by SEQN and give the columns shorter names
nhanes_all <- nhanes_selected %>%
  left_join(smoking_small, by = "SEQN") %>%
  left_join(weight_small,  by = "SEQN") %>%
  left_join(crp_small,     by = "SEQN") %>%
  left_join(conditions,    by = "SEQN") %>%
  rename(
    Age = RIDAGEYR,
    Basophils = LBDBANO,
    Eosinophils = LBDEONO,
    Lymphocytes = LBDLYMNO,
    Monocytes = LBDMONO,
    Neutrophils = LBDNENO,
    Hemoglobin = LBXHGB,
    RBC = LBXRBCSI,
    Platelets = LBXPLTSI,
    WBC = LBXWBCSI
  )

# Smoking and weight questions are only asked of older participants,
# and kids have very different blood counts, so I keep adults only.
min_age <- 18
nhanes_all <- nhanes_all %>% filter(Age >= min_age)

# The blood measurements used in the rest of the analysis
blood_vars <- c("WBC", "Neutrophils", "Lymphocytes", "Monocytes", "Eosinophils",
                "Basophils", "RBC", "Hemoglobin", "Platelets")

# Remove anyone with at least one outlier blood measurement (1.5*IQR rule)
outlier_ids <- nhanes_all %>%
  select(SEQN, all_of(blood_vars)) %>%
  pivot_longer(cols = all_of(blood_vars),
               names_to = "Measurement",
               values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  group_by(Measurement) %>%
  mutate(
    Q1 = quantile(Value, 0.25),
    Q3 = quantile(Value, 0.75),
    IQR_value = Q3 - Q1
  ) %>%
  filter(Value < Q1 - 1.5 * IQR_value | Value > Q3 + 1.5 * IQR_value) %>%
  pull(SEQN) %>%
  unique()

nhanes_all <- nhanes_all %>% filter(!SEQN %in% outlier_ids)

cat("Participants removed:", length(outlier_ids), "\n")

cat("Participants remaining:", nrow(nhanes_all), "\n")

# Check missingness for each variable
colSums(is.na(nhanes_all))

#########################################################################
# PART 4: EXPLORATORY ANALYSIS (FIGURES 2 and 3)

# One long dataset used for all the exploratory plots
blood_long_all <- nhanes_all %>%
  select(Sex, Race, Age, all_of(blood_vars)) %>%
  pivot_longer(cols = all_of(blood_vars),
               names_to = "Measurement",
               values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  mutate(Measurement = factor(Measurement, levels = blood_vars))

# A. Blood measurements by sex
p_sex <- ggplot(blood_long_all, aes(x = Sex, y = Value, fill = Sex)) +
  geom_violin() +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = sex_colors) +
  facet_wrap(~Measurement, scales = "free_y", ncol = 5) +
  labs(x = NULL, y = "Value") +
  theme(legend.position = "none")

# B. Blood measurements by race/ethnicity
p_race <- ggplot(blood_long_all, aes(x = Race, y = Value, fill = Race)) +
  geom_boxplot(outlier.size = 0.3) +
  scale_fill_manual(values = race_colors) +
  facet_wrap(~Measurement, scales = "free_y", ncol = 5) +
  labs(x = NULL, y = "Value", fill = "Race/Ethnicity") +
  theme(axis.text.x = element_blank(),
        legend.position = "bottom")

# FIGURE 2: combine the two plots
fig2 <- p_sex / p_race +
  plot_annotation(tag_levels = "A")

fig2
#ggsave("figures/figure2_demographic_patterns.png", fig2, width = 11, height = 12, dpi = 300)

# FIGURE 3: correlation heatmap of the blood measurements
# (Spearman because many of the variables are skewed)
cor_matrix <- cor(nhanes_all[, blood_vars], use = "pairwise.complete.obs",
                  method = "spearman")

cor_long <- as.data.frame(as.table(cor_matrix))
names(cor_long) <- c("Var1", "Var2", "Correlation")

fig3 <- ggplot(cor_long, aes(x = Var1, y = Var2, fill = Correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Correlation, 2)), size = 3) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Spearman\ncorrelation") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())

fig3
#ggsave("figures/figure3_correlation.png", fig3, width = 7, height = 6, dpi = 300)


#########################################################################
# PART 5: AIM 1 (VARIATION IN BLOOD MEASUREMENTS)

outcomes <- c("WBC", "Neutrophils", "Hemoglobin", "RBC", "Platelets",
              "Eosinophils", "Basophils")

# Only keep people with no missing values in the predictors and outcomes
# so every model uses exactly the same people
model_data <- nhanes_all %>%
  select(all_of(outcomes), Age, Sex, Race, Smoker, BMI, log_CRP) %>%
  na.omit()

nrow(model_data)

# Train / test split (70% / 30%)
train_rows <- sample(1:nrow(model_data), size = 0.7 * nrow(model_data))
train <- model_data[train_rows, ]
test  <- model_data[-train_rows, ]

# Helper functions for model performance
rmse <- function(actual, predicted) {
  sqrt(mean((actual - predicted)^2))
}
r_squared <- function(actual, predicted) {
  1 - sum((actual - predicted)^2) / sum((actual - mean(actual))^2)
}

# Empty tables to fill in inside the loop
performance  <- data.frame()   # test set RMSE and R2
nested_tests <- data.frame()   # R2 change from demographics only to full model
coef_table   <- data.frame()   # coefficients from the full linear models

for (y in outcomes) {
  
  # Model formulas
  f_demo <- as.formula(paste(y, "~ Age + Sex + Race"))
  f_full <- as.formula(paste(y, "~ Age + Sex + Race + Smoker + BMI + log_CRP"))
  
  # Nested linear models on the training data
  lm_demo <- lm(f_demo, data = train)
  lm_full <- lm(f_full, data = train)
  
  # How much extra R2 do smoking, BMI and CRP add? (F-test compares the models)
  f_test <- anova(lm_demo, lm_full)
  nested_tests <- rbind(nested_tests, data.frame(
    Outcome = y,
    R2_Demographics = summary(lm_demo)$r.squared,
    R2_Full = summary(lm_full)$r.squared,
    R2_Added = summary(lm_full)$r.squared - summary(lm_demo)$r.squared,
    F_test_p_value = f_test$`Pr(>F)`[2]
  ))
  
  # Save coefficients from both linear models
  coef_table <- bind_rows(
    coef_table,
    tidy(lm_demo) %>% mutate(Outcome = y, Model = "Reduced"),
    tidy(lm_full) %>% mutate(Outcome = y, Model = "Full")
  )
  
  # Random forest on the training data (full predictor set)
  rf_full <- randomForest(f_full, data = train, ntree = 200)
  
  # Predict on the test data
  pred_lm_demo <- predict(lm_demo, newdata = test)
  pred_lm_full <- predict(lm_full, newdata = test)
  pred_rf      <- predict(rf_full, newdata = test)
  
  performance <- rbind(performance, data.frame(
    Outcome = y,
    Model = c("Linear (demographics)", "Linear (full)", "Random forest (full)"),
    RMSE = c(rmse(test[[y]], pred_lm_demo),
             rmse(test[[y]], pred_lm_full),
             rmse(test[[y]], pred_rf)),
    R2 = c(r_squared(test[[y]], pred_lm_demo),
           r_squared(test[[y]], pred_lm_full),
           r_squared(test[[y]], pred_rf))
  ))
}

# Keep the outcomes in the order we want on the plots
performance$Outcome <- factor(performance$Outcome, levels = outcomes)

# TABLE 2: how much R2 do smoking, BMI and CRP add?
table2 <- nested_tests %>%
  mutate(F_test_p_value = signif(F_test_p_value, 2),
         across(c(R2_Demographics, R2_Full, R2_Added), ~ round(.x, 3)))
table2

coef_table %>%
  filter(Outcome %in% c("Hemoglobin", "RBC"))

# How much R2 does each variable add to the full model? (hemoglobin and RBC only)
# Method: drop one variable at a time and see how much R2 is lost
h1a_outcomes <- c("Hemoglobin", "RBC")
predictors <- c("Age", "Sex", "Race", "Smoker", "BMI", "log_CRP")

r2_added <- data.frame()

for (y in h1a_outcomes) {
  
  # R2 of the full model
  r2_full <- summary(lm(reformulate(predictors, y), data = train))$r.squared
  
  for (p in predictors) {
    
    # R2 of the model without this one variable
    r2_without <- summary(lm(reformulate(setdiff(predictors, p), y), data = train))$r.squared
    
    r2_added <- rbind(r2_added, data.frame(
      Outcome = y,
      Predictor = p,
      R2_Added = r2_full - r2_without
    ))
  }
}

# One row per outcome, one column per predictor
table_r2_added <- r2_added %>%
  pivot_wider(names_from = Predictor, values_from = R2_Added) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

table_r2_added

# A. Test-set R-squared
p_r2 <- ggplot(performance, aes(x = Outcome, y = R2, fill = Model)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 0) +
  scale_fill_manual(values = model_colors) +
  labs(x = NULL, y = "Test-set R-squared")

# B. Test-set RMSE
p_rmse <- ggplot(performance, aes(x = Model, y = RMSE, fill = Model)) +
  geom_col() +
  scale_fill_manual(values = model_colors) +
  facet_wrap(~Outcome, scales = "free_y", ncol = 7) +
  labs(x = NULL, y = "Test-set RMSE") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

# FIGURE 4: combine the three plots
fig4 <- ((p_r2) / p_rmse) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")

fig4
#ggsave("figures/figure4_aim1_models.png", fig4, width = 12, height = 8, dpi = 300)

# Random forest variable importance for WBC (example outcome)
rf_wbc <- randomForest(WBC ~ Age + Sex + Race + Smoker + BMI + log_CRP,
                       data = train, ntree = 200, importance = TRUE)

rf_importancewbc <- data.frame(
  Variable = rownames(importance(rf_wbc)),
  Importance = importance(rf_wbc)[, "IncNodePurity"]
)

# Random forest variable importance for Neutrophils
rf_neutrophils <- randomForest(
  Neutrophils ~ Age + Sex + Race + Smoker + BMI + log_CRP,
  data = train, ntree = 200, importance = TRUE
)

rf_importanceneu <- data.frame(
  Variable = rownames(importance(rf_neutrophils)),
  Importance = importance(rf_neutrophils)[, "IncNodePurity"]
)

# Random forest variable importance (WBC)
p_importance_wbc <- ggplot(rf_importancewbc,
                       aes(x = reorder(Variable, Importance), y = Importance)) +
  geom_col(fill = "#009E73") +
  coord_flip() +
  labs(x = NULL, y = NULL, title = 'White Blood Cells')

# Random forest variable importance (neutrophils)
p_importance_neu <- ggplot(rf_importanceneu,
                           aes(x = reorder(Variable, Importance), y = Importance)) +
  geom_col(fill = "#009E73") +
  coord_flip() +
  labs(x = NULL, y = "Increase in node purity", title = 'Neutrophils')

# FIGURE 5: combine the three plots
fig5 <- p_importance_wbc / p_importance_neu +
  plot_layout(guides = "collect") +
  theme(legend.position = "bottom")

fig5
#ggsave("figures/figure5_aim1_WBC_NEU.png", fig5, width = 12, height = 8, dpi = 800)

################################################################
# PART 6: AIM 2 (CLUSTERING CBC PROFILES)

# Keep participants with complete CBC measurements
# (Note: total WBC is roughly the sum of the five differential counts)
cluster_data <- nhanes_all %>%
  select(SEQN, all_of(blood_vars)) %>%
  na.omit()

nrow(cluster_data)

# Standardize the blood measurements so they are on the same scale
blood_scaled <- scale(cluster_data[, blood_vars])

# Choosing the number of clusters using silhouette scores
# (higher = better separated clusters)
blood_dist <- dist(blood_scaled)   # calculate the distances once
silhouette_scores <- data.frame()

for (k in 2:12) {
  km <- kmeans(blood_scaled, centers = k, nstart = 25)
  sil <- silhouette(km$cluster, blood_dist)
  silhouette_scores <- rbind(silhouette_scores, data.frame(
    Clusters = k,
    Silhouette = mean(sil[, "sil_width"])
  ))
}

# Use the k with the highest silhouette score
best_k <- silhouette_scores$Clusters[which.max(silhouette_scores$Silhouette)]
best_k

# Final k-means model
final_km <- kmeans(blood_scaled, centers = best_k, nstart = 25)

table(final_km$cluster)

# PCA so the clusters can be drawn in two dimensions
pca_result <- prcomp(blood_scaled)
pca_variance <- round(summary(pca_result)$importance[2, 1:2] * 100, 1)

# One dataset with blood data, clusters, PCA coordinates and participant info
cluster_results <- cluster_data %>%
  mutate(
    Cluster = factor(final_km$cluster),
    PC1 = pca_result$x[, 1],
    PC2 = pca_result$x[, 2]
  ) %>%
  left_join(
    nhanes_all %>% select(SEQN, Age, Sex, Race, BMI, CRP, log_CRP, Smoker, Any_Chronic),
    by = "SEQN"
  )

# Cluster stability
# Repeat 50 times: cluster a random 80% of participants and compare to the
# original clusters using the adjusted Rand index (1 = identical, 0 = random)
n_reps <- 50
ari_values <- numeric(n_reps)

for (i in 1:n_reps) {
  sample_rows <- sample(1:nrow(blood_scaled), size = 0.8 * nrow(blood_scaled))
  sample_km <- kmeans(blood_scaled[sample_rows, ], centers = best_k, nstart = 10)
  ari_values[i] <- adjustedRandIndex(final_km$cluster[sample_rows], sample_km$cluster)
}

mean(ari_values)
sd(ari_values)

# Figure 6: choosing k, cluster visualization, and cluster profiles
# A. Silhouette scores
p_silhouette <- ggplot(silhouette_scores, aes(x = Clusters, y = Silhouette)) +
  geom_line(color = "grey40") +
  geom_point(size = 2.5, color = "#0072B2") +
  geom_point(data = filter(silhouette_scores, Clusters == best_k),
             size = 4, color = "#D55E00") +
  scale_x_continuous(breaks = 2:12) +
  labs(x = "Number of clusters", y = "Average silhouette width")

# B. Clusters on the first two principal components
p_pca <- ggplot(cluster_results, aes(x = PC1, y = PC2, color = Cluster)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = cluster_colors) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 3))) +
  labs(x = paste0("PC1 (", pca_variance[1], "% of variance)"),
       y = paste0("PC2 (", pca_variance[2], "% of variance)"))

# C. Average standardized blood measurements in each cluster
cluster_means_long <- as.data.frame(blood_scaled) %>%
  mutate(Cluster = cluster_results$Cluster) %>%
  group_by(Cluster) %>%
  summarise(across(all_of(blood_vars), mean)) %>%
  pivot_longer(cols = all_of(blood_vars),
               names_to = "Measurement",
               values_to = "Mean_Value") %>%
  mutate(Measurement = factor(Measurement, levels = blood_vars))

p_cluster_heatmap <- ggplot(cluster_means_long,
                            aes(x = Measurement, y = Cluster, fill = Mean_Value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Mean_Value, 2)), size = 3.5) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00",
                       midpoint = 0, name = "Mean\n(z-score)") +
  labs(x = NULL, y = "Cluster") +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

# FIGURE 6: combine the three plots
fig6 <- ((p_silhouette | p_pca) / p_cluster_heatmap) +
  plot_annotation(tag_levels = "A")

fig6
#ggsave("figures/figure6_clustering.png", fig6, width = 11, height = 9, dpi = 300)


#####################################################################
# PART 7: COMPARING CLUSTERS (TABLE 3 and FIGURE 7)

# TABLE 3: participant characteristics by cluster
# (median and IQR for numbers, Kruskal-Wallis test; counts and chi-square test for categories)
table3 <- cluster_results %>%
  tbl_summary(
    by = Cluster,
    include = c(Age, BMI, log_CRP, Sex, Race, Smoker, Any_Chronic),
    label = list(log_CRP ~ "log CRP (mg/L)",
                 Any_Chronic ~ "Any chronic condition"),
    statistic = list(
      all_continuous() ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = all_continuous() ~ 1,
    missing = "no"
  ) %>%
  add_p(
    test = list(
      all_continuous() ~ "kruskal.test",
      all_categorical() ~ "chisq.test"
    )
  ) %>%
  bold_labels()

table3

table3 %>%
  as_gt() %>%
  gt::gtsave("Table3_Characteristics.png")
# FIGURE 7: how clusters differ in participant characteristics
# A. PCA colored by sex
p_pca_sex <- ggplot(cluster_results, aes(x = PC1, y = PC2, color = Sex)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = sex_colors) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 3))) +
  labs(x = "PC1", y = "PC2")

# B. Race/ethnicity makeup of each cluster
p_race_cluster <- ggplot(cluster_results, aes(x = Cluster, fill = Race)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = race_colors) +
  labs(x = "Cluster", y = "Proportion", fill = "Race/Ethnicity")

# C. BMI in each cluster
p_bmi <- ggplot(filter(cluster_results, !is.na(BMI)),
                aes(x = Cluster, y = BMI, fill = Cluster)) +
  geom_violin() +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = cluster_colors) +
  labs(x = "Cluster", y = "BMI (kg/m²)") +
  theme(legend.position = "none")

# D. log CRP in each cluster
p_crp <- ggplot(filter(cluster_results, !is.na(log_CRP)),
                aes(x = Cluster, y = log_CRP, fill = Cluster)) +
  geom_violin() +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = cluster_colors) +
  labs(x = "Cluster", y = "log CRP (mg/L)") +
  theme(legend.position = "none")

# FIGURE 7: combine the four plots
fig7 <- ((p_pca_sex | p_race_cluster) / (p_bmi | p_crp)) +
  plot_annotation(tag_levels = "A")

fig7
#ggsave("figures/figure7_cluster_characteristics.png", fig7, width = 10, height = 8, dpi = 300)

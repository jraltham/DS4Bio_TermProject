

library(haven)
library(ggplot2)
library(dplyr)
library(tidyr)

# loading data in
demographics <- read_xpt("DEMO_J.xpt")
blood_data <- read_xpt("CBC_J.xpt")
diabetes <- read_xpt("DIQ_J.xpt")
smoking <- read_xpt("SMQRTU_J.xpt")
medical <- read_xpt("MCQ_J.xpt")
weight <- read_xpt("WHQ_J.xpt")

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

# Select blood measurements and reshape into long format (removing rows with NA values)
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
    Q1 = quantile(Value, 0.25, na.rm = TRUE),
    Q3 = quantile(Value, 0.75, na.rm = TRUE),
    IQR = Q3 - Q1,
    Lower_Bound = Q1 - 1.5 * IQR,
    Upper_Bound = Q3 + 1.5 * IQR
  ) %>%
  filter(
    Value >= Lower_Bound,
    Value <= Upper_Bound
  ) %>%
  ungroup()

# Create descriptive labels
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
    )
  )

# Plot distributions after outlier removal
ggplot(blood_long, aes(x = Value)) +
  geom_histogram(
    bins = 35,
    fill = "steelblue",
    color = "black"
  ) +
  facet_wrap(
    ~Measurement,
    scales = "free",
    ncol = 3
  ) +
  labs(
    title = "Distribution of Blood Cell Measurements",
    x = "Measured Value (units vary by measurement)",
    y = "Number of Participants"
  ) +
  theme_minimal()


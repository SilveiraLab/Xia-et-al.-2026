
#1) LCMM PIPELINE
# Input:    DF_ALSPAC in long format
# Outcome:  IM_FACTOR (immune-metabolic factor score; PC extraction detailed
#           in manuscript Methods)
# Covariate: BMI_std (standardized BMI)
# Subject ID: UIDc2 — numeric 1:1 recoding of UIDc to satisfy lcmm() subject-ID
#             requirements; mapping is fixed and unique for all participants
#
# Class Enumeration: 1 to 6 classes
# Time Specifications: Linear (degree = 1) and Quadratic (degree = 2)
# Following Proust-Lima et al.
# Repeated starts for LCMMs:
# For models with ng > 1, estimation was repeated from multiple initial values
# because latent class solutions can depend on starting values and may otherwise
# converge to local maxima. The repository script presents the model specification
# for a single run; in the primary analysis, multiple runs were launched manually
# using random draws from the asymptotic distribution of the 1-class model (random(m1)).
#model fit statistics were reviewed manually before selecting
# the final solution.
# ==============================================================================
library(lcmm)      # Latent class mixed models (Proust-Lima et al.)
library(VGAM)      # Vector generalized linear models; multinomial regression
library(survey)    # Complex survey design and IPW-weighted regression
library(svyVGAM)   # Survey-weighted VGLM (svy_vglm)
library(boot)      # Bootstrap resampling
library(nnet)      # Multinomial logistic regression (multinom) for mediation
library(dplyr)     # Data manipulation
# ==============================================================================
# PART A: LINEAR SPECIFICATION (degree = 1)
# ==============================================================================

# 1-Class Linear Model (Baseline)
m1_lin <- lcmm(IM_FACTOR ~ poly(time, degree = 1, raw = TRUE) + BMI_std, 
               random = ~ time, 
               subject = 'UIDc2', 
               maxiter = 5000,
               data = DF_ALSPAC)
summary(m1_lin)
# 2-Class Linear Model
m2_lin <- lcmm(IM_FACTOR ~ poly(time, degree = 1, raw = TRUE) + BMI_std, 
               random = ~ time,        
               mixture = ~ poly(time, degree = 1, raw = TRUE) + BMI_std,        
               subject = 'UIDc2', 
               ng = 2,                                 
               nproc = 8, 
               B = random(m1_lin),
               maxiter = 5000,
               data = DF_ALSPAC)
summary(m2_lin)
postprob(m2_lin)
# 3-Class Linear Model
m3_lin <- lcmm(IM_FACTOR ~ poly(time, degree = 1, raw = TRUE) + BMI_std, 
               random = ~ time,        
               mixture = ~ poly(time, degree = 1, raw = TRUE) + BMI_std,        
               subject = 'UIDc2', 
               ng = 3,                                 
               nproc = 8, 
               B = random(m1_lin),
               maxiter = 5000,
               data = DF_ALSPAC)
summary(m3_lin)
postprob(m3_lin)
# 4-Class Linear Model
m4_lin <- lcmm(IM_FACTOR ~ poly(time, degree = 1, raw = TRUE) + BMI_std, 
               random = ~ time,        
               mixture = ~ poly(time, degree = 1, raw = TRUE) + BMI_std,        
               subject = 'UIDc2', 
               ng = 4,                                 
               nproc = 8, 
               #convB = 1e-04,default covergence criteria
               #convL = 1e-04,default covergence criteria
               #convG = 1e-04,default covergence criteria
               B = random(m1_lin),
               maxiter = 5000,
               data = DF_ALSPAC)
summary(m4_lin)
postprob(m4_lin)
# 5-Class Linear Model
m5_lin <- lcmm(IM_FACTOR ~ poly(time, degree = 1, raw = TRUE) + BMI_std, 
               random = ~ time,        
               mixture = ~ poly(time, degree = 1, raw = TRUE) + BMI_std,        
               subject = 'UIDc2', 
               ng = 5,                                 
               nproc = 8, 
               #convB = 1e-04,default covergence criteria
               #convL = 1e-04,default covergence criteria
               #convG = 1e-04,default covergence criteria
               B = random(m1_lin),
               maxiter = 5000,
               data = DF_ALSPAC)
summary(m5_lin)
postprob(m5_lin)
# 6-Class Linear Model
m6_lin <- lcmm(IM_FACTOR ~ poly(time, degree = 1, raw = TRUE) + BMI_std, 
               random = ~ time,        
               mixture = ~ poly(time, degree = 1, raw = TRUE) + BMI_std,        
               subject = 'UIDc2', 
               ng = 6,                                 
               nproc = 8, 
               #convB = 1e-04,default covergence criteria
               #convL = 1e-04,default covergence criteria
               #convG = 1e-04,default covergence criteria
               B = random(m1_lin),
               maxiter = 5000, # Could Increase iterations for complex model
               data = DF_ALSPAC)
summary(m6_lin)
postprob(m6_lin)
# ==============================================================================
# PART B: QUADRATIC SPECIFICATION (degree = 2)
# ==============================================================================

# 1-Class Quadratic Model (Baseline)
m1_quad <- lcmm(IM_FACTOR ~ poly(time, degree = 2, raw = TRUE) + BMI_std, 
                random = ~ time, 
                subject = 'UIDc2', 
                maxiter = 5000,
                data = DF_ALSPAC)
summary(m1_quad)
# 2-Class Quadratic Model
m2_quad <- lcmm(IM_FACTOR ~ poly(time, degree = 2, raw = TRUE) + BMI_std, 
                random = ~ time,        
                mixture = ~ poly(time, degree = 2, raw = TRUE) + BMI_std,        
                subject = 'UIDc2', 
                ng = 2,                                 
                nproc = 8, 
                B = random(m1_quad),
                maxiter = 5000,
                data = DF_ALSPAC)
summary(m2_quad)
postprob(m2_quad)
# 3-Class Quadratic Model
m3_quad <- lcmm(IM_FACTOR ~ poly(time, degree = 2, raw = TRUE) + BMI_std, 
                random = ~ time,        
                mixture = ~ poly(time, degree = 2, raw = TRUE) + BMI_std,        
                subject = 'UIDc2', 
                ng = 3,                                 
                nproc = 8, 
                B = random(m1_quad),
                maxiter = 5000,
                data = DF_ALSPAC)
summary(m3_quad)
postprob(m3_quad)
# 4-Class Quadratic Model
m4_quad <- lcmm(IM_FACTOR ~ poly(time, degree = 2, raw = TRUE) + BMI_std, 
                random = ~ time,        
                mixture = ~ poly(time, degree = 2, raw = TRUE) + BMI_std,        
                subject = 'UIDc2', 
                ng = 4,                                 
                nproc = 8, 
                B = random(m1_quad),
                maxiter = 5000,
                data = DF_ALSPAC)
summary(m4_quad)
postprob(m4_quad)
# 5-Class Quadratic Model
m5_quad <- lcmm(IM_FACTOR ~ poly(time, degree = 2, raw = TRUE) + BMI_std, 
                random = ~ time,        
                mixture = ~ poly(time, degree = 2, raw = TRUE) + BMI_std,        
                subject = 'UIDc2', 
                ng = 5,                                 
                nproc = 8, 
                B = random(m1_quad),
                maxiter = 5000,
                data = DF_ALSPAC)
summary(m5_quad)
postprob(m5_quad)
# 6-Class Quadratic Model
m6_quad <- lcmm(IM_FACTOR ~ poly(time, degree = 2, raw = TRUE) + BMI_std, 
                random = ~ time,        
                mixture = ~ poly(time, degree = 2, raw = TRUE) + BMI_std,        
                subject = 'UIDc2', 
                ng = 6,                                 
                nproc = 8, 
                B = random(m1_quad),
                maxiter = 8000, # Increased iterations for complex model
                data = DF_ALSPAC)
summary(m6_quad)
postprob(m6_quad)
# Entropy Calculation
# Following Asparouhov & Muthen (2018)
# ==============================================================================
post_probs <- postprob(m4_quad)
prob_matrix <- t(post_probs[[2]])  # Subjects as rows, classes as columns
N <- nrow(prob_matrix)
K <- ncol(prob_matrix)
entropy <- 1 + (1 / (N * log(K))) * sum(prob_matrix * log(prob_matrix + 1e-30))
print(entropy)
# ==============================================================================
# Assign Trajectory Classes and Merge to Long and Wide Data
# ==============================================================================
# Extract class assignments from the selected model (4-class quadratic)
class_assignments <- data.frame(
  UIDc2 = as.character(m4_quad$pprob$UIDc2),
  Group = m4_quad$pprob$class
)
# Merge into long-format data (for trajectory plotting)
DF_ALSPAC$UIDc2 <- as.character(DF_ALSPAC$UIDc2)
DF_ALSPAC <- DF_ALSPAC %>%
  left_join(class_assignments, by = "UIDc2") %>%
  mutate(Group = as.factor(Group),
         time = as.numeric(time))
# Merge into wide-format data (for regression models)
# analytic_dataframe is the wide-format dataset used for all outcome analyses
analytic_dataframe <- original_wide_dataframe %>%
  left_join(
    DF_ALSPAC %>% distinct(UIDc, .keep_all = TRUE) %>% select(UIDc, Group),
    by = "UIDc"
  )
# ==============================================================================
# 2)MAIN ANALYSIS: IPW-Weighted Multinomial Regression
# Outcome: Immune-Metabolic Trajectory Group
# Exposure: Birthweight_Ratio
# ==============================================================================
library(VGAM)
library(survey)
library(svyVGAM)
# ------------------------------------------------------------------------------
# 1. Calculate IPW Attrition Weights
# ------------------------------------------------------------------------------
model_vars <- c("Group", "Birthweight_Ratio", "Sex_Factor",
                "cumulative_family_adversity_index_postnatal")
analytic_dataframe$responded_main <- ifelse(
  complete.cases(analytic_dataframe[, model_vars]), 1, 0
)
response_model_main <- glm(
  responded_main ~ factor(Sex_Factor) + prenatal_socioeconomic + Maternal_age + raw_birthweight,
  family = binomial(link = "logit"),
  data = analytic_dataframe,
  na.action = na.exclude
)
analytic_dataframe$prob_response_main <- predict(response_model_main, type = "response")
marginal_prob_main <- mean(analytic_dataframe$responded_main, na.rm = TRUE)
analytic_dataframe$ip_weight_stab_main <- marginal_prob_main / analytic_dataframe$prob_response_main
summary(analytic_dataframe$ip_weight_stab_main)#check weight spread
# ------------------------------------------------------------------------------
# 2. Prepare Clean Data and Survey Design
# ------------------------------------------------------------------------------
final_vars_main <- c(model_vars, "ip_weight_stab_main")
alspac_clean <- na.omit(analytic_dataframe[, final_vars_main])
ipw_design <- svydesign(
  ids = ~1,
  weights = ~ip_weight_stab_main,
  data = alspac_clean
)
# ------------------------------------------------------------------------------
# 3. Fit Weighted and Unweighted Multinomial Models
# ------------------------------------------------------------------------------
robust_logit_model <- svy_vglm(
  Group ~ Birthweight_Ratio + Sex_Factor + cumulative_family_adversity_index_postnatal,
  family = multinomial(refLevel = "1"),
  design = ipw_design
)
summary(robust_logit_model)
unweighted_model <- vglm(
  Group ~ Birthweight_Ratio + Sex_Factor + cumulative_family_adversity_index_postnatal,
  family = multinomial(refLevel = "1"),
  data = alspac_clean
)
summary(unweighted_model)
# ==============================================================================
# 3)DEPRESSION OUTCOMES: IPW-Weighted Logistic Regression
# Predictor: Immune-Metabolic Trajectory Group
# ==============================================================================
# NOTE: This pipeline was applied to three outcomes:
#   1. Broad_depression
#   2. Atypical_depression
#   3. Atypical_depression_stringent_criteria
# Replace the outcome variable name in model_vars_dep and the svyglm/glm
# formulas to replicate for other outcomes.
# ==============================================================================
library(survey)
# ------------------------------------------------------------------------------
# 1. Calculate IPW Attrition Weights (Depression Models)
# ------------------------------------------------------------------------------
model_vars_dep <- c("Atypical_depression_stringent_criteria", "Group",
                    "Sex_Factor", "cumulative_family_adversity_index_postnatal")
analytic_dataframe$responded_dep <- ifelse(
  complete.cases(analytic_dataframe[, model_vars_dep]), 1, 0
)
response_model_dep <- glm(
  responded_dep ~ factor(Sex_Factor) + prenatal_socioeconomic + Maternal_age + raw_birthweight,
  family = binomial(link = "logit"),
  data = analytic_dataframe,
  na.action = na.exclude
)
analytic_dataframe$prob_response_dep <- predict(response_model_dep, type = "response")
marginal_prob_dep <- mean(analytic_dataframe$responded_dep, na.rm = TRUE)
analytic_dataframe$ip_weight_stab_dep <- marginal_prob_dep / analytic_dataframe$prob_response_dep
summary(analytic_dataframe$ip_weight_stab_dep)#check weight spread

# ------------------------------------------------------------------------------
# 2. Prepare Clean Data and Survey Design
# ------------------------------------------------------------------------------
final_vars_dep <- c(model_vars_dep, "ip_weight_stab_dep")
alspac_clean2 <- na.omit(analytic_dataframe[, final_vars_dep])
alspac_design2 <- svydesign(
  ids = ~1,
  weights = ~ip_weight_stab_dep,
  data = alspac_clean2
)
# ------------------------------------------------------------------------------
# 3. Fit Weighted and Unweighted Logistic Models
# ------------------------------------------------------------------------------
svy_logit_model <- svyglm(
  Atypical_depression_stringent_criteria ~ Group + Sex_Factor + cumulative_family_adversity_index_postnatal,
  design = alspac_design2,
  family = binomial())# quasibinomial(link = "logit") can also be used
  # because IPW weights are non-integer analytic weights;
  # results were materially unchanged
summary(svy_logit_model)
# Unweighted logistic model (sensitivity check)
logit_model <- glm(
  Atypical_depression_stringent_criteria ~ Group + Sex_Factor + cumulative_family_adversity_index_postnatal,
  family = binomial(),
  data = alspac_clean2
)
summary(logit_model)
# ==============================================================================
# 4)MEDIATION ANALYSIS: Bootstrap (Unweighted & IPW-Weighted)
# Exposure:  Birthweight_Ratio
# Mediator:  Immune-Metabolic Trajectory Group
# Outcome:   Atypical Depression
# ==============================================================================
# NOTE: This pipeline was applied to three outcomes (see above).
# Replace 'atypical_depression' in needed_vars and both glm path_b formulas.
# ==============================================================================
library(boot)
library(nnet)
library(dplyr)
# ------------------------------------------------------------------------------
# 1. Prepare Data, Calculate IPW, and Create Dummy Variables
# ------------------------------------------------------------------------------
# Note: alspac2 is the analytic dataset for the mediation models.
# It contains the same participants as analytic_dataframe but retains
# variables specific to the mediation pipeline.
alspac2$responded_med <- ifelse(
  complete.cases(alspac2[, c("Group", "atypical_depression",
                             "cumulative_family_adversity_index_postnatal",
                             "Birthweight_Ratio", "Sex_Factor")]), 1, 0
)
response_model_med <- glm(
  responded_med ~ factor(Sex_Factor) + prenatal_socioeconomic + Maternal_age + raw_birthweight,
  family = binomial(link = "logit"),
  data = alspac2,
  na.action = na.exclude
)
alspac2$prob_response_med <- predict(response_model_med, type = "response")
marginal_prob_med        <- mean(alspac2$responded_med, na.rm = TRUE)
alspac2$ip_weight_stab_med <- marginal_prob_med / alspac2$prob_response_med
# Dummy variables for trajectory groups (reference = Group 1)
alspac2$M2 <- ifelse(alspac2$Group == "2", 1, 0)
alspac2$M3 <- ifelse(alspac2$Group == "3", 1, 0)
alspac2$M4 <- ifelse(alspac2$Group == "4", 1, 0)
needed_vars <- c(
  "Group", "Birthweight_Ratio", "cumulative_family_adversity_index_postnatal",
  "Sex_Factor", "atypical_depression", "ip_weight_stab_med",
  "M2", "M3", "M4"
)
analytic_data <- alspac2 %>%
  dplyr::select(all_of(needed_vars)) %>%
  na.omit()
# Lock reference level before bootstrapping to ensure consistent coefficient indexing
analytic_data$Group <- relevel(as.factor(analytic_data$Group), ref = "1")
cat("Complete cases for bootstrapping:", nrow(analytic_data), "\n")
# ------------------------------------------------------------------------------
# 2. Bootstrap Functions
# ------------------------------------------------------------------------------
# Weighted mediation
boot_med_weighted <- function(data, indices) {
  d <- data[indices, ]
  path_a <- multinom(
    Group ~ Birthweight_Ratio + cumulative_family_adversity_index_postnatal + Sex_Factor,
    weights = d$ip_weight_stab_med,
    data = d, trace = FALSE
  )
  a2 <- coef(path_a)["2", "Birthweight_Ratio"]
  a3 <- coef(path_a)["3", "Birthweight_Ratio"]
  a4 <- coef(path_a)["4", "Birthweight_Ratio"]
  path_b <- glm(
    atypical_depression ~ M2 + M3 + M4 + Birthweight_Ratio +
      cumulative_family_adversity_index_postnatal + Sex_Factor,
    family = binomial(link = "logit"),# quasibinomial(link = "logit") can also be used
    # because IPW weights are non-integer analytic weights;
    # results were materially unchanged
    weights = d$ip_weight_stab_med,
    data = d
  )
  b2 <- coef(path_b)["M2"]
  b3 <- coef(path_b)["M3"]
  b4 <- coef(path_b)["M4"]
  return(c(a2 * b2, a3 * b3, a4 * b4))
}
# Unweighted mediation
boot_med_unweighted <- function(data, indices) {
  d <- data[indices, ]
  path_a <- multinom(
    Group ~ Birthweight_Ratio + cumulative_family_adversity_index_postnatal + Sex_Factor,
    data = d, trace = FALSE
  )
  a2 <- coef(path_a)["2", "Birthweight_Ratio"]
  a3 <- coef(path_a)["3", "Birthweight_Ratio"]
  a4 <- coef(path_a)["4", "Birthweight_Ratio"]
  path_b <- glm(
    atypical_depression ~ M2 + M3 + M4 + Birthweight_Ratio +
      cumulative_family_adversity_index_postnatal + Sex_Factor,
    family = binomial(link = "logit"),
    data = d
  )
  b2 <- coef(path_b)["M2"]
  b3 <- coef(path_b)["M3"]
  b4 <- coef(path_b)["M4"]
  return(c(a2 * b2, a3 * b3, a4 * b4))
}
# Empirical p-value from bootstrap distribution
# Uses strict inequalities to avoid double-counting exact zeros.
# P-value is floored at 1/R (the resolution limit of the bootstrap distribution).
calc_boot_pvalue <- function(boot_obj, index) {
  t_stats     <- boot_obj$t[, index]
  R           <- length(t_stats)
  prop_less   <- mean(t_stats < 0)
  prop_greater <- mean(t_stats > 0)
  p_val       <- 2 * min(prop_less, prop_greater)
  min_p       <- 1 / R
  if (p_val < min_p) return(paste0("< ", min_p))
  return(round(p_val, 4))
}
# ------------------------------------------------------------------------------
# 3. Weighted Bootstrap
# ------------------------------------------------------------------------------
cat("\n======================================================\n")
cat("Starting WEIGHTED Bootstrap (5000 resamples)...\n")
set.seed(12345)
boot_res_weighted <- boot(
  data = analytic_data, statistic = boot_med_weighted,
  R = 5000, strata = analytic_data$Group
)
cat("\n--- WEIGHTED Asymmetric Percentile CIs ---\n")
cat("\nIndirect Effect via Early-Peak (M2):\n");  print(boot.ci(boot_res_weighted, index = 1, type = "perc"))
cat("\nIndirect Effect via Inverted-U (M3):\n"); print(boot.ci(boot_res_weighted, index = 2, type = "perc"))
cat("\nIndirect Effect via Late-Peak (M4):\n");  print(boot.ci(boot_res_weighted, index = 3, type = "perc"))
cat("\n--- WEIGHTED Empirical P-Values ---\n")
cat("Early-Peak (M2):", calc_boot_pvalue(boot_res_weighted, 1), "\n")
cat("Inverted-U (M3):", calc_boot_pvalue(boot_res_weighted, 2), "\n")
cat("Late-Peak  (M4):", calc_boot_pvalue(boot_res_weighted, 3), "\n")
# ------------------------------------------------------------------------------
# 4. Unweighted Bootstrap (Sensitivity)
# ------------------------------------------------------------------------------
cat("\n======================================================\n")
cat("Starting UNWEIGHTED Bootstrap (5000 resamples)...\n")
set.seed(12345)
boot_res_unweighted <- boot(
  data = analytic_data, statistic = boot_med_unweighted,
  R = 5000, strata = analytic_data$Group
)
cat("\n--- UNWEIGHTED Asymmetric Percentile CIs ---\n")
cat("\nIndirect Effect via Early-Peak (M2):\n");  print(boot.ci(boot_res_unweighted, index = 1, type = "perc"))
cat("\nIndirect Effect via Inverted-U (M3):\n"); print(boot.ci(boot_res_unweighted, index = 2, type = "perc"))
cat("\nIndirect Effect via Late-Peak (M4):\n");  print(boot.ci(boot_res_unweighted, index = 3, type = "perc"))
cat("\n--- UNWEIGHTED Empirical P-Values ---\n")
cat("Early-Peak (M2):", calc_boot_pvalue(boot_res_unweighted, 1), "\n")
cat("Inverted-U (M3):", calc_boot_pvalue(boot_res_unweighted, 2), "\n")
cat("Late-Peak  (M4):", calc_boot_pvalue(boot_res_unweighted, 3), "\n")

sessionInfo()
# ==============================================================================
# NOTE ON SENSITIVITY ANALYSES
# ==============================================================================
# Additional sensitivity analyses detailed in the manuscript (including LCMM
# sensitivity analysis, continuous CIS-R score modeling, interaction terms,
# and extended covariates) were conducted using the same pipelines above.
#
# To comply with ALSPAC data privacy guidelines, the distinct data preparation
# pipelines and restricted variable dictionaries used for sensitivity analyses
# are not publicly shared here.
# ==============================================================================

# =============================================================================
# RENTAL OWNERSHIP AND INCOME OVER THE LIFE CYCLE (2008-2022)
# Full Analysis: Data Preparation, Diagnostics & Hypothesis Testing
# =============================================================================
# HYPOTHESES:
#   H1: Rental ownership follows a hump-shaped life-cycle pattern (all obs)
#   H2: Among owners, rental income share increases at later life stages
#   H3: Rental ownership mitigates income decline at retirement (all obs)
# =============================================================================

# ---- 0. PACKAGES -------------------------------------------------------------
packages <- c("readxl", "tidyverse", "lmtest", "sandwich", "car",
              "plm", "margins", "ggplot2", "gridExtra", "stargazer",
              "corrplot", "moments", "AER")

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
invisible(lapply(packages, install_if_missing))
invisible(lapply(packages, library, character.only = TRUE))
install.packages("AER", dependencies = TRUE)  # For marginal effects in logit/probit
library("prediction")
library(data.table)
# ---- 1. LOAD & RESHAPE DATA --------------------------------------------------
# The Excel file is in wide format: each wave (2008,2010,...2022) repeats
# the columns Age, Marital status, Year Retired, RENT, INCOME, Rent Yield.
# We reshape to long (dt) format: one row per person per wave.

raw <-  read_excel("C:/Users/Rokas/Rprojects/Master_20Data.xlsx")

# Column positions per wave (0-indexed from col 1 = Release):
# Wave block = 10 columns: Release, ID, Age, Marital, YearRetired, RENT, INCOME,
#              Release(dup), ID(dup), RentYield
# Waves: 2008(cols 1-10), 2010(11-17 approx), ...
# Actual header inspection:
cat("Total columns:", ncol(raw), "\n")
print(names(raw)[1:20])

# Build a cleaner extraction based on column name patterns
# Each wave has: Age, Marital status, Year Retired, RENT INCOME-YYYY, INCOME-YYYY, Rent Yield
years <- seq(2008, 2022, by = 2)

# Identify column indices for each wave systematically
# Wave 2008: cols 3,4,5,6,7 (Age, Marital, YearRet, RENT, INCOME)
# Subsequent waves repeat with offset of 9 or 10
# We'll detect by column names containing the year

extract_wave <- function(df, yr) {
  # Find columns containing year string
  rent_col  <- grep(paste0("RENT INCOME-", yr), names(df), value = TRUE)[1]
  inc_col   <- grep(paste0("INCOME-", yr), names(df), value = TRUE)
  # INCOME col: avoid picking RENT INCOME col
  inc_col   <- inc_col[!grepl("RENT", names(df)[inc_col])][1]
  
  # Age, Marital, YearRetired repeat for each wave - find by position
  # rent_col position → Age is 2 cols before, Marital 1 col before if same block
  rent_idx  <- which(names(df) == rent_col)[1]
  
  # In the actual structure the block for each wave is:
  # [Release, ID, Age, Marital, YearRetired, RENT, INCOME] = 7 cols then [Release,ID,RentYield] = 3
  # So Age = rent_idx - 3, Marital = rent_idx - 2, YearRet = rent_idx - 1
  age_col    <- names(df)[rent_idx - 3]
  marital_col<- names(df)[rent_idx - 2]
  ret_col    <- names(df)[rent_idx - 1]
  ry_col_idx <- which(names(df) == rent_col) + 2  # Rent Yield is 2 after RENT
  ry_col     <- names(df)[ry_col_idx]
  
  out <- df %>%
    select(ID = 2,            # Interview ID always col 2
           Age        = all_of(age_col),
           Marital    = all_of(marital_col),
           YearRetired= all_of(ret_col),
           RENT       = all_of(rent_col),
           INCOME     = all_of(names(df)[which(names(df) == rent_col) + 1])) %>%
    mutate(Wave = yr) %>%
    filter(!is.na(Age))
  return(out)
}

dt_list <- lapply(years, function(y) tryCatch(extract_wave(raw, y),
                                                  error = function(e) NULL))
dt_list <- Filter(Negate(is.null), dt_list)
dt <- bind_rows(dt_list)

cat("\ndt dimensions:", nrow(dt), "x", ncol(dt), "\n")
cat("Waves captured:", sort(unique(dt$Wave)), "\n")

# ---- 2. VARIABLE CONSTRUCTION ------------------------------------------------
dt <- dt %>%
  mutate(
    Age         = as.numeric(Age),
    Marital     = as.numeric(Marital),
    YearRetired = as.numeric(YearRetired),
    RENT        = as.numeric(RENT),
    INCOME      = as.numeric(INCOME),
    
    # Treat 9998/9999 in YearRetired as missing (HRS coding for N/A)
    YearRetired = ifelse(YearRetired %in% c(9998, 9999), NA, YearRetired),
    
    # Retired indicator: 1 if YearRetired is non-zero and <= wave year
    Retired = as.integer(!is.na(YearRetired) & YearRetired > 0 & YearRetired <= Wave),
    
    # Rental owner: 1 if positive rental income
    RentOwner = as.integer(!is.na(RENT) & RENT > 0),
    
    # Rental yield (only meaningful for owners)
    RentYield = ifelse(!is.na(INCOME) & INCOME > 0 & !is.na(RENT) & RENT > 0,
                       RENT / INCOME, NA_real_),
    
    # Log income (for H3) – keep only positive income obs
    lnIncome = ifelse(!is.na(INCOME) & INCOME > 0, log(INCOME), NA_real_),
    
    # Age squared (for quadratic life-cycle term)
    Age2 = Age^2,
    
    # Age groups (quintile-based as suggested in the paper)
    AgeGroup = cut(Age,
                   breaks = quantile(Age, probs = seq(0,1,0.2), na.rm = TRUE),
                   include.lowest = TRUE,
                   labels = c("Q1","Q2","Q3","Q4","Q5")),
    
    # Interaction for H3
    Retired_x_RentOwner = Retired * RentOwner,
    
    # Year as factor for wave FE
    WaveF = factor(Wave)
  )

# Marital status dummies (reference: 1 = married)
dt <- dt %>%
  mutate(Marital_f = factor(Marital))

cat("\nSummary of key variables:\n")
dt %>%
  select(Age, Retired, RentOwner, RentYield, lnIncome, INCOME, RENT) %>%
  summary() %>% print()

# ---- 3. DATA QUALITY CHECKS --------------------------------------------------
cat("\n=== DATA QUALITY CHECKS ===\n")

# 3a. Missing values
cat("\nMissing values per variable:\n")
dt %>% summarise(across(everything(), ~sum(is.na(.)))) %>%
  pivot_longer(everything()) %>% filter(value > 0) %>% print()

# 3b. Implausible values
cat("\nNegative incomes (flag):", sum(dt$INCOME < 0, na.rm=TRUE), "\n")
cat("Extreme rent yield > 1:", sum(dt$RentYield > 1, na.rm=TRUE), "\n")

# Remove clearly problematic rows for regression analysis
dt_clean <- dt %>%
  filter(!is.na(Age), !is.na(INCOME), INCOME > 0, !is.na(lnIncome))

cat("\nClean dt size:", nrow(dt_clean), "\n")
cat("Rental owners:", sum(dt_clean$RentOwner, na.rm=TRUE),
    "(", round(mean(dt_clean$RentOwner, na.rm=TRUE)*100,1), "%)\n")
cat("Retired:", sum(dt_clean$Retired, na.rm=TRUE), "\n")

# 3c. Distribution plots

p1 <- ggplot(dt_clean %>% filter(Age <= 90), aes(x = Age)) +
  geom_histogram(binwidth = 2, fill = "steelblue", color = "white") +
  scale_x_continuous(limits = c(NA, 90)) +
  labs(title = "Age Distribution", x = "Age", y = "Count") +
  theme_minimal()

p2_log <- ggplot(dt_clean, aes(x = lnIncome)) +
  geom_histogram(binwidth = 0.2, fill = "darkorange", color = "white") +
  labs(title = "Log(Income) Distribution", x = "ln(Income)", y = "Count") +
  theme_minimal()

p2_nom <- ggplot(dt_clean, aes(x = INCOME)) +
  geom_histogram(binwidth = 10000, fill = "coral", color = "white") +
  scale_x_continuous(limits = c(NA, 1500000)) +
  labs(title = "Nominal Income Distribution", x = "Income", y = "Count") +
  theme_minimal()

p3 <- ggplot(dt_clean %>% filter(!is.na(RentYield)), aes(x = RentYield)) +
  geom_histogram(binwidth = 0.02, fill = "forestgreen", color = "white") +
  scale_x_continuous(limits = c(0, 1)) +
  labs(title = "Rental Yield Distribution (owners)", x = "RENT/INCOME", y = "Count") +
  theme_minimal()

p4 <- ggplot(dt_clean %>% filter(Age <= 90), aes(x = Age, y = RentOwner)) +
  stat_summary(fun = mean, geom = "line", color = "red", linewidth = 1) +
  scale_x_continuous(limits = c(NA, 90)) +
  labs(title = "Rental Ownership Rate by Age", x = "Age", y = "Proportion Owners") +
  theme_minimal()
ggsave("diagnostics_plots.pdf", arrangeGrob(p1,p2_log,p2_nom,p3,p4, ncol=2),
       width=12, height=8)
cat("Diagnostic plots saved to diagnostics_plots.pdf\n")

# ---- 4. MULTICOLLINEARITY CHECK (pre-regression) -----------------------------
cat("\n=== MULTICOLLINEARITY CHECKS ===\n")
# VIF requires fitting a linear model first; we run auxiliary OLS for each H

# For H1: predictors Age, Age2, Marital, WaveF
aux_h1 <- lm(RentOwner ~ Age + Age2 + Marital_f + WaveF,
             data = dt_clean)
cat("\nVIF for H1 predictors:\n")
vif_h1 <- vif(aux_h1)
print(vif_h1)
# Note: Age and Age^2 will have high VIF – this is expected and not a problem
# because the quadratic is a theoretically specified functional form.
# VIF > 10 for Age/Age2 is benign here; what matters is the joint test.

# For H2: same structure but on owners only
owners <- dt_clean %>% filter(RentOwner == 1, !is.na(RentYield), RentYield <= 1)
aux_h2 <- lm(RentYield ~ Age + Age2 + Marital_f + WaveF, data = owners)
cat("\nVIF for H2 predictors:\n")
print(vif(aux_h2))

# For H3
aux_h3 <- lm(lnIncome ~ Retired + RentOwner + Retired_x_RentOwner +
               Age + Marital_f + WaveF, data = dt_clean)
cat("\nVIF for H3 predictors:\n")
print(vif(aux_h3))

# Correlation matrix of key numeric predictors
cat("\nCorrelation matrix (key numeric vars):\n")
cor_vars <- dt_clean %>%
  select(Age, Age2, Retired, RentOwner, lnIncome) %>%
  na.omit()
cor_mat <- cor(cor_vars)
print(round(cor_mat, 3))

pdf("correlation_matrix.pdf", width=6, height=5)
corrplot(cor_mat, method="color", type="upper", addCoef.col="black",
         number.cex=0.8, tl.cex=0.9, title="Correlation Matrix", mar=c(0,0,2,0))
dev.off()

# ---- 5. HYPOTHESIS 1: HUMP-SHAPED LIFE-CYCLE OF RENTAL OWNERSHIP ------------
# WHY THIS REGRESSION:
#   Dependent variable = binary (own rental property or not) → logistic/probit.
#   Quadratic in Age (Age + Age²) directly tests hump shape:
#     positive β1 + negative β2 = inverted-U.
#   dt data → cluster SEs by individual (ID) to account for repeated obs.
#   Wave fixed effects absorb macro shocks (GFC 2008, COVID 2020).
#   Marital status controls for household composition effects on asset holding.
#
#   We run BOTH logit (standard for binary outcome) AND a Linear Probability
#   Model (LPM) with dt FE as robustness, since LPM coefficients are easier
#   to interpret as marginal probabilities in large samples.

cat("\n\n=== H1: HUMP-SHAPED RENTAL OWNERSHIP ===\n")
dt_clean_probit <- dt_clean[!is.na(dt_clean$ID), ]

# 5a. Logit (population-average / pooled with cluster-robust SEs)
logit_h1 <- glm(RentOwner ~ Age + Age2 + Marital_f + WaveF,
                data = dt_clean_probit,
                family = binomial(link = "logit"))

# Cluster-robust standard errors by individual
logit_h1_vcov <- vcovCL(logit_h1, cluster = ~ID)
logit_h1_coef <- coeftest(logit_h1, vcov = logit_h1_vcov)

cat("\n--- Logit H1 (cluster-robust SEs) ---\n")
print(logit_h1_coef)

# Average Marginal Effects (more interpretable than log-odds)
cat("\nAverage Marginal Effects:\n")
ame_h1 <- margins(logit_h1)
summary(ame_h1) %>% print()

# 5b. Probit as robustness
# Remove NAs from ID before fitting

probit_h1 <- glm(RentOwner ~ Age + Age2 + Marital_f + WaveF,
                 data = dt_clean_probit,
                 family = binomial(link = "probit"))

probit_h1_coef <- coeftest(probit_h1, vcov = vcovCL(probit_h1, cluster = ~ID))
cat("\n--- Probit H1 (robustness, cluster-robust SEs) ---\n")
print(probit_h1_coef)

# 5c. Peak age from quadratic: dP/dAge = 0 => Age* = -β1/(2*β2)
b1 <- coef(logit_h1)["Age"]
b2 <- coef(logit_h1)["Age2"]
peak_age_h1 <- -b1 / (2 * b2)
cat(sprintf("\nEstimated peak age of rental ownership (logit): %.1f years\n", peak_age_h1))

# 5d. Test joint significance of Age + Age² (Wald test)
cat("\nWald test Age + Age² joint significance:\n")
linearHypothesis(logit_h1, c("Age = 0", "Age2 = 0"),
                 vcov = logit_h1_vcov) %>% print()

# 5e. Visualise predicted probability by age
age_grid <- data.frame(
  Age      = 20:90,
  Age2     = (20:90)^2,
  Marital_f= factor(1, levels = levels(dt_clean$Marital_f)),
  WaveF    = factor(2016, levels = levels(dt_clean$WaveF))
)
age_grid$pred_prob <- predict(logit_h1, newdata = age_grid, type = "response")

p_h1 <- ggplot(age_grid, aes(x=Age, y=pred_prob)) +
  geom_line(color="steelblue", size=1.2) +
  geom_vline(xintercept=peak_age_h1, linetype="dashed", color="red") +
  annotate("text", x=peak_age_h1+2, y=max(age_grid$pred_prob)*0.95,
           label=sprintf("Peak: %.0f", peak_age_h1), color="red") +
  labs(title="H1: Predicted Probability of Rental Ownership by Age",
       x="Age", y="Pr(RentOwner = 1)") +
  theme_minimal()
ggsave("H1_predicted_ownership.pdf", p_h1, width=8, height=5)
cat("H1 plot saved.\n")

# ---- 6. HYPOTHESIS 2: RENTAL YIELD INCREASES WITH AGE (owners only) ---------
# WHY THIS REGRESSION:
#   Dependent variable = RentYield = RENT/INCOME (continuous 0-1).
#   Restricted to rental owners only (RENT > 0), as the ratio is only
#   meaningful for those receiving rental income.
#   Quadratic in Age again tests whether the share rises and potentially peaks.
#   H2 predicts β1 > 0 (or U-shape peaking late): we expect the share keeps
#   rising as wage/work income declines in old age.
#   OLS is appropriate here (continuous outcome).
#   dt structure → use plm (Fixed Effects or Random Effects) to exploit
#   within-person variation.
#   We choose FE (within estimator) as Hausman test will confirm, and because
#   time-invariant unobserved individual heterogeneity (risk preference, wealth)
#   is the main confound.
#   Wave FE absorbs macro/inflation effects (per author's note on inflation).

cat("\n\n=== H2: RENTAL YIELD INCREASES WITH AGE (owners only) ===\n")
cat("Owner observations:", nrow(owners), "\n")

# 6a. Pooled OLS (benchmark)
ols_h2 <- lm(RentYield ~ Age + Age2 + Marital_f + WaveF, data = owners)
ols_h2_coef <- coeftest(ols_h2, vcov = vcovCL(ols_h2, cluster = ~ID))
cat("\n--- Pooled OLS H2 (cluster-robust) ---\n")
print(ols_h2_coef)

# 6b. dt FE (within estimator)
owners_dt <- pdata.frame(owners, index = c("ID", "Wave"))
fe_h2 <- plm(RentYield ~ Age + Age2 + Marital_f,
             data   = owners_dt,
             model  = "within",
             effect = "twoways")   # individual + time FE
cat("\n--- dt FE H2 (two-way FE) ---\n")
print(summary(fe_h2))

# Cluster-robust SEs for dt model
fe_h2_coef <- coeftest(fe_h2, vcov = vcovHC(fe_h2, method="arellano", cluster="group"))
cat("\n--- FE H2 with cluster-robust SEs ---\n")
print(fe_h2_coef)

# 6c. Random Effects (for Hausman test)
re_h2 <- plm(RentYield ~ Age + Age2 + Marital_f + WaveF,
             data  = pdata.frame(owners, index = c("ID","Wave")),
             model = "random")
cat("\n--- Hausman test (FE vs RE) ---\n")
phtest(fe_h2, re_h2) %>% print()
# If p < 0.05 → FE preferred (individual effects correlated with regressors)

# 6d. Peak age
b1_h2 <- coef(ols_h2)["Age"]
b2_h2 <- coef(ols_h2)["Age2"]
peak_h2 <- -b1_h2 / (2 * b2_h2)
cat(sprintf("\nEstimated turning point of RentYield (OLS): %.1f years\n", peak_h2))

# 6e. Visualise
age_grid_h2 <- data.frame(
  Age       = 20:90,
  Age2      = (20:90)^2,
  Marital_f = factor(1, levels = levels(owners$Marital_f)),
  WaveF     = factor(2016, levels = levels(owners$WaveF))
)
age_grid_h2$pred_yield <- predict(ols_h2, newdata = age_grid_h2)

p_h2 <- ggplot(age_grid_h2, aes(x=Age, y=pred_yield)) +
  geom_line(color="forestgreen", size=1.2) +
  labs(title="H2: Predicted Rental Yield by Age (owners only)",
       x="Age", y="Predicted RENT/INCOME") +
  theme_minimal()
ggsave("H2_rental_yield.pdf", p_h2, width=8, height=5)
cat("H2 plot saved.\n")

# ---- 7. HYPOTHESIS 3: RENTAL OWNERSHIP MITIGATES INCOME DECLINE ------------
# WHY THIS REGRESSION:
#   Dependent variable = ln(Income) (log-linear, standard for income regressions;
#   reduces skewness and gives semi-elasticity interpretation).
#   Key regressors:
#     β1·Retired         → income drop at retirement (expected negative)
#     β2·RentOwner       → level difference for owners (expected positive)
#     β3·(Retired×RentOwner) → interaction: does owning rental property
#                              cushion the retirement income drop?
#                              Positive β3 supports H3.
#   Controls: Age (quadratic), Marital status, Wave FE.
#   Both owners and non-owners are needed to identify the interaction.
#   Again run pooled OLS + dt FE with cluster-robust SEs.
#   dt FE absorbs permanent income heterogeneity.
#
#   IMPORTANT NOTE ON ENDOGENEITY:
#   RentOwner may be endogenous (wealthier people own rentals AND have higher
#   income). We acknowledge this limitation. Ideally IV would be used, but
#   without a valid instrument we proceed with FE as best available correction.

cat("\n\n=== H3: RENTAL OWNERSHIP MITIGATES RETIREMENT INCOME DECLINE ===\n")

# 7a. Pooled OLS
ols_h3 <- lm(lnIncome ~ Retired + RentOwner + Retired_x_RentOwner +
               Age + Age2 + Marital_f + WaveF,
             data = dt_clean)
ols_h3_coef <- coeftest(ols_h3, vcov = vcovCL(ols_h3, cluster = ~ID))
cat("\n--- Pooled OLS H3 (cluster-robust SEs) ---\n")
print(ols_h3_coef)

# 7b. dt FE (two-way)
dt_clean_pdata <- pdata.frame(dt_clean %>% filter(!is.na(lnIncome)),
                                  index = c("ID","Wave"))
fe_h3 <- plm(lnIncome ~ Retired + RentOwner + Retired_x_RentOwner +
               Age + Age2 + Marital_f,
             data   = dt_clean_pdata,
             model  = "within",
             effect = "twoways")
fe_h3_coef <- coeftest(fe_h3, vcov = vcovHC(fe_h3, method="arellano", cluster="group"))
cat("\n--- dt FE H3 (cluster-robust SEs) ---\n")
print(fe_h3_coef)

# 7c. Quantify: retirement income drop for non-owners vs owners
coefs_ols <- coef(ols_h3)
drop_nonowners <- coefs_ols["Retired"]
drop_owners    <- coefs_ols["Retired"] + coefs_ols["Retired_x_RentOwner"]
cat(sprintf("\nOLS estimates:\n"))
cat(sprintf("  Retirement income change for NON-owners: %.3f (%.1f%%)\n",
            drop_nonowners, (exp(drop_nonowners)-1)*100))
cat(sprintf("  Retirement income change for OWNERS:     %.3f (%.1f%%)\n",
            drop_owners,    (exp(drop_owners)-1)*100))
cat(sprintf("  Buffering effect of rental ownership:    %.3f (%.1f pp difference)\n",
            coefs_ols["Retired_x_RentOwner"],
            (exp(coefs_ols["Retired_x_RentOwner"])-1)*100))

# 7d. Wald test: is interaction term significant?
cat("\nWald test – interaction Retired × RentOwner:\n")
linearHypothesis(ols_h3, "Retired_x_RentOwner = 0",
                 vcov = vcovCL(ols_h3, cluster = ~ID)) %>% print()

# 7e. Visualise predicted ln(Income) trajectories
age_seq <- 45:80
newdat_owner   <- data.frame(Age=age_seq, Age2=age_seq^2, Retired=0,
                              RentOwner=1, Retired_x_RentOwner=0,
                              Marital_f=factor(1,levels=levels(dt_clean$Marital_f)),
                              WaveF=factor(2016,levels=levels(dt_clean$WaveF)))
newdat_nonowner<- newdat_owner %>% mutate(RentOwner=0)
# Simulate retirement at age 65
newdat_owner_ret    <- newdat_owner %>%
  mutate(Retired=ifelse(Age>=65,1,0),
         Retired_x_RentOwner=Retired*1)
newdat_nonowner_ret <- newdat_nonowner %>%
  mutate(Retired=ifelse(Age>=65,1,0),
         Retired_x_RentOwner=0)

pred_df <- bind_rows(
  newdat_owner_ret    %>% mutate(pred=predict(ols_h3,.),Group="Owner (retired @65)"),
  newdat_nonowner_ret %>% mutate(pred=predict(ols_h3,.),Group="Non-owner (retired @65)")
)

p_h3 <- ggplot(pred_df, aes(x=Age, y=pred, color=Group, linetype=Group)) +
  geom_line(size=1.2) +
  geom_vline(xintercept=65, linetype="dotted", color="grey40") +
  annotate("text", x=66, y=max(pred_df$pred)*0.98, label="Retirement", color="grey40") +
  labs(title="H3: Predicted ln(Income) – Owners vs Non-owners",
       x="Age", y="ln(Income)", color="", linetype="") +
  scale_color_manual(values=c("steelblue","darkorange")) +
  theme_minimal() + theme(legend.position="bottom")
ggsave("H3_income_retirement.pdf", p_h3, width=8, height=5)
cat("H3 plot saved.\n")

# ---- 8. SUMMARY TABLE (stargazer) -------------------------------------------
# Requires stargazer; produces LaTeX/text table comparing all models
cat("\n=== SUMMARY TABLE ===\n")
stargazer(logit_h1, probit_h1, ols_h2, ols_h3,
          type     = "text",
          title    = "Regression Results: Life-Cycle Rental Analysis",
          dep.var.labels = c("Pr(RentOwner)","Pr(RentOwner)","RentYield","ln(Income)"),
          column.labels  = c("H1 Logit","H1 Probit","H2 OLS","H3 OLS"),
          omit           = c("WaveF","Marital_f"),
          omit.labels    = c("Wave FE","Marital FE"),
          add.lines      = list(c("Wave FE","Yes","Yes","Yes","Yes"),
                                c("Marital FE","Yes","Yes","Yes","Yes")),
          star.cutoffs   = c(0.1, 0.05, 0.01),
          no.space       = TRUE,
          out            = "regression_table.txt")
cat("Regression table saved to regression_table.txt\n")

# ---- 9. HETEROSKEDASTICITY & SERIAL CORRELATION CHECKS ----------------------
cat("\n=== ADDITIONAL DIAGNOSTIC TESTS ===\n")

# Breusch-Pagan for OLS models
cat("\nBreusch-Pagan test H2 OLS (heteroskedasticity):\n")
bptest(ols_h2) %>% print()

cat("\nBreusch-Pagan test H3 OLS:\n")
bptest(ols_h3) %>% print()

# Wooldridge test for serial correlation in dt (H2 FE)
# Via Breusch-Godfrey adapted for dt
cat("\nPbgtest (serial correlation) H2 FE:\n")
pbgtest(fe_h2) %>% print()

cat("\nPbgtest (serial correlation) H3 FE:\n")
pbgtest(fe_h3) %>% print()

# Note: Cluster-robust SEs used throughout are robust to BOTH
# heteroskedasticity and serial correlation, so these tests inform
# us of the problem but do not change our inference strategy.

cat("\n\n=== ANALYSIS COMPLETE ===\n")
cat("Output files:\n")
cat("  diagnostics_plots.pdf\n")
cat("  correlation_matrix.pdf\n")
cat("  H1_predicted_ownership.pdf\n")
cat("  H2_rental_yield.pdf\n")
cat("  H3_income_retirement.pdf\n")
cat("  regression_table.txt\n")
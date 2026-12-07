# script3_km_cox.R
#
# Objective--Plot Kaplan-Meier (KM) survival curves for Experiment 1 longevity,
# with a supporting time-to-event model.
#
# Approach
#  1. Doses differ between runs (e.g., 133 vs 171 Gy), so curves are grouped
#     by dose LEVEL (rank within run): stay-at-home control, travel (sham)
#     control, D1-D4. Legend labels give the actual Gy for each run.
#  2. KM curves faceted by sex x run.
#  3. Cox PH model with dose as a continuous covariate (Gy), stratified by
#     run (separate baseline hazard per run; avoids the non-proportional
#     run effect seen with tt(run) in script3c), robust SEs clustered on cage
#     (moths within a cage are not independent).
#  4. Diagnostics: cox.zph() for proportional hazards; log(-log S) vs log(t)
#     to show why a Weibull fit is questionable.
#
# Event: status == "Completed" (died); "Censored" = alive at day 14.

library(tidyverse)
library(survival)

source("./scripts/themes.R")

##### Load and prepare data ############################################ #

df_surv <- readRDS("./data/dat_expt1_longevity.Rds")

# Controls: dose < 10 (0 or -1 = stay-at-home; 3 or 6 = travel/sham),
# as in script3e. Irradiated controls are assigned 0 Gy for the model.
df_surv <- df_surv %>%
  mutate(
    event   = as.integer(status == "Completed"),
    dose_gy = if_else(dose < 10, 0, dose),
    ctrl    = case_when(dose <= 0 ~ "stay",
                        dose < 10 ~ "travel",
                        TRUE      ~ "irradiated"),
    sex_lab = if_else(sex == "f", "Female", "Male"),
    run_lab = paste("Run", run),
    # cage numbers may repeat across groups; build a unique cage id
    cage_id = interaction(run, sex, dose, cage, drop = TRUE)
  ) %>%
  group_by(run) %>%
  mutate(dose_level = dense_rank(dose)) %>%   # 1..6 within run
  ungroup()

# Lookup table of dose levels and the actual dose in each run
lvl_key <- df_surv %>%
  distinct(run, dose_level, dose) %>%
  pivot_wider(names_from = run, values_from = dose, names_prefix = "run")
lvl_key
#   dose_level run1  run2
# 1          1    0    -1
# 2          2    6     3
# 3          3  133   171
# 4          4  175   206
# 5          5  302   324
# 6          6  376   521

lvl_labels <- c(
  "Control (stay)",
  "Control (travel)",
  sprintf("%d | %d Gy", lvl_key$run1[3:6], lvl_key$run2[3:6])
)

df_surv <- df_surv %>%
  mutate(dose_fct = factor(dose_level, levels = 1:6, labels = lvl_labels))

# Sample sizes and censoring by group
df_surv %>%
  count(run, sex, dose_fct, status) %>%
  pivot_wider(names_from = status, values_from = n)


##### Kaplan-Meier curves ############################################## #

km <- survfit(Surv(survival_time, event) ~ run_lab + sex_lab + dose_fct,
              data = df_surv)

# Median survival (days) with 95% CI per group
km_tbl <- summary(km)$table %>%
  as.data.frame() %>%
  rownames_to_column("group") %>%
  select(group, n = records, events, median, `0.95LCL`, `0.95UCL`)
km_tbl

# Tidy KM estimates for ggplot; add a time-0 row so curves start at 1
strata_n <- km$strata
km_df <- tibble(
  strata = rep(str_trim(names(strata_n)), strata_n),  # names are padded
  time   = km$time,
  surv   = km$surv
) %>%
  bind_rows(tibble(strata = str_trim(names(strata_n)), time = 0, surv = 1)) %>%
  mutate(
    run_lab  = str_match(strata, "run_lab=([^,]+)")[, 2],
    sex_lab  = str_match(strata, "sex_lab=([^,]+)")[, 2],
    dose_fct = factor(str_match(strata, "dose_fct=(.+)$")[, 2],
                      levels = lvl_labels)
  ) %>%
  arrange(strata, time)

p_km <- ggplot(km_df, aes(x = time, y = surv, color = dose_fct,
                          linetype = dose_fct)) +
  geom_step(linewidth = 0.6) +
  facet_grid(sex_lab ~ run_lab) +
  scale_color_manual(values = c("black", "grey55",
                                "#56B4E9", "#009E73", "#E69F00", "#D55E00")) +
  scale_linetype_manual(values = c("solid", "dashed", rep("solid", 4))) +
  scale_x_continuous(breaks = seq(0, 14, 2), limits = c(0, 14)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Days", y = "Proportion surviving",
       color = "Dose (Run 1 | Run 2)", linetype = "Dose (Run 1 | Run 2)") +
  theme_fullwidth() +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 10)) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

p_km

ggsave("./results/fig2_km_by_sex_run.jpg",
       plot = p_km,
       device = "jpg",
       width = 5.83,
       height = 6.5,
       units = "in",
       dpi = 300)

# Log-rank tests across dose levels within each run x sex panel
df_surv %>%
  group_by(run, sex) %>%
  group_modify(~ {
    lr <- survdiff(Surv(survival_time, event) ~ dose_fct, data = .x)
    tibble(chisq = lr$chisq, df = length(lr$n) - 1,
           p = pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE))
  })
#     run sex   chisq    df        p
# 1     1 f      2.55     5 0.768
# 2     1 m     19.0      5 0.00192
# 3     2 f     23.8      5 0.000236
# 4     2 m     23.8      5 0.000234
# NOTE: these treat moths as independent (ignore cage) and test any
# difference among levels, not a dose trend. In Run 1 males the stay-at-home
# control dies fastest; in Run 2 the ordering is not monotonic with dose.


##### Cox proportional hazards model ##################################### #

# Full model: dose (Gy, continuous) x sex, stratified by run, cage clusters
m_cox <- coxph(Surv(survival_time, event) ~ dose_gy * sex + strata(run),
               cluster = cage_id, data = df_surv)
summary(m_cox)
#                    coef  exp(coef)   se(coef)  robust se      z Pr(>|z|)
# dose_gy       0.0009187  1.0009191  0.0004103  0.0005703  1.611  0.10718
# sexm          0.6073999  1.8356524  0.1404580  0.1849555  3.284  0.00102 **
# dose_gy:sexm -0.0015147  0.9984865  0.0005732  0.0008573 -1.767  0.07726 .

# Additive model (drop interaction)
m_cox_add <- coxph(Surv(survival_time, event) ~ dose_gy + sex + strata(run),
                   cluster = cage_id, data = df_surv)
summary(m_cox_add)
#              coef exp(coef)  se(coef) robust se     z Pr(>|z|)
# dose_gy 0.0001291 1.0001291 0.0002868 0.0004254 0.304  0.76150
# sexm    0.3218929 1.3797370 0.0889567 0.1212166 2.656  0.00792 **

# Hazard ratios per 100 Gy (easier to report than per 1 Gy)
hr100 <- function(m) {
  b  <- coef(m)["dose_gy"]
  se <- sqrt(vcov(m)["dose_gy", "dose_gy"])     # robust SE
  exp(100 * c(HR = b, LCL = b - 1.96 * se, UCL = b + 1.96 * se))
}
hr100(m_cox_add)
# HR per 100 Gy = 1.013 (95% CI 0.932-1.101)

# Sensitivity: does run interact with dose? (run as a stratum, so test
# dose:run as a covariate interaction)
m_cox_run <- coxph(Surv(survival_time, event) ~ dose_gy * sex + dose_gy:factor(run) +
                     strata(run),
                   cluster = cage_id, data = df_surv)
summary(m_cox_run)
#                            coef  exp(coef)   se(coef)  robust se      z Pr(>|z|)
# dose_gy              -0.0001144  0.9998856  0.0005180  0.0005646 -0.203 0.839408
# sexm                  0.6280179  1.8738926  0.1383759  0.1755318  3.578 0.000346
# dose_gy:sexm         -0.0016042  0.9983970  0.0005585  0.0007414 -2.164 0.030482
# dose_gy:factor(run)2  0.0018488  1.0018505  0.0005751  0.0007376  2.507 0.012190
# Dose slope differs by run (and sex once run is allowed for): in Run 2,
# hazard rises with dose for females; in Run 1 it does not. No consistent
# dose effect across runs.


##### Diagnostics ######################################################## #

# Proportional hazards check (Schoenfeld residuals); p < 0.05 suggests
# hazard ratio changes over time
zph <- cox.zph(m_cox_add)
zph
#           chisq df    p
# dose_gy 0.00268  1 0.96
# sex     0.01483  1 0.90
# GLOBAL  0.01686  2 0.99      -> PH assumption holds
plot(zph)

# log(-log S) vs log(t): under a Weibull model, lines are straight and
# parallel. Daily ties and the mass censoring at day 14 bend these.
km_df %>%
  filter(time > 0, surv > 0, surv < 1) %>%
  ggplot(aes(x = log(time), y = log(-log(surv)), color = dose_fct)) +
  geom_step() +
  facet_grid(sex_lab ~ run_lab) +
  labs(x = "log(day)", y = "log(-log S)", color = NULL) +
  theme_fullwidth() +
  theme(legend.position = "bottom")

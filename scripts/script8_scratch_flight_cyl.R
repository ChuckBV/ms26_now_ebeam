# script8_scratch_flight_cyl.R

library(tidyverse)

source("./scripts/themes.R")

########### Expt 1 Flight cylinder figure ################################# #

# Retrieve data
df_flight <- readRDS("./data/dat_expt1_flt_cylinder.Rds")
df_flight
# # A tibble: 72 × 5
#   Run   sex       y  dose     n
#   <fct> <chr> <dbl> <dbl> <dbl>
# 1 1     Male      9     0    10
# 2 1     Male      4     0    10
# 3 1     Male      6     0    10

df_esc_x_sex <- df_flight %>% 
  group_by(sex,Run,n) %>% 
  mutate(pct_esc = 100*y/n)

df_means <- df_esc_x_sex |>
  group_by(Sex, dose) |>
  summarize(nObs = sum(!is.na(pct_esc)),
                       mn = mean(pct_esc, na.rm = TRUE),
                       sem = FSA::se(pct_esc))

p1 <- ggplot(df_means, aes(x = dose, y = mn, group = Sex, color = Sex)) +
  geom_point(aes(shape = Sex), stroke = 1.5, size = 2) +
  geom_errorbar(aes(ymin = mn - sem, ymax = mn + sem)) +
  geom_smooth(aes(linetype = Sex), method = "lm", se = FALSE) +
  scale_y_continuous(limits = c(0, 100)) +
  scale_shape_manual(values = c("Female" = 1, "Male" = 4)) +
  scale_linetype_manual(values = c("Female" = "solid", "Male" = "dashed")) + 
  labs(x = "Dose in Gy",
       y = "Percent of adults leaving the cylinder") +
  theme_fullwidth()

p1

ggsave(filename = "./results/fig1alt_flt.jpg",
       plot = p1,
       width = 5.83,
       height = 3.5,
       units = "in",
       dpi = 300)

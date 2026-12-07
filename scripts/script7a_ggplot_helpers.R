library(tidyverse)

#### Create 2nd tibble for ovip plot to create sig. labels ################ #

# x-axis dose categories for p4 and p5 (also used in script7a sig. labels)
# LC replaces the 0 Gy group; TC replaces the ~6 Gy group
dose_lvls <- c("LC", "TC", "175", "210", "310", "420")

sig_letters  <- read_csv("./data/dose_labels.csv")
sig_letters
# # A tibble: 24 × 5
#    dose2 cohort Sex    label  ypos
#    <dbl> <chr>  <chr>  <chr> <dbl>
#  1     0 Run1   Female a       200
#  2     5 Run1   Female ab      100
#  3   175 Run1   Female c        75
#  4   210 Run1   Female bc       75
#  5   310 Run1   Female NA       NA
#  6   420 Run1   Female abc     110

# Recode 0 and 5 to LC and TC to match the x-axis of p4 in script7
# (dose_lvls is defined at the top of script7_ggplot.R)
sig_letters$dose2 <- as.character(sig_letters$dose2)
sig_letters$dose2[sig_letters$dose2 == "0"] <-"LC"
sig_letters$dose2[sig_letters$dose2 == "5"] <-"TC"

sig_letters$dose2 <- factor(sig_letters$dose2,
                            levels = c("LC", "TC", 175, 210, 310, 420),
                            labels = dose_lvls)

sig_letters <- sig_letters %>% 
  rename(cohort_name = cohort)

sig_letters$cohort_name[sig_letters$cohort_name == "Run1"] <- "Run 1"
sig_letters$cohort_name[sig_letters$cohort_name == "Run2"] <- "Run 2"

sig_letters <- sig_letters %>% 
  rename(sex = Sex)

sig_letters2 <- sig_letters %>% 
  mutate(ypos = 210)

saveRDS(sig_letters2,"./data/label_expt2_ovip_sig_lttrs.Rds")

#### Create 2nd tibble for pupa plot to create sig. labels ################ #

# Get data set from script1
df_dev <- readRDS("./data/dat_expt2_development.Rds")


# Create scaffold tibble--first get proper var names
# colnames(df_dev)
# [1] "Run"          "gy"           "sex"          "pupae_larvae"
# [5] "dose2"        "cohort"  

# assemble components
sexes <- c(rep("Female",6),rep("Male",6))

# Use the same ordered levels as the x-axis of p5 in script7
# (dose_lvls is defined at the top of script7_ggplot.R)
dose_levels <- dose_lvls
dose_levels
# [1] "LC"  "TC"  "175" "210" "310" "420"

labels_r1fem <- c("a","b","","","","")
labels_r1male <-  c("a","ab","bc","c"," "," ")
labels_r2fem <- c(" ","a","b"," "," "," ")
labels_r2male <- c(" ","a","a","a"," "," ")

# Assemble tibble
sig_labels <- tibble(
  cohort = c(rep("Run 1",12),rep("Run 2",12)),
  sex = c(rep(sexes,2)),
  dose2 = factor(rep(dose_levels,4), levels = dose_levels),
  label = c(labels_r1fem,labels_r1male,labels_r2fem,labels_r2male),
  ypos = rep(95,24)
)
# Levels: LC TC 175 210 310 420

saveRDS(sig_labels,"./data/label_expt2_pupaldev_sig_lttrs.Rds")

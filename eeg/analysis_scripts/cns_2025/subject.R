library(dplyr)
library(lme4)
library(Matrix)
library(lattice)
library(nlme)
library(lmerTest)
library(ggplot2)
library(reshape2)


setwd("/Volumes/data/projects/t2l/data/eeg/CNS_2025")
subj <- read.csv("participant_cleaned_cns_2025.csv")

#calculate range, mean, and sd of participants' ages
age_range <- range(subj$age)
print(age_range)

age_mean <- mean(subj$age, na.rm = TRUE)

age_sd <- sd(subj$age, na.rm = TRUE)

#count sex
group_count <- table(subj$group)
print(group_count)

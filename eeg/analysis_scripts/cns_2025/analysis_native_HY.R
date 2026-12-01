
library(dplyr)
library(lme4)
library(Matrix)
library(lattice)
library(nlme)
library(lmerTest)


setwd("/Volumes/data/projects/t2l/data/eeg/analysis/erpdir/NU_native")
main_folder <- "/Volumes/data/projects/t2l/data/eeg/analysis/erpdir/NU_native"
MMN_file_suffix <- "_task-t2loddball_100_250.txt"
LDN_file_suffix <- "_task-t2loddball_300_550.txt"

# Get a list of all subfolders (only immediate subfolders)
subfolders <- list.dirs(main_folder, recursive = FALSE)

#--------------
# Load and merge all individual MMN dataset
# Initialize a list to store data
all_data_MMN <- list()

#Loop through subjects
for (subfolder in subfolders) {
  # List files in the subfolder matching the suffix
  files <- list.files(
    path = subfolder, 
    pattern = paste0(MMN_file_suffix, "$"),  # Regex to match files ending with `_task-t2loddball_100_250.txt`
    full.names = TRUE                    # Return full paths to the files
  )
  
  # If matching files are found, read them
  if (length(files) > 0) {
    for (file_path in files) {
      data_MMN <- read.table(file_path, header = TRUE) # Read the file (adjust options as needed)
      all_data_MMN[[basename(file_path)]] <- data_MMN    # Store the data, keyed by file name
    }
  }
}

# Combine all data into one data frame MMN
combined_data_MMN <- do.call(rbind, all_data_MMN)

# remove subjects with bins lower than 10 (they are 6000, 6011, 6044, 6066 
#(6066's erp data doesn't exist at all, so we don't need to mark here))
subj_to_remove <- c("6000$", "6011$", "6044$")
combined_data_MMN <- combined_data_MMN %>%
  filter(!grepl(paste(subj_to_remove, collapse = "|"), ERPset))

#--------------
## Load and merge all individual LDN dataset
# Initialize a list to store data
all_data_LDN <- list()

#Loop through subjects
for (subfolder in subfolders) {
  # List files in the subfolder matching the suffix
  files <- list.files(
    path = subfolder, 
    pattern = paste0(LDN_file_suffix, "$"),  # Regex to match files ending with `_task-t2loddball_300_550.txt`
    full.names = TRUE                    # Return full paths to the files
  )
  
  # If matching files are found, read them
  if (length(files) > 0) {
    for (file_path in files) {
      data_LDN <- read.table(file_path, header = TRUE) # Read the file (adjust options as needed)
      all_data_LDN[[basename(file_path)]] <- data_LDN    # Store the data, keyed by file name
    }
  }
}

# Combine all data into one data frame MMN
combined_data_LDN <- do.call(rbind, all_data_LDN)

# remove subjects with bins lower than 10 (they are 6000, 6011, 6044, 6066 
#(6066's erp data doesn't exist at all, so we don't need to mark here))
subj_to_remove <- c("6000$", "6011$", "6044$")
combined_data_LDN <- combined_data_LDN %>%
  filter(!grepl(paste(subj_to_remove, collapse = "|"), ERPset))

#--------------
# Rename columns and merge all MMN and LDN dataframe into one dataframeI

# Rename the columns
colnames(combined_data_MMN) <- c("early_MMN", "channel", "channel_label", "bin_num", "condition","subject")
colnames(combined_data_LDN) <- c("late_LDN", "channel", "channel_label", "bin_num", "condition","subject")

# Merge two datasets and remove duplicate columns (channel, channel_label, condition, bin_label, and subject)
combined_data_MMN_LDN <- cbind(combined_data_MMN, late_LDN = combined_data_LDN$late_LDN)

# Rename the rows to numerical values
rownames(combined_data_MMN_LDN) <- 1:nrow(combined_data_MMN_LDN)

# Reorder columns
final_data <- combined_data_MMN_LDN %>% select(subject, channel, channel_label, early_MMN, late_LDN, condition, bin_num)

final_data$subject=as.factor(final_data$subject)
final_data$condition=as.factor(final_data$condition)
final_data$channel_label=as.factor(final_data$channel_label)

summary(final_data)

#Check the contrasts and Reorder the level (as native_stand = 0)
contrasts(final_data$condition)
final_data$condition <- factor(final_data$condition, levels = c("Native_stand","Native_deviant1","Native_deviant2"))
contrasts(final_data$condition)

#--------------
#Mixed effect model: estimates how early_MMN changes with conditions
#and it includes random intercepts for both subject and channel_label to account 
#for variability in early_MMN across these factors. 
#There's interaction between conditions and channels

model_early <- lmer(early_MMN ~ condition + (1 | subject), data = final_data)
summary(model_early)

#ANOVA: the effect of channel_label is not uniform across channel; certain channel
#show more differences compared to other channel
# for individual differences, we should look at which channel have the most effect
#through ERP lab scalp distribution
early_aov_model = aov(early_MMN~condition*channel_label+Error(subject/condition),data=final_data)
summary(early_aov_model)

#--------------
#Mixed effect model: estimates how late_LDN changes with conditions
#and it includes random intercepts for both subject and channel_label to account 
#for variability in late_LDN across these factors.
model_late <- lmer(late_LDN ~ condition + (1 | subject), data = final_data)
summary(model_late)

#ANOVA model
late_aov_model = aov(late_LDN~condition*channel_label+Error(subject/condition),data=final_data)
summary(late_aov_model)

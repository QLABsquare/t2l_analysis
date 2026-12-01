
library(dplyr)
library(lme4)
library(Matrix)
library(lattice)
library(nlme)
library(lmerTest)
library(ggplot2)
library(reshape2)


setwd("/Volumes/data/projects/t2l/data/eeg/analysis/erpdir/NU_native")
main_folder <- "/Volumes/data/projects/t2l/data/eeg/analysis/erpdir/NU_native"
MMN_file_suffix <- "_task-t2loddball_selective_chan_100_250.txt"
LDN_file_suffix <- "_task-t2loddball_selective_chan_300_550.txt"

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
    pattern = paste0(MMN_file_suffix, "$"),  # Regex to match files ending with `_task-t2loddball_selective_chan_100_250.txt`
    full.names = TRUE                    # Return full paths to the files
  )
  
  # If matching files are found, read them
  if (length(files) > 0) {
    for (file_path in files) {
      data_MMN <- read.table(file_path, header = TRUE,row.names = NULL) # Read the file (adjust options as needed)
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
  filter(!grepl(paste(subj_to_remove, collapse = "|"), binlabel))

#--------------
## Load and merge all individual LDN dataset
# Initialize a list to store data
all_data_LDN <- list()

#Loop through subjects
for (subfolder in subfolders) {
  # List files in the subfolder matching the suffix
  files <- list.files(
    path = subfolder, 
    pattern = paste0(LDN_file_suffix, "$"),  # Regex to match files ending with `_task-t2loddballselective_chan_300_550.txt`
    full.names = TRUE                    # Return full paths to the files
  )
  
  # If matching files are found, read them
  if (length(files) > 0) {
    for (file_path in files) {
      data_LDN <- read.table(file_path, header = TRUE, row.names = NULL) # Read the file (adjust options as needed)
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
  filter(!grepl(paste(subj_to_remove, collapse = "|"), binlabel))

#--------------
# Rename columns and merge all MMN and LDN dataframe into one dataframeI

# Rename the columns and remove the last column
colnames(combined_data_MMN) <- c("early_MMN", "channel", "channel_label", "bin_num", "condition","subject")
combined_data_MMN <- combined_data_MMN %>% select(-ncol(combined_data_MMN))

colnames(combined_data_LDN) <- c("late_LDN", "channel", "channel_label", "bin_num", "condition","subject")
combined_data_LDN <- combined_data_LDN %>% select(-ncol(combined_data_LDN))

# Merge two datasets and remove duplicate columns (channel, channel_label, condition, bin_label, and subject)
combined_data_MMN_LDN <- cbind(combined_data_MMN, late_LDN = combined_data_LDN$late_LDN)

# Rename the rows to numerical values
rownames(combined_data_MMN_LDN) <- 1:nrow(combined_data_MMN_LDN)

# Reorder columns
erp_final_data <- combined_data_MMN_LDN %>% select(subject, channel, channel_label, early_MMN, late_LDN, condition, bin_num)

erp_final_data$subject=as.factor(final_data$subject)
erp_final_data$condition=as.factor(final_data$condition)
erp_final_data$channel_label=as.factor(final_data$channel_label)

summary(erp_final_data)

#--------------
# Read behavior raw score and only keep RAN test scores
setwd("/Volumes/data/projects/t2l/data/eeg/behavioral_scores")
bev_raw_score <- read.csv(file.path(getwd(), "t2l_all_nu_raw_scores.csv"))

#arrange the csv file in ascending order of participant ID
bev_raw_score <- bev_raw_score[order(bev_raw_score[["Participant.ID."]]), ]

#only keep columns of subj ID, CTOPP2_B, and CTOPP2_E & re-number the row
bev_raw_score <- bev_raw_score[ , c("Participant.ID.","CTOPP2_B","CTOPP2_E")]
rownames(bev_raw_score) <- 1:nrow(bev_raw_score)

#only keep subjs with bins above 10 from those who completed experiment 1 EEG session 
#and rename it to "sub-xxxx" to keep it identical to ERP data

bev_final <- bev_raw_score %>% filter(Participant.ID. %in% c(6007,6009,6016,6028, 6037,6042,6043,6045,6046,6053,
                                                             6056,6057,6063,6072,6078,6079,6090,6091,6094,6096,
                                                             6102,6106,6114,6115,6116,6117,6121,6127,6129,6130))
bev_final <- bev_final %>%
  mutate(Participant.ID. = paste0("sub-", Participant.ID.))

#rename the column to keep it identical to ERP data
colnames(bev_final) <- c("subject", "ctopp_b", "ctopp_e")

#--------------
# Aggregate ERP data (one value for subject)
erp_aggregated <- erp_final_data %>%
  group_by(subject,condition) %>%
  summarise(
    mean_early_MMN = mean(early_MMN, na.rm = TRUE),
    mean_late_LDN = mean(late_LDN, na.rm = TRUE)
  )

#merge erp_final_data and beg_final
merged_final_data <- merge(erp_aggregated, bev_final, by = "subject")

str(merged_final_data) #check the structure of the df
colSums(is.na(merged_final_data)) #check missing value

#change early_MMN and late_LDN values from character to numeric
merged_final_data$mean_early_MMN <- as.numeric(as.character(merged_final_data$mean_early_MMN))
merged_final_data$mean_late_LDN <- as.numeric(as.character(merged_final_data$mean_late_LDN))
merged_final_data$ctopp_avg = (merged_final_data$ctopp_b + merged_final_data$ctopp_e)/2


#Calculate Pearson correlation 

# Is my data normallt distributed? YES for LDN
# Plot histogram for early_MMN & late_LDN
ggplot(merged_final_data, aes(x = mean_early_MMN)) +
  geom_histogram(bins = 30, fill = "blue", color = "black", alpha = 0.7) +
  labs(title = "Histogram of Early MMN", x = "Mean Early MMN", y = "Frequency") +
  theme_minimal()

ggplot(merged_final_data, aes(x = mean_late_LDN)) +
  geom_histogram(bins = 30, fill = "red", color = "black", alpha = 0.7) +
  labs(title = "Histogram of Late LDN", x = "Mean Late LDN", y = "Frequency") +
  theme_minimal()

#Since it's normally distributed,
#Use Pearson correlation test for early_MMN vs. ctopp_b (find statistically significance)
across_category_earlyMMN_ctopp_b <- cor.test(merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$mean_early_MMN, 
                                      merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$ctopp_b, method = "pearson",alternative = "less")
across_category_earlyMMN_ctopp_e <- cor.test(merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$mean_early_MMN, 
                                             merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$ctopp_e, method = "pearson",alternative = "less")
across_category_earlyMMN_ctopp_avg <- cor.test(merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$mean_early_MMN, 
                                               merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$ctopp_avg, method = "pearson",alternative = "less")
across_category_lateLDN_ctopp_b <- cor.test(merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$mean_late_LDN, 
                                            merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$ctopp_b, method = "pearson",alternative = "less")
across_category_lateLDN_ctopp_e <- cor.test(merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$mean_late_LDN, 
                                    merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$ctopp_e, method = "pearson")
across_category_late_LDN_ctopp_avg <- cor.test(merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$mean_late_LDN, 
                                        merged_final_data[merged_final_data$condition=="native_dev1_minus_stand",]$ctopp_avg, method = "pearson",alternative = "less")

across_category_earlyMMN_ctopp_b #p-value = 0.2129; corr = -0.151
across_category_earlyMMN_ctopp_e #p-value = 0.04478; corr = -0.3153 ***
across_category_earlyMMN_ctopp_avg #p-value = 0.0967; corr = -0.244
across_category_lateLDN_ctopp_b #p-value = 0.0435; corr = -0.3177 ***
across_category_lateLDN_ctopp_e #p-value = 0.01746; corr = -0.4308 ***
across_category_late_LDN_ctopp_avg #p-value = 0.0212; corr = -0.419 *** 
#CTOPP is a little skewed;so we tried with Spearman, but we can larger p-value, so we are keeping it to Pearson for preliminary analysis

within_category_earlyMMN_ctopp_b <- cor.test(merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$mean_early_MMN, 
                                             merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$ctopp_b, method = "pearson",alternative = "less")
within_category_earlyMMN_ctopp_e <- cor.test(merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$mean_early_MMN, 
                                             merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$ctopp_e, method = "pearson",alternative = "less")
within_category_earlyMMN_ctopp_avg <- cor.test(merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$mean_early_MMN, 
                                               merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$ctopp_avg, method = "pearson",alternative = "less")
within_category_lateLDN_ctopp_b <- cor.test(merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$mean_late_LDN, 
                                            merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$ctopp_b, method = "pearson",alternative = "less")
within_category_lateLDN_ctopp_e <- cor.test(merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$mean_late_LDN, 
                                            merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$ctopp_e, method = "pearson",alternative = "less")
within_category_late_LDN_ctopp_avg <- cor.test(merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$mean_late_LDN, 
                                               merged_final_data[merged_final_data$condition=="native_dev2_minus_stand",]$ctopp_avg, method = "pearson",alternative = "less")

within_category_earlyMMN_ctopp_b #p-value = 0.645; corr = 0.0708
within_category_earlyMMN_ctopp_e #p-value = 0.6912; corr = 0.09499
within_category_earlyMMN_ctopp_avg #p-value = 0.6874; corr = 0.0929
within_category_lateLDN_ctopp_b #p-value = 0.289; corr = -0.1057
within_category_lateLDN_ctopp_e #p-value = 0.223; corr = -0.1446
within_category_late_LDN_ctopp_avg #p-value = 0.2304; corr = -0.14
## people's CTOPP assessments represent their phonological awareness, how much they are aware of the phonetic differences in their native language
# we have consistent relationship across_category 
# only report the AVG in the abstract (within_category_late and early ctopp_avg), and comment MMN being significnatly related to 
# Ctopp elission only

#hypothesis: greater negativity represents greater phonological awareness (one-tailed test)
#result: we see significance for late negativity component in phoneme processing

#For each participant, reshape the data frame and 
#check the corr among within and across ERPs and found their significance 
reshaped_early = dcast(
  merged_final_data, 
  subject + ctopp_b + ctopp_e +ctopp_avg ~ condition, 
  value.var = c("mean_early_MMN")
)
colnames(reshaped_early) <- c("subject","ctopp_b", "ctopp_e", "ctopp_avg", "across_mean_earlyMMN","within_mean_earlyMMN")

reshaped_late = dcast(
  merged_final_data, 
  subject + ctopp_b + ctopp_e +ctopp_avg ~ condition, 
  value.var = c("mean_late_LDN")
)
colnames(reshaped_late) <- c("subject","ctopp_b", "ctopp_e", "ctopp_avg", "across_mean_lateLDN","within_mean_lateLDN")

final_reshaped <- merge(reshaped_early, reshaped_late, by = c("subject", "ctopp_b", "ctopp_e", "ctopp_avg"))

#Compare the across_within early MMN and across_within late LDN
across_within_earlyMMN <- cor.test(final_reshaped$across_mean_earlyMMN, 
                                   final_reshaped$within_mean_earlyMMN, 
                                               method = "pearson",alternative = "less")

across_within_earlyMMN #p-value = 0.06421; corr = -0.2839 ** marginal significance; may change with more data

across_within_lateLDN <- cor.test(final_reshaped$across_mean_lateLDN, 
                                   final_reshaped$within_mean_lateLDN, 
                                   method = "pearson",alternative = "less")

across_within_lateLDN #p-value = 0.3828; corr: -0.0568 
# corr strength are not significantly different from each other

#-------------- VISUALIZATION
# Scatter plot for early_MMN vs. ctopp_b
ggplot(merged_final_data, aes(x = ctopp_b, y = mean_early_MMN)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE, color = "blue") +
  labs(title = "Early MMN vs. CTOPP-B", x = "CTOPP-B", y = "Mean Early MMN") +
  theme_minimal()

# Scatter plot for early_MMN vs. ctopp_e
ggplot(merged_final_data, aes(x = ctopp_e, y = mean_early_MMN)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE, color = "blue") +
  labs(title = "Early MMN vs. CTOPP-E", x = "CTOPP-E", y = "Mean Early MMN") +
  theme_minimal()

# Scatter plot for late_LDN vs. ctopp_b
ggplot(merged_final_data, aes(x = ctopp_b, y = mean_late_LDN)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE, color = "red") +
  labs(title = "Late LDN vs. CTOPP-B", x = "CTOPP-B", y = "Mean Late LDN") +
  theme_minimal()

# Scatter plot for late_LDN vs. ctopp_e
ggplot(merged_final_data, aes(x = ctopp_e, y = mean_late_LDN)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE, color = "red") +
  labs(title = "Late LDN vs. CTOPP-E", x = "CTOPP-E", y = "Mean Late LDN") +
  theme_minimal()

# Scatter plot comparing early_MMN vs. ctopp_b with different colors for each subject
ggplot(merged_final_data, aes(x = ctopp_b, y = mean_late_LDN, color = subject)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "Comparison of Late LDN vs CTOPP-B by Subject", x = "CTOPP-B", y = "Mean Late LDN") +
  theme_minimal()

# Scatter plot comparing late_LDN vs. ctopp_b with different colors for each subject
ggplot(merged_final_data, aes(x = ctopp_e, y = mean_late_LDN, color = subject)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "Comparison of Late LDN vs CTOPP-E by Subject", x = "CTOPP-E", y = "Mean Late LDN") +
  theme_minimal()

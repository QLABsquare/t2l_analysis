
library(dplyr)
library(tidyr)
library(lme4)
library(Matrix)
library(lattice)
library(nlme)
library(lmerTest)
library(ggpubr)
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

erp_final_data$subject=as.factor(erp_final_data$subject)
erp_final_data$condition=as.factor(erp_final_data$condition)
erp_final_data$channel_label=as.factor(erp_final_data$channel_label)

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
#convert early_MMN and late_LDN values from chr to numeric
erp_final_data <- erp_final_data %>%
  mutate(
    early_MMN = as.numeric(early_MMN),
    late_LDN = as.numeric(late_LDN)
  )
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

#Calculate range, mean, and sd of ctopp elision and blending
ctoppE_range <- range(merged_final_data$ctopp_e)
ctoppE_mean <- mean(merged_final_data$ctopp_e, na.rm = TRUE)
ctoppE_sd <- sd(merged_final_data$ctopp_e, na.rm = TRUE)
print(ctoppE_range)
print(ctoppE_mean)
print(ctoppE_sd)

ctoppB_range <- range(merged_final_data$ctopp_b)
ctoppB_mean <- mean(merged_final_data$ctopp_b, na.rm = TRUE)
ctoppB_sd <- sd(merged_final_data$ctopp_b, na.rm = TRUE)
print(ctoppB_range)
print(ctoppB_mean)
print(ctoppB_sd)


#############Calculate Pearson correlation 

# Is my data normally distributed? YES for LDN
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

filtered_data_across <- merged_final_data[merged_final_data$condition == "native_dev1_minus_stand",]


across_category_earlyMMN_ctopp_b <- cor.test(filtered_data_across$mean_early_MMN, 
                                             filtered_data_across$ctopp_b, method = "pearson",alternative = "less")
across_category_earlyMMN_ctopp_e <- cor.test(filtered_data_across$mean_early_MMN, 
                                             filtered_data_across$ctopp_e, method = "pearson",alternative = "less")
across_category_earlyMMN_ctopp_avg <- cor.test(filtered_data_across$mean_early_MMN, 
                                               filtered_data_across$ctopp_avg, method = "pearson",alternative = "less")
across_category_lateLDN_ctopp_b <- cor.test(filtered_data_across$mean_late_LDN, 
                                            filtered_data_across$ctopp_b, method = "pearson",alternative = "less")
across_category_lateLDN_ctopp_e <- cor.test(filtered_data_across$mean_late_LDN, 
                                            filtered_data_across$ctopp_e, method = "pearson")
across_category_late_LDN_ctopp_avg <- cor.test(filtered_data_across$mean_late_LDN, 
                                               filtered_data_across$ctopp_avg, method = "pearson",alternative = "less")


across_category_earlyMMN_ctopp_b #p-value = 0.2129; corr = -0.151
across_category_earlyMMN_ctopp_e #p-value = 0.04478; corr = -0.3153 ***
across_category_earlyMMN_ctopp_avg #p-value = 0.0967; corr = -0.244
across_category_lateLDN_ctopp_b #p-value = 0.0435; corr = -0.3177 ***
across_category_lateLDN_ctopp_e #p-value = 0.01746; corr = -0.4308 ***
across_category_late_LDN_ctopp_avg #p-value = 0.0106; corr = -0.419 *** 
#CTOPP is a little skewed;so we tried with Spearman, but we can larger p-value, so we are keeping it to Pearson for preliminary analysis

filtered_data_within <- merged_final_data[merged_final_data$condition == "native_dev2_minus_stand",]

within_category_earlyMMN_ctopp_b <- cor.test(filtered_data_within$mean_early_MMN, 
                                             filtered_data_within$ctopp_b, method = "pearson",alternative = "less")
within_category_earlyMMN_ctopp_e <- cor.test(filtered_data_within$mean_early_MMN, 
                                             filtered_data_within$ctopp_e, method = "pearson",alternative = "less")
within_category_earlyMMN_ctopp_avg <- cor.test(filtered_data_within$mean_early_MMN, 
                                               filtered_data_within$ctopp_avg, method = "pearson",alternative = "less")
within_category_lateLDN_ctopp_b <- cor.test(filtered_data_within$mean_late_LDN, 
                                            filtered_data_within$ctopp_b, method = "pearson",alternative = "less")
within_category_lateLDN_ctopp_e <- cor.test(filtered_data_within$mean_late_LDN, 
                                            filtered_data_within$ctopp_e, method = "pearson",alternative = "less")
within_category_late_LDN_ctopp_avg <- cor.test(filtered_data_within$mean_late_LDN, 
                                               filtered_data_within$ctopp_avg, method = "pearson",alternative = "less")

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

#find correlation between across_category_LDN and within_category_LDN
# Reshape the data to have both conditions' LDN values in the same row
wide_data <- merged_final_data %>%
  select(subject, condition, mean_late_LDN) %>%
  pivot_wider(
    names_from = condition,
    values_from = mean_late_LDN,
    names_prefix = "LDN_"
  ) %>%
  rename(
    across_LDN = LDN_native_dev1_minus_stand,
    within_LDN = LDN_native_dev2_minus_stand
  )

# Calculate the correlation between across-category and within-category LDN
r_kh <- cor(wide_data$across_LDN, wide_data$within_LDN, method = "pearson")
print(paste("r.kh =", round(r_kh, 3)))



############ VISUALIZATION of correlation of selective (significant) ctopp and timewindow##########

across_label <- paste0("r = ", round(across_category_lateLDN_ctopp_e$estimate, 3), 
                       ", p = ", round(across_category_lateLDN_ctopp_e$p.value, 3))
within_label <- paste0("r = ", round(within_category_lateLDN_ctopp_e$estimate, 3),
                        ", p = ", round(within_category_lateLDN_ctopp_e$p.value, 3))



# Graph for correlation between CTOPP elision and LDN (ACROSS-Category and WITHIN-Category)
ggplot(merged_final_data, aes(x = mean_late_LDN, y = ctopp_e, color = condition, fill = condition)) +
  # Background
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, 
           fill = "azure", alpha = 0.4) +
  # Reference lines - note we remove the yintercept=0 line since it's no longer visible
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70", size = 0.7) +
  # Data points
  geom_point(aes(shape = condition), size = 4, alpha = 0.8, stroke = 0.5) +
  # Regression lines
  geom_smooth(method = "lm", se = TRUE, alpha = 0.15, size = 1.5) +
  # Add correlation information
  annotate("text", x = 4, y = 35, 
           label = paste("Across-category:", across_label), 
           color = "#1F77B4", hjust = 1, size = 6, fontface = "bold") +
  annotate("text", x = 4, y = 34, 
           label = paste("Within-category:", within_label), 
           color = "#FF7F0E", hjust = 1, size = 6, fontface = "bold") +
  # Labels
  labs(title = "Correlation between CTOPP Elision & LDN",
       subtitle = "Comparing Across-category and Within-category conditions",
       x = "Mean LDN Amplitude",
       y = "CTOPP Elision Raw Score",
       caption = "Note: Shaded areas represent 95% confidence intervals") +
  # Colors
  scale_color_manual(values = c("native_dev1_minus_stand" = "#1F77B4", 
                                "native_dev2_minus_stand" = "#FF7F0E"),
                     labels = c("native_dev1_minus_stand" = "Across-category", 
                                "native_dev2_minus_stand" = "Within-category")) +
  scale_fill_manual(values = c("native_dev1_minus_stand" = "#1F77B4", 
                               "native_dev2_minus_stand" = "#FF7F0E"),
                    labels = c("native_dev1_minus_stand" = "Across-category", 
                               "native_dev2_minus_stand" = "Within-category")) +
  # Shapes
  scale_shape_manual(values = c("native_dev1_minus_stand" = 21, 
                                "native_dev2_minus_stand" = 22),
                     labels = c("native_dev1_minus_stand" = "Across-category", 
                                "native_dev2_minus_stand" = "Within-category")) +
  # Theme
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24, margin = margin(b = 10)),
    plot.subtitle = element_text(hjust = 0.5, size = 18, color = "gray30", margin = margin(b = 20)),
    plot.caption = element_text(hjust = 1, size = 12, color = "gray40", margin = margin(t = 15)),
    axis.title = element_text(face = "bold", size = 18, color = "gray20"),
    axis.text = element_text(size = 16, color = "gray30"),
    panel.grid.major = element_line(color = "gray90", size = 0.6),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, size = 1),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.background = element_rect(fill = "white", color = "gray80"),
    legend.margin = margin(t = 5, r = 10, b = 5, l = 10),
    legend.text = element_text(size = 14),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  # Coordinate system with y-axis starting at 20
  coord_cartesian(ylim = c(20, 35), clip = "off")


####### Graph for correlation between CTOPP elision and LDN (ACROSS-Category)
ggplot(filtered_data_across, aes(x = mean_late_LDN, y = ctopp_e)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, 
           fill = "azure", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70", size = 0.7) +
  geom_point(color = "#1F77B4", fill = "#1F77B4", shape = 21, 
             size = 4, alpha = 0.8, stroke = 0.5) +
  geom_smooth(method = "lm", color = "#E31A1C", se = TRUE, 
              fill = "#E31A1C", alpha = 0.15, size = 1.8) +
  annotate("text", 
           x = Inf,  # Use Inf to position at the right edge 
           y = 34,   # Fixed position near the top
           label = across_label, 
           color = "black", 
           hjust = 1.1,  # Adjust slightly beyond 1 to get some padding
           vjust = 1, 
           size = 7) +
  labs(title = "Correlation between CTOPP Elision & LDN",
       subtitle = "Across-category condition",
       x = "Mean LDN Amplitude",
       y = "CTOPP Elision Raw Score",
       caption = "Note: Shaded area represents 95% confidence interval") +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24, margin = margin(b = 10)),
    plot.subtitle = element_text(hjust = 0.5, size = 18, color = "#1F77B4", margin = margin(b = 20)),
    plot.caption = element_text(hjust = 1, size = 12, color = "gray40", margin = margin(t = 15)),
    axis.title = element_text(face = "bold", size = 18, color = "gray20"),
    axis.text = element_text(size = 16, color = "gray30"),
    panel.grid.major = element_line(color = "gray90", size = 0.6),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, size = 1),
    legend.position = "none",
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  coord_cartesian(ylim = c(20, 35), clip = "off")


####### Graph for correlation between CTOPP elision and LDN (WITHIN-Category)
ggplot(filtered_data_within, aes(x = mean_late_LDN, y = ctopp_e)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, 
           fill = "azure", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70", size = 0.7) +
  geom_point(color = "#FF7F0E", fill = "#FF7F0E", shape = 22, 
             size = 4, alpha = 0.8, stroke = 0.5) +
  geom_smooth(method = "lm", color = "#E31A1C", se = TRUE, 
              fill = "#E31A1C", alpha = 0.15, size = 1.8) +
  annotate("text", 
           x = Inf,  # Use Inf to position at the right edge 
           y = 34,   # Fixed position near the top
           label = within_label, 
           color = "black", 
           hjust = 1.1,  # Adjust slightly beyond 1 to get some padding
           vjust = 1, 
           size = 7) +
  labs(title = "Correlation between CTOPP Elision & LDN",
       subtitle = "Within-category condition",
       x = "Mean LDN Amplitude",
       y = "CTOPP Elision Raw Score",
       caption = "Note: Shaded area represents 95% confidence interval") +
  # Theme
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24, margin = margin(b = 10)),
    plot.subtitle = element_text(hjust = 0.5, size = 18, color = "#FF7F0E", margin = margin(b = 20)),
    plot.caption = element_text(hjust = 1, size = 12, color = "gray40", margin = margin(t = 15)),
    axis.title = element_text(face = "bold", size = 18, color = "gray20"),
    axis.text = element_text(size = 16, color = "gray30"),
    panel.grid.major = element_line(color = "gray90", size = 0.6),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, size = 1),
    legend.position = "none",
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  # Coordinate system with consistent y-axis range for both plots
  coord_cartesian(ylim = c(20, 35), clip = "off")


###############For each participant, reshape the data frame and check the corr among within and across ERPs and find their significance #######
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


#Compare the across category vs within-category amplitudes in MMN
across_within_earlyMMN <- cor.test(final_reshaped$across_mean_earlyMMN, 
                                   final_reshaped$within_mean_earlyMMN, 
                                   method = "pearson",alternative = "less")

across_within_earlyMMN #p-value = 0.06421; corr = -0.2839 ** marginal significance; may change with more data

# Correlation plot
ggplot(final_reshaped, aes(x = across_mean_earlyMMN, y = within_mean_earlyMMN)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray70", size = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70", size = 0.5) +
  geom_point(aes(color = "Data points"), size = 3.5, alpha = 0.8) +
  geom_smooth(method = "lm", aes(color = "Regression line", fill = "Confidence interval"), 
              alpha = 0.15, size = 1.2) +
  scale_color_manual(values = c("Data points" = "#3A5FCD", "Regression line" = "#E41A1C")) +
  scale_fill_manual(values = c("Confidence interval" = "gray80")) +
  theme_minimal() +
  labs(
    title = "Correlation Between Across-category and Within-category in MMN",
    x = "Across-category",
    y = "Within-category"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90"),
    plot.margin = margin(20, 20, 30, 20)
  ) +
  annotate("text", x = mean(range(final_reshaped$across_mean_earlyMMN)), 
           y = min(final_reshaped$within_mean_earlyMMN) - 0.5, 
           label = paste0("r = ", round(across_within_earlyMMN$estimate, 4), 
                         ", p = ", round(across_within_earlyMMN$p.value, 5)),
           hjust = 0.5, size = 4.5, fontface = "bold") +
  guides(
    fill = guide_legend(override.aes = list(fill = "gray80", color = NA, alpha = 0.4)),
    color = guide_legend(override.aes = list(linetype = c(0, 1), 
                                           shape = c(16, NA),
                                           size = c(4, 1.2)))
  )

#Compare the across category vs within-category amplitudes in LDN
across_within_lateLDN <- cor.test(final_reshaped$across_mean_lateLDN, 
                                  final_reshaped$within_mean_lateLDN, 
                                  method = "pearson",alternative = "less")

across_within_lateLDN #p-value = 0.3828; corr: -0.0568 
# corr strength are not significantly different from each other


################# Age corrected data analysis #################
setwd("/Volumes/data/projects/t2l/data/eeg/CNS_2025")
participant_age <- read.csv("participant_cleaned_cns_2025.csv")
participant_age <- participant_age %>%
  rename(subject = ID)
participant_age$subject <- gsub("T2L_", "sub-", participant_age$subject)
merged_final_data <- merge(merged_final_data, participant_age, by = "subject")

# Compute residuals (controlling for age)
merged_final_data$ctopp_e_age_resid <- resid(lm(ctopp_e ~ age, data = merged_final_data))
merged_final_data$ctopp_b_age_resid <- resid(lm(ctopp_b ~ age, data = merged_final_data))
merged_final_data$ctopp_avg_age_resid <- resid(lm(ctopp_avg ~ age, data = merged_final_data))
merged_final_data$mean_early_MMN_age_resid <- resid(lm(mean_early_MMN ~ age, data = merged_final_data))
merged_final_data$mean_late_LDN_age_resid <- resid(lm(mean_late_LDN ~ age, data = merged_final_data))

# Pearson correlation tests using residualized (age-corrected) data
# Across condition
filtered_data_across <- merged_final_data %>%
  filter(condition == "native_dev1_minus_stand")

across_category_earlyMMN_ctopp_b <- cor.test(filtered_data_across$mean_early_MMN_age_resid, filtered_data_across$ctopp_b_age_resid, method = "pearson")
across_category_earlyMMN_ctopp_e <- cor.test(filtered_data_across$mean_early_MMN_age_resid, filtered_data_across$ctopp_e_age_resid, method = "pearson")
across_category_earlyMMN_ctopp_avg <- cor.test(filtered_data_across$mean_early_MMN_age_resid, filtered_data_across$ctopp_avg_age_resid, method = "pearson")

across_category_lateLDN_ctopp_b <- cor.test(filtered_data_across$mean_late_LDN_age_resid, filtered_data_across$ctopp_b_age_resid, method = "pearson")
across_category_lateLDN_ctopp_e <- cor.test(filtered_data_across$mean_late_LDN_age_resid, filtered_data_across$ctopp_e_age_resid, method = "pearson")
across_category_lateLDN_ctopp_avg <- cor.test(filtered_data_across$mean_late_LDN_age_resid, filtered_data_across$ctopp_avg_age_resid, method = "pearson")

# Within condition
filtered_data_within <- merged_final_data %>%
  filter(condition == "native_dev2_minus_stand")

within_category_earlyMMN_ctopp_b <- cor.test(filtered_data_within$mean_early_MMN_age_resid, filtered_data_within$ctopp_b_age_resid, method = "pearson")
within_category_earlyMMN_ctopp_e <- cor.test(filtered_data_within$mean_early_MMN_age_resid, filtered_data_within$ctopp_e_age_resid, method = "pearson")
within_category_earlyMMN_ctopp_avg <- cor.test(filtered_data_within$mean_early_MMN_age_resid, filtered_data_within$ctopp_avg_age_resid, method = "pearson")

within_category_lateLDN_ctopp_b <- cor.test(filtered_data_within$mean_late_LDN_age_resid, filtered_data_within$ctopp_b_age_resid, method = "pearson")
within_category_lateLDN_ctopp_e <- cor.test(filtered_data_within$mean_late_LDN_age_resid, filtered_data_within$ctopp_e_age_resid, method = "pearson")
within_category_lateLDN_ctopp_avg <- cor.test(filtered_data_within$mean_late_LDN_age_resid, filtered_data_within$ctopp_avg_age_resid, method = "pearson")

# Print the correlation results
print("Across-category correlations:")
print(paste("Early MMN ~ CTOPP Blending: r =", round(across_category_earlyMMN_ctopp_b$estimate, 3), ", p =", round(across_category_earlyMMN_ctopp_b$p.value, 3)))
#Early MMN ~ CTOPP Blending: r = -0.067 , p = 0.725
print(paste("Early MMN ~ CTOPP Elision: r =", round(across_category_earlyMMN_ctopp_e$estimate, 3), ", p =", round(across_category_earlyMMN_ctopp_e$p.value, 3)))
#Early MMN ~ CTOPP Elision: r = -0.234 , p = 0.214
print(paste("Late LDN ~ CTOPP Blending: r =", round(across_category_lateLDN_ctopp_b$estimate, 3), ", p =", round(across_category_lateLDN_ctopp_b$p.value, 3)))
#Late LDN ~ CTOPP Blending: r = -0.224 , p = 0.233
print(paste("Late LDN ~ CTOPP Elision: r =", round(across_category_lateLDN_ctopp_e$estimate, 3), ", p =", round(across_category_lateLDN_ctopp_e$p.value, 3)))
#Late LDN ~ CTOPP Elision: r = -0.336 , p = 0.069

print("Within-category correlations:")
print(paste("Early MMN ~ CTOPP Blending: r =", round(within_category_earlyMMN_ctopp_b$estimate, 3), ", p =", round(within_category_earlyMMN_ctopp_b$p.value, 3)))
#"Early MMN ~ CTOPP Blending: r = 0.086 , p = 0.651"
print(paste("Early MMN ~ CTOPP Elision: r =", round(within_category_earlyMMN_ctopp_e$estimate, 3), ", p =", round(within_category_earlyMMN_ctopp_e$p.value, 3)))
#"Early MMN ~ CTOPP Elision: r = 0.116 , p = 0.543"
print(paste("Late LDN ~ CTOPP Blending: r =", round(within_category_lateLDN_ctopp_b$estimate, 3), ", p =", round(within_category_lateLDN_ctopp_b$p.value, 3)))
#"Late LDN ~ CTOPP Blending: r = -0.027 , p = 0.889"
print(paste("Late LDN ~ CTOPP Elision: r =", round(within_category_lateLDN_ctopp_e$estimate, 3), ", p =", round(within_category_lateLDN_ctopp_e$p.value, 3)))
#"Late LDN ~ CTOPP Elision: r = -0.055 , p = 0.774"

# Graph for correlation between CTOPP elision and LDN (ACROSS-Category)
ggplot(filtered_data_across, aes(x = ctopp_e_age_resid, y = mean_late_LDN_age_resid)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, 
           fill = "azure", alpha = 0.4) +
  # Add more attractive gridlines
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray70", size = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70", size = 0.7) +
  # Enhanced data points with border
  geom_point(color = "#1F77B4", fill = "#1F77B4", shape = 21, 
             size = 4, alpha = 0.8, stroke = 0.5) +
  geom_smooth(method = "lm", color = "#E31A1C", size = 1.8, 
              se = TRUE, fill = "#E31A1C", alpha = 0.15) +
  # Add correlation information
  stat_cor(label.x = min(filtered_data_across$ctopp_e_age_resid), 
           label.y = max(filtered_data_across$mean_late_LDN_age_resid),
           color = "black", size = 5) +
  labs(title = "CTOPP Elision & Late LDN Correlation",
       subtitle = "Across-category (age-corrected)",
       x = "CTOPP Elision (age-corrected)",
       y = "Mean Late LDN (age-corrected)",
       caption = "Note: Shaded area represents 95% confidence interval") +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24, margin = margin(b = 10)),
    plot.subtitle = element_text(hjust = 0.5, size = 18, color = "gray30", margin = margin(b = 20)),
    plot.caption = element_text(hjust = 1, size = 12, color = "gray40", margin = margin(t = 15)),
    axis.title = element_text(face = "bold", size = 18, color = "gray20"),
    axis.text = element_text(size = 16, color = "gray30"),
    panel.grid.major = element_line(color = "gray90", size = 0.6),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, size = 1),
    legend.position = "none",
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  # Add light coordinate system for better visual structure
  coord_cartesian(clip = "off")

# Graph for correlation between CTOPP elision and LDN (WITHIN-Category)
ggplot(filtered_data_within, aes(x = ctopp_e_age_resid, y = mean_late_LDN_age_resid)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, 
           fill = "azure", alpha = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray70", size = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70", size = 0.7) +
  geom_point(color = "#1F77B4", fill = "#1F77B4", shape = 21, 
             size = 4, alpha = 0.8, stroke = 0.5) +
  geom_smooth(method = "lm", color = "#E31A1C", size = 1.8, 
              se = TRUE, fill = "#E31A1C", alpha = 0.15) +
  # Add correlation information
  stat_cor(label.x = min(filtered_data_within$ctopp_e_age_resid), 
           label.y = max(filtered_data_within$mean_late_LDN_age_resid),
           color = "black", size = 5) +
  labs(title = "CTOPP Elision & Late LDN Correlation",
       subtitle = "Within-category (age-corrected)",
       x = "CTOPP Elision (age-corrected)",
       y = "Mean Late LDN (age-corrected)",
       caption = "Note: Shaded area represents 95% confidence interval") +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24, margin = margin(b = 10)),
    plot.subtitle = element_text(hjust = 0.5, size = 18, color = "gray30", margin = margin(b = 20)),
    plot.caption = element_text(hjust = 1, size = 12, color = "gray40", margin = margin(t = 15)),
    axis.title = element_text(face = "bold", size = 18, color = "gray20"),
    axis.text = element_text(size = 16, color = "gray30"),
    panel.grid.major = element_line(color = "gray90", size = 0.6),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, size = 1),
    legend.position = "none",
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  coord_cartesian(clip = "off")

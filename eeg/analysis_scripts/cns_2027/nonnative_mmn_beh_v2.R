# v2 of nonnative_mmn_beh.R (10/30/2026)
#   - site (6xxx vs 8xxx) added as a covariate to the schedule and MMN->behavior models
#   - leading MMN test is the deviant x schedule interaction
#   - start and interval are tested in separate models (no start x interval factorial)
#   - MMN -> behavior: outcome ~ D1 + site + mmn * start (and * interval)
#   - fixed participant-specific all-schedules figure saving the ROI plot
#   - MMN all-schedules figures: stars for MMN vs 0, brackets for across vs within
#   - MEQ (chronotype) as a participant-level moderator of the leading test and behavior
#   - MEQ as a covariate in the MMN -> behavior, per-deviant MMN, A+D vs B+E and
#     behavioral schedule models
#   - figure: across - within MMN by MEQ and interval, top-5 channels (t2l_mmn_meq_interval_interaction.png)
#   - figure: % of participants with each channel in their top 5 (t2l_top5_channel_probability_scalp.png)
#   - sensitivity: PSQI as a covariate of the MMN x MEQ x interval model

library(dplyr)
library(tidyr)
library(lme4)
library(Matrix)
library(lattice)
library(nlme)
library(lmerTest)
library(stringr)
library(readr)
library(ggplot2)


# Set T2L_ROOT to run on the server (e.g. /nas/projects/t2l); defaults to the Mac mount
root <- Sys.getenv("T2L_ROOT", "/Volumes/data/projects/t2l")
main_folder <- file.path(root, "analysis/eeg/analysis/erpdir")
setwd(main_folder)
amp_file_suffix <- "_task-t2loddball_nonnative_150_250.txt"

# Get a list of all subfolders (only immediate subfolders)
subfolders <- list.dirs(main_folder, recursive = FALSE)

####################################################
# Load and merge all individual MMN dataset (for nonnative)
####################################################

# Define subjects to remove 
# (excluded participants after preprocessing and DLD participants - waiting for final participant lists from UD (08/24/2026))
subj_to_remove <- c("sub-6007", "sub-6011", "sub-6044", "sub-6053", "sub-6063",
                    "sub-6095", "sub-6114", "sub-6142", "sub-6171", "sub-6174", 
                    "sub-6175", "sub-6178", "sub-6204",
                    "sub-6188", "sub-8001", "sub-8005", "sub-8012", "sub-8017", 
                    "sub-8086", "sub-8087", "sub-8108", "sub-8123", "sub-8125",
                    "sub-8113", "sub-8118", "sub-8160")

                    ## removed 6095 and 8012 as they speak south asian languages

# Initialize a list to store data
all_data_amp <- list()

# Loop through subjects
for (subfolder in subfolders) {
  subject_id <- basename(subfolder)
    if (subject_id %in% subj_to_remove) {
    next
  }
    files <- list.files(
    path = subfolder, 
    pattern = paste0(amp_file_suffix, "$"),
    full.names = TRUE
  )
    if (length(files) > 0) {
    for (file_path in files) {
      data_amp <- read.table(file_path, header = TRUE)
      all_data_amp[[basename(file_path)]] <- data_amp
    }
  }
}

# Combine all data into one data frame amp
combined_data_amp <- bind_rows(all_data_amp, .id = "file_name")

# Restructure the dataframe by subject, condition, bin number, channel label, and value
final_data_amp <- combined_data_amp %>%
  mutate(subject = str_extract(file_name, "\\d+")) %>%
  select(-file_name, -ERPset) %>%
  pivot_longer(cols = -subject, names_to = "variable", values_to = "value") %>%
  filter(!is.na(value)) %>%
  mutate(
    bin_num = str_extract(variable, "bin\\d+"),
    condition = case_when(
      str_detect(variable, "stand") ~ "Nonnative_stand",
      str_detect(variable, "deviant1") ~ "Nonnative_deviant1",
      str_detect(variable, "deviant2") ~ "Nonnative_deviant2"
    ),
    channel = str_extract(variable, "[^_]+$")
  ) %>%
  filter(!is.na(condition)) %>%
  select(subject, condition, bin_num, channel, value)

# save it as csv
output_dir <- file.path(root, "analysis/eeg/analysis_scripts/cns_2027")
write.csv(final_data_amp, file.path(output_dir, "t2l_td_amplitudes_clean_across_sites.csv"), row.names = FALSE)

# categorize subject, condition, bin_num, and channel_label
final_data_amp$subject=as.factor(final_data_amp$subject)
final_data_amp$condition=as.factor(final_data_amp$condition)
final_data_amp$bin_num=as.factor(final_data_amp$bin_num)
final_data_amp$channel=as.factor(final_data_amp$channel)

summary(final_data_amp)

#Check the contrasts and Reorder the level (as native_stand = 0)
contrasts(final_data_amp$condition)
final_data_amp$condition <- factor(final_data_amp$condition, levels = c("Nonnative_stand","Nonnative_deviant1","Nonnative_deviant2"))

####################################################
# Convert amplitudes to MMNs
####################################################

combined_mmn <- final_data_amp %>%
  select(subject, channel, bin_num, value) %>%
  pivot_wider(names_from = bin_num, values_from = value) %>%
  rename(std_amp = bin1, dev1_amp = bin2, dev2_amp = bin3) %>%
  mutate(
    dev1_diff = dev1_amp - std_amp,   # across-category: bin2 - bin1
    dev2_diff = dev2_amp - std_amp    # within-category: bin3 - bin1
  )

write.csv(combined_mmn, file.path(output_dir, "t2l_td_mmn_clean_across_sites.csv"), row.names = FALSE)

# ####################################################
# #ANOVA: the effect of channel_label is not uniform across channel; certain channel
# #show more differences compared to other channel
# # for individual differences, we should look at which channel have the most effect
# #through ERP lab scalp distribution
# ####################################################

library(afex)

long <- combined_mmn %>%
  select(subject, channel, dev1_diff, dev2_diff) %>%
  pivot_longer(c(dev1_diff, dev2_diff),
               names_to = "deviant", values_to = "mmn")

aov_2way <- aov_ez("subject", "mmn", long, within = c("deviant", "channel"))
summary(aov_2way)

# Univariate Type III Repeated-Measures ANOVA Assuming Sphericity
# 
#                  Sum Sq num Df Error SS den Df F value    Pr(>F)    
# (Intercept)     3090.84      1   8587.5     92 33.1128 1.132e-07 ***
# deviant          136.55      1   7187.7     92  1.7477    0.1894    
# channel          712.07     29   6633.3   2668  9.8759 < 2.2e-16 ***
# deviant:channel  158.18     29   5885.2   2668  2.4728 2.127e-05 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# 
# Mauchly Tests for Sphericity
# 
#                 Test statistic p-value
# channel             2.6015e-18       0
# deviant:channel     3.8235e-19       0
# 
# 
# Greenhouse-Geisser and Huynh-Feldt Corrections
#  for Departure from Sphericity
# 
#                  GG eps Pr(>F[GG])    
# channel         0.14840  5.082e-08 ***
# deviant:channel 0.13622    0.04492 *  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
#                    HF eps   Pr(>F[HF])
# channel         0.1565853 2.383977e-08
# deviant:channel 0.1430969 4.200370e-02

# ####################################################
# which channels are showing the strongest across > within differences and compare that to a priori channels
# ####################################################
roi_apriori <- c("F3", "Fz", "F4", "FC1", "FC2")

results_diff <- combined_mmn %>%
  mutate(diff = dev1_diff - dev2_diff) %>%
  group_by(channel) %>%
  summarise(
    n_subjects  = sum(!is.na(diff)),
    mean_across = mean(dev1_diff, na.rm = TRUE),
    mean_within = mean(dev2_diff, na.rm = TRUE),
    mean_amp    = mean(diff, na.rm = TRUE),  
    sd_amp      = sd(diff, na.rm = TRUE),
    se_amp      = sd_amp / sqrt(n_subjects),
    t_stat      = mean_amp / se_amp,
    df          = n_subjects - 1,
    p_value     = 2 * pt(-abs(t_stat), df = df),
    dz          = mean_amp / sd_amp,
    r_aw        = cor(dev1_diff, dev2_diff, use = "complete.obs"),
    .groups = "drop"
  ) %>%
  mutate(
    p_fdr           = p.adjust(p_value, method = "fdr"),
    sig_uncorrected = p_value < 0.05,
    sig_fdr         = p_fdr < 0.05,
    sig_mmn         = sig_fdr & mean_amp < 0,
    in_roi          = channel %in% roi_apriori
  ) %>%
  arrange(mean_amp) # strongest across > within at the top

print(results_diff, n = 30)
# ####################################################
# # t-test to find the significant channel for MMN (in replace of mass univariate ERP toolbox)
# ####################################################

# Test 1: Is Dev 1 (across) MMN significantly different from zero?
results_dev1 <- combined_mmn %>%
  group_by(channel) %>%
  summarise(
    n_subjects = sum(!is.na(dev1_diff)),
    mean_amp = mean(dev1_diff, na.rm = TRUE),
    sd_amp = sd(dev1_diff, na.rm = TRUE),
    se_amp = sd_amp / sqrt(n_subjects),
    t_stat = mean_amp / se_amp,
    df = n_subjects - 1,
    p_value = 2 * pt(-abs(t_stat), df = df)
  ) %>%
  ungroup() %>%
  mutate(
    p_fdr           = p.adjust(p_value, method = "fdr"),
    sig_uncorrected = p_value < 0.05,
    sig_fdr         = p_fdr < 0.05,
    sig_mmn         = sig_fdr & mean_amp < 0
  ) %>%
  arrange(p_value)

# Test 2: Is Dev 2 (within) MMN significantly different from zero?
  results_dev2 <- combined_mmn %>%
    group_by(channel) %>%
    summarise(
      n_subjects = sum(!is.na(dev2_diff)),
      mean_amp = mean(dev2_diff, na.rm = TRUE),
      sd_amp = sd(dev2_diff, na.rm = TRUE),
      se_amp = sd_amp / sqrt(n_subjects),
      t_stat = mean_amp / se_amp,
      df = n_subjects - 1,
      p_value = 2 * pt(-abs(t_stat), df = df)
    ) %>%
    ungroup() %>%
    mutate(
      p_fdr           = p.adjust(p_value, method = "fdr"),
      sig_uncorrected = p_value < 0.05,
      sig_fdr         = p_fdr < 0.05,
      sig_mmn         = sig_fdr & mean_amp < 0
    ) %>%
    arrange(p_value)

# Significant, negative-going channels
sig_channels_dev1 <- results_dev1 %>% filter(sig_mmn) %>% pull(channel)
sig_channels_dev2 <- results_dev2 %>% filter(sig_mmn) %>% pull(channel)

print(sig_channels_dev1)
print(sig_channels_dev2)

# ROI for individual differences
roi <- intersect(sig_channels_dev1, sig_channels_dev2)
print(roi)

# Save the merged file with difference amplitude as a csv file
write.csv(results_dev1, file.path(output_dir, "t2l_group_ttest_across_MMN_statistics.csv"), row.names = FALSE)
write.csv(results_dev2, file.path(output_dir, "t2l_group_ttest_within_MMN_statistics.csv"), row.names = FALSE)

# ####################################################
# # Visualize the significant channels
# ####################################################

library(akima)

# Define 30-channel positions
channel_positions <- data.frame(
  channel = c("Fp1", "Fp2", "F7", "F3", "Fz", "F4", "F8",
              "FT9", "FC5", "FC1", "FC2", "FC6", "FT10",
              "T7", "C3", "Cz", "C4", "T8",
              "CP5", "CP1", "CP2", "CP6",
              "P7", "P3", "Pz", "P4", "P8",
              "O1", "Oz", "O2"),
  x = c(
    -0.25, 0.25,
    -0.7, -0.45, 0, 0.45, 0.7,
    -0.85, -0.6, -0.3, 0.3, 0.6, 0.85,
    -0.75, -0.5, 0, 0.5, 0.75,
    -0.6, -0.3, 0.3, 0.6,
    -0.7, -0.45, 0, 0.45, 0.7,
    -0.25, 0, 0.25
  ),
  y = c(
    0.9, 0.9,
    0.6, 0.7, 0.75, 0.7, 0.6,
    0.3, 0.4, 0.45, 0.45, 0.4, 0.3,
    0, 0, 0.05, 0, 0,
    -0.35, -0.3, -0.3, -0.35,
    -0.55, -0.5, -0.45, -0.5, -0.55,
    -0.85, -0.9, -0.85
  )
)

#### Simple plotting function (with bonferroni corrected p-value)
amp_range <- range(c(results_dev1$mean_amp, results_dev2$mean_amp), na.rm = TRUE)

plot_scalp_fdr <- function(ttest_data, title = "MMN Scalp Distribution", limits = NULL) {

  plot_data <- channel_positions %>%
    left_join(ttest_data, by = "channel") %>%
    mutate(mean_amp    = ifelse(is.na(mean_amp), 0, mean_amp),
           significant = coalesce(sig_mmn, FALSE))

  # Interpolate for smooth colors
  interp_grid <- interp(x = plot_data$x, y = plot_data$y, z = plot_data$mean_amp,
                        xo = seq(-1.2, 1.2, length = 200),
                        yo = seq(-1.2, 1.2, length = 200),
                        linear = FALSE, extrap = TRUE)

  # Convert to dataframe
  interp_df <- expand.grid(x = interp_grid$x, y = interp_grid$y) %>%
    mutate(z = as.vector(interp_grid$z),
           dist = sqrt(x^2 + y^2),
           z = ifelse(dist > 1.0, NA, z))  # Mask outside head

  # Create plot
  ggplot() +
    geom_raster(data = interp_df, aes(x = x, y = y, fill = z), interpolate = TRUE) +
    annotate("path", x = cos(seq(0, 2*pi, length = 100)),
             y = sin(seq(0, 2*pi, length = 100)), size = 1.5) +
    annotate("path", x = c(0, -0.1, 0.1, 0), y = c(1.1, 1, 1, 1.1), size = 1.5) +
    annotate("path", x = c(-1, -1.1, -1.1, -1), y = c(0.2, 0.2, -0.2, -0.2), size = 1.5) +
    annotate("path", x = c(1, 1.1, 1.1, 1), y = c(0.2, 0.2, -0.2, -0.2), size = 1.5) +
    geom_point(data = plot_data, aes(x = x, y = y),
               size = 1, color = "black", fill = "black", shape = 21, stroke = 1) +
    geom_point(data = filter(plot_data, significant), aes(x = x, y = y),
               size = 3.5, color = "black", fill = "white", shape = 21, stroke = 1) +
    geom_text(data = plot_data, aes(x = x, y = y, label = channel),
              size = 2, vjust = 2.5, color = "black") +
    scale_fill_gradientn(
      colors = c("#482878", "#3E4A89", "#26828E", "#1F9E89", "#B5DE2B", "#FDE724"),
      na.value = "transparent",
      limits = limits,
      oob = scales::squish,
      name = "MMN amplitude (µV)"
    ) +
    coord_fixed(xlim = c(-1.3, 1.3), ylim = c(-1.1, 1.3)) +
    theme_void() +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, size = 16, face = "bold")) +
    labs(title = title)
}

# Generate plots
p1_fdr <- plot_scalp_fdr(results_dev1,
                         "Across Deviant - Standard Difference: MMN (150-250ms) \n\n FDR corrected (q < .05)",
                         limits = amp_range)
p2_fdr <- plot_scalp_fdr(results_dev2,
                         "Within Deviant - Standard Difference: MMN (150-250ms) \n\n FDR corrected (q < .05)",
                         limits = amp_range)

print(p1_fdr)
print(p2_fdr)

ggsave(file.path(output_dir, "t2l_group_across_MMN_scalp_fdr_corrected.png"),
       p1_fdr, width = 8, height = 8, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "t2l_group_within_MMN_scalp_fdr_corrected.png"),
       p2_fdr, width = 8, height = 8, dpi = 300, bg = "white")

##############################################
# Among FDR selected significant channels,
# extract top 5 most negative MMNs per deviants per participant and save it as .csv file
##############################################
sig_channels_both <- intersect(sig_channels_dev1, sig_channels_dev2)
print(sig_channels_both)

# one set of 5 channels per participant, ranked on the COMBINED MMN
n_top   <- 5
top_chan <- combined_mmn %>%
  filter(channel %in% sig_channels_both) %>%
  mutate(mmn_combined = (dev1_diff + dev2_diff) / 2) %>%
  group_by(subject) %>%
  slice_min(mmn_combined, n = n_top, with_ties = FALSE) %>%
  mutate(rank = row_number()) %>%
  ungroup() %>%
  select(subject, rank, channel)

# apply that same set to both deviants
top_long <- combined_mmn %>%
  inner_join(top_chan, by = c("subject", "channel")) %>%
  select(subject, rank, channel, across = dev1_diff, within = dev2_diff) %>%
  pivot_longer(c(across, within), names_to = "deviant", values_to = "mmn") %>%
  arrange(subject, deviant, rank)

write.csv(top_long, file.path(output_dir, "t2l_top5_mmn_channels_per_subject.csv"),
          row.names = FALSE)


####################################################
# Visualization of MMN and training schedule relationship
#   dat_roi  = a priori channels F3, Fz, F4, FC1, FC2
#   dat_top  = individualized top-5 channels per subject
####################################################
library(emmeans)

grp_use <- c("a", "b", "d", "e")
roi_use <- c("F3", "Fz", "F4", "FC1", "FC2")   # a priori ROI

participant_info <- read.csv(file.path(output_dir, "participant_info.csv")) %>%
  rename(subject = participant_id) %>%
  mutate(subject = as.character(subject),
         site    = factor(substr(subject, 1, 1)))   # recording site: 6xxx vs 8xxx

# function to make either full dataframe for a priori channels or individually selected channels
make_dat <- function(chan_src, n_keep) {
  chan_src %>%
    mutate(subject = as.character(subject)) %>%
    inner_join(participant_info, by = "subject") %>%
    group_by(subject, site, training_schedule, deviant) %>%
    summarise(n_chan   = sum(!is.na(mmn)),
              channels = paste(channel, collapse = "+"),
              mmn      = mean(mmn, na.rm = TRUE), .groups = "drop") %>%
    filter(n_chan == n_keep) %>%
    mutate(
      start = factor(case_when(training_schedule %in% c("a","b","c") ~ "AM",
                               training_schedule %in% c("d","e","f") ~ "PM"),
                     levels = c("AM","PM")),
      interval = factor(case_when(training_schedule %in% c("a","d") ~ "24h",
                                  training_schedule %in% c("c","f") ~ "12h",
                                  training_schedule %in% c("b","e") ~ "split"),
                        levels = c("24h","split","12h")),
      deviant = factor(deviant, levels = c("across", "within"),
                       labels = c("Across-category", "Within-category")),
      grp = factor(case_when(training_schedule %in% c("a", "d") ~ "A + D (24 h)",
                             training_schedule %in% c("b", "e") ~ "B + E (split)"),
                   levels = c("A + D (24 h)", "B + E (split)")))
}

# ---- 1) a priori ROI ----
roi_chan <- combined_mmn %>%
  filter(channel %in% roi_use) %>%
  select(subject, channel, across = dev1_diff, within = dev2_diff) %>%
  pivot_longer(c(across, within), names_to = "deviant", values_to = "mmn")

dat_roi <- make_dat(roi_chan, length(roi_use))

# ---- 2) individualized top-5 channels ----
dat_top <- make_dat(top_long, n_top)

####################################################
# Probability map: % of participants with each channel among their top 5
#   (participants in dat_top; only channels significant for both deviants were eligible)
####################################################
top_pct <- top_chan %>%
  filter(subject %in% dat_top$subject) %>%
  count(channel, name = "n_sel") %>%
  mutate(channel = as.character(channel)) %>%
  right_join(tibble(channel = channel_positions$channel), by = "channel") %>%
  mutate(n_sel    = coalesce(n_sel, 0L),
         pct      = 100 * n_sel / n_distinct(dat_top$subject),
         eligible = channel %in% as.character(sig_channels_both)) %>%
  arrange(desc(pct))
print(top_pct, n = 30)

plot_scalp_pct <- function(pct_data, title) {
  plot_data <- channel_positions %>% left_join(pct_data, by = "channel")

  interp_grid <- interp(x = plot_data$x, y = plot_data$y, z = plot_data$pct,
                        xo = seq(-1.2, 1.2, length = 200),
                        yo = seq(-1.2, 1.2, length = 200),
                        linear = FALSE, extrap = TRUE)

  interp_df <- expand.grid(x = interp_grid$x, y = interp_grid$y) %>%
    mutate(z = as.vector(interp_grid$z),
           dist = sqrt(x^2 + y^2),
           z = ifelse(dist > 1.0, NA, z))  # Mask outside head

  ggplot() +
    geom_raster(data = interp_df, aes(x = x, y = y, fill = z), interpolate = TRUE) +
    annotate("path", x = cos(seq(0, 2*pi, length = 100)),
             y = sin(seq(0, 2*pi, length = 100)), size = 1.5) +
    annotate("path", x = c(0, -0.1, 0.1, 0), y = c(1.1, 1, 1, 1.1), size = 1.5) +
    annotate("path", x = c(-1, -1.1, -1.1, -1), y = c(0.2, 0.2, -0.2, -0.2), size = 1.5) +
    annotate("path", x = c(1, 1.1, 1.1, 1), y = c(0.2, 0.2, -0.2, -0.2), size = 1.5) +
    geom_point(data = plot_data, aes(x = x, y = y),
               size = 1, color = "black", fill = "black", shape = 21, stroke = 1) +
    geom_point(data = filter(plot_data, eligible), aes(x = x, y = y),
               size = 3.5, color = "black", fill = "white", shape = 21, stroke = 1) +
    # labels below each electrode, above it for the occipital row so the head outline doesn't cover them
    geom_text(data = mutate(plot_data, label_y = ifelse(y < -0.8, y + 0.045, y - 0.045),
                            label_vjust = ifelse(y < -0.8, 0, 1)),
              aes(x = x, y = label_y, vjust = label_vjust, label = sprintf("%s\n%.0f%%", channel, pct)),
              size = 2, lineheight = 0.9, color = "black") +
    scale_fill_gradientn(
      colors = c("#482878", "#3E4A89", "#26828E", "#1F9E89", "#B5DE2B", "#FDE724"),
      na.value = "transparent",
      limits = c(0, max(pct_data$pct)),
      oob = scales::squish,
      name = "%"
    ) +
    coord_fixed(xlim = c(-1.3, 1.3), ylim = c(-1.1, 1.3)) +
    theme_void() +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.caption = element_text(hjust = 0.5),
          plot.margin = margin(5, 30, 5, 5)) +
    labs(title = title,
         caption = "White circles = eligible channels (FDR-significant MMN for both deviants).")
}

p_top_pct <- plot_scalp_pct(top_pct,
                            paste0("Participant-specific top 5 MMN channels \n\n % of participants (n = ",
                                   n_distinct(dat_top$subject), ")"))
print(p_top_pct)
ggsave(file.path(output_dir, "t2l_top5_channel_probability_scalp.png"),
       p_top_pct, width = 8, height = 8, dpi = 300, bg = "white")

# set y-axis
mmn_lim <- range(c(dat_roi$mmn, dat_top$mmn), na.rm = TRUE)

# y-axis label per analysis
y_lab <- c(ROI  = "MMN (µV; mean of F3/Fz/F4/FC1/FC2) \n (more negative = larger, plotted up)",
           Participant_specific = "MMN (µV; mean of top 5 channels) \n (more negative = larger, plotted up)")

####################################################
# MMN: all schedules
####################################################
qlab_blue  <- "#287bbf"
qlab_green <- "#056839"
qlab_color     <- c(qlab_blue, qlab_green)

p_stars <- function(p) case_when(p < .001 ~ "***", p < .01 ~ "**", p < .05 ~ "*", TRUE ~ "")

plot_mmn_all <- function(dat, tag) {
  # stars: MMN vs 0 in each schedule x deviant cell, BH-FDR across the 12 cells
  sum_dat <- dat %>%
    group_by(start, interval, deviant) %>%
    summarise(n = n(), m = mean(mmn), ci = qt(.975, n - 1) * sd(mmn)/sqrt(n),
              p = t.test(mmn)$p.value, .groups = "drop") %>%
    mutate(p_fdr = p.adjust(p, "BH"), stars = p_stars(p_fdr))

  # brackets: across vs within inside each schedule (paired), BH-FDR across the 6 schedules
  pair_dat <- dat %>%
    select(subject, start, interval, deviant, mmn) %>%
    pivot_wider(names_from = deviant, values_from = mmn) %>%
    group_by(start, interval) %>%
    summarise(n = n(),
              p = t.test(`Across-category`, `Within-category`, paired = TRUE)$p.value,
              .groups = "drop") %>%
    mutate(p_fdr = p.adjust(p, "BH"), stars = p_stars(p_fdr))

  print(select(sum_dat, start, interval, deviant, n, m, p, p_fdr, stars))
  print(pair_dat)

  bracket <- sum_dat %>%
    group_by(start, interval) %>%
    summarise(top = min(m - ci), .groups = "drop") %>%   # most negative = highest on the reversed axis
    inner_join(filter(pair_dat, stars != ""), by = c("start", "interval")) %>%
    mutate(x = as.numeric(interval), y = top - 0.8)

  ggplot(dat, aes(interval, mmn, colour = deviant)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.6),
               alpha = 0.25, size = 1.2) +
    geom_pointrange(data = sum_dat, aes(y = m, ymin = m - ci, ymax = m + ci),
                    position = position_dodge(width = 0.6)) +
    geom_text(data = sum_dat, aes(y = m - ci - 0.25, label = stars),
              position = position_dodge(width = 0.6), vjust = 0, size = 5, show.legend = FALSE) +
    geom_segment(data = bracket, aes(x = x - 0.15, xend = x + 0.15, y = y, yend = y),
                 inherit.aes = FALSE) +
    geom_segment(data = bracket, aes(x = x - 0.15, xend = x - 0.15, y = y, yend = y + 0.2),
                 inherit.aes = FALSE) +
    geom_segment(data = bracket, aes(x = x + 0.15, xend = x + 0.15, y = y, yend = y + 0.2),
                 inherit.aes = FALSE) +
    geom_text(data = bracket, aes(x = x, y = y - 0.1, label = stars),
              inherit.aes = FALSE, vjust = 0, size = 5) +
    facet_wrap(~ start, labeller = labeller(start = c(AM = "Morning start", PM = "Evening start"))) +
    scale_y_reverse(limits = rev(mmn_lim)) +
    scale_colour_manual(values = qlab_color, name = NULL) +
    labs(title = paste0("MMN by training schedule - ", tag, " channels"),
         x = "Distribution of speech sound training",
         y = y_lab[[tag]],
         caption = paste0("Mean ± 95% CI (between-subject). Points = subjects.\n",
                          "Stars: MMN vs 0 (one-sample t, BH-FDR across 12 cells); * q < .05, ** q < .01, *** q < .001\n",
                          "Across vs within (paired t, BH-FDR across 6 schedules): ",
                          if (nrow(bracket) > 0) "brackets mark significant schedules" else "none significant",
                          if (tag == "Participant_specific")
                            "\nTop-5 channels were selected for negative MMN, so the vs-0 stars are circular." else "")) +
    theme_bw(base_size = 12) +
    theme(legend.position = "top", axis.title = element_text(size = 16),
          axis.text = element_text(size = 14))
}

p_mmn_all_roi <- plot_mmn_all(dat_roi, "ROI")
p_mmn_all_roi
ggsave(file.path(output_dir, "t2l_roi_mmn_all_schedules.png"), p_mmn_all_roi, width = 9, height = 6, dpi = 300, bg = "white")

p_mmn_all_top <- plot_mmn_all(dat_top, "Participant_specific")
p_mmn_all_top
ggsave(file.path(output_dir, "t2l_participant_specific_mmn_all_schedules.png"), p_mmn_all_top, width = 9, height = 6, dpi = 300, bg = "white")

####################################################
# MMN: A & D vs B & E
####################################################
plot_mmn_grp <- function(dat, tag) {
  mmn_grp <- filter(dat, training_schedule %in% grp_use)
  
  sum_mmn <- mmn_grp %>%
    group_by(grp, deviant) %>%
    summarise(n = n(), m = mean(mmn), ci = qt(.975, n - 1) * sd(mmn)/sqrt(n), .groups = "drop")
  
  ggplot(mmn_grp, aes(grp, mmn, colour = deviant)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_point(position = position_jitterdodge(0.12, dodge.width = 0.6), alpha = 0.25, size = 1.2) +
    geom_pointrange(data = sum_mmn, aes(y = m, ymin = m - ci, ymax = m + ci),
                    position = position_dodge(0.6)) +
    scale_y_reverse(limits = rev(mmn_lim)) +
    scale_colour_manual(values = qlab_color, name = NULL) +
    labs(title = paste0("MMN: 24 h vs split - ", tag, " channels"),
         x = NULL, y = y_lab[[tag]],
         caption = "Mean ± 95% CI (between-subject). Points = subjects.") +
    theme_bw(base_size = 12) +
    theme(legend.position = "top", axis.title = element_text(size = 16),
          axis.text = element_text(size = 14))
}

p_mmn_grp_roi <- plot_mmn_grp(dat_roi, "ROI")
p_mmn_grp_roi
ggsave(file.path(output_dir, "t2l_roi_mmn_ad_be_schedules.png"), p_mmn_grp_roi, width = 9, height = 6, dpi = 300, bg = "white")

p_mmn_grp_top <- plot_mmn_grp(dat_top, "Participant_specific")
p_mmn_grp_top
ggsave(file.path(output_dir, "t2l_participant_specific_mmn_ad_be_schedules.png"), p_mmn_grp_top, width = 9, height = 6, dpi = 300, bg = "white")

####################################################
# MMN vs zero
####################################################
options(contrasts = c("contr.sum", "contr.poly"))

dat_roi %>% group_by(deviant) %>%
  summarise(t.test(mmn)$p.value, mean(mmn))

# descriptive only: top-5 channels were picked for their negative MMN, so this test is circular
dat_top %>% group_by(deviant) %>%
  summarise(t.test(mmn)$p.value, mean(mmn))

####################################################
# MMN: deviant x schedule interaction (leading test)
#   start and interval are tested in separate models, with site as a covariate.
#   deviant is within-subject with 2 levels, so a per-subject random intercept
#   gives the split-plot (mixed ANOVA) test.
####################################################
sched_contr <- list(
  start    = list("AM - PM"     = c(1, -1)),
  interval = list("24h - split" = c(1, -1,  0),
                  "24h - 12h"   = c(1,  0, -1))
)

fit_dev_sched <- function(dat, sched_var) {
  m <- lmer(reformulate(c(paste("deviant *", sched_var), "site", "(1 | subject)"), "mmn"),
            data = dat)
  # across - within at each schedule level, then compared between levels
  dev_diff <- pairs(emmeans(m, as.formula(paste("~ deviant |", sched_var))))
  list(anova     = anova(m),   # Type III, Satterthwaite df
       dev_diff  = summary(dev_diff, infer = TRUE),
       contrasts = summary(contrast(dev_diff, method = sched_contr[[sched_var]], by = NULL),
                           infer = TRUE, adjust = "none"),
       n         = length(unique(dat$subject)))
}

# a priori ROI
int_roi_start <- fit_dev_sched(dat_roi, "start")
int_roi_start
int_roi_interval <- fit_dev_sched(dat_roi, "interval")
int_roi_interval

# individualized channels
int_top_start <- fit_dev_sched(dat_top, "start")
int_top_start
int_top_interval <- fit_dev_sched(dat_top, "interval")
int_top_interval

####################################################
# MEQ (chronotype) as a participant-level moderator of the leading test
#   mmn ~ deviant * schedule * meq_z + site + (1 | subject)
# MEQ totals rescored from items (REDCap totals omit item 7); see
# analysis/behavioral_scores/score_meq_psqi.R. Read as in discrimination_glmm_am_pm.R.
####################################################
meq <- read_csv(file.path(root, "analysis/behavioral_scores/t2l_meq_psqi_scored.csv"),
                col_types = cols(.default = col_character())) %>%
  filter((site == "NU" & grepl("^6", participant_id)) | (site == "UD" & grepl("^8", participant_id)),
         !is.na(meq_total)) %>%
  distinct(subject = participant_id, .keep_all = TRUE) %>%
  transmute(subject, meq_total = as.numeric(meq_total), meq_type3)

# EEG participants without MEQ
setdiff(unique(dat_roi$subject), meq$subject)

# z-score within the EEG participants who have MEQ
meq_eeg  <- filter(meq, subject %in% dat_roi$subject)
meq_mean <- mean(meq_eeg$meq_total)
meq_sd   <- sd(meq_eeg$meq_total)
cat("MEQ n =", nrow(meq_eeg), " mean =", round(meq_mean, 1), " SD =", round(meq_sd, 1),
    " | -1/0/+1 SD =", round(meq_mean + c(-1, 0, 1) * meq_sd, 1), "\n")

add_meq <- function(dat) {
  dat %>%
    inner_join(meq_eeg, by = "subject") %>%
    mutate(meq_z = (meq_total - meq_mean) / meq_sd)
}

add_meq(distinct(dat_roi, subject, site, start)) %>% count(site, start, meq_type3)

fit_dev_sched_meq <- function(dat, sched_var) {
  d <- add_meq(dat)
  m <- lmer(reformulate(c(paste("deviant *", sched_var, "* meq_z"), "site", "(1 | subject)"), "mmn"),
            data = d)
  # MEQ slope (per 1 SD) of across - within at each schedule level, then compared between levels
  slopes <- pairs(emtrends(m, as.formula(paste("~ deviant |", sched_var)), var = "meq_z"))
  # across - within at evening-leaning (-1 SD), average and morning-leaning (+1 SD) MEQ
  dev_diff <- pairs(emmeans(m, as.formula(paste("~ deviant |", sched_var, "* meq_z")),
                            at = list(meq_z = c(-1, 0, 1))))
  list(anova           = anova(m),   # Type III, Satterthwaite df
       slopes          = summary(slopes, infer = TRUE),
       slope_contrasts = summary(contrast(slopes, method = sched_contr[[sched_var]], by = NULL),
                                 infer = TRUE, adjust = "none"),
       dev_diff        = summary(dev_diff, infer = TRUE),
       n               = length(unique(d$subject)))
}

# a priori ROI
meq_roi_start <- fit_dev_sched_meq(dat_roi, "start")
meq_roi_start
meq_roi_interval <- fit_dev_sched_meq(dat_roi, "interval")
meq_roi_interval

# individualized channels
meq_top_start <- fit_dev_sched_meq(dat_top, "start")
meq_top_start
meq_top_interval <- fit_dev_sched_meq(dat_top, "interval")
meq_top_interval

####################################################
# Figure: deviant x interval x MEQ, individualized channels
#   lines = model-predicted across - within MMN (averaged over site), points = participants,
#   r = raw Pearson correlation of MEQ with across - within in each interval group
####################################################
meq_grid <- (seq(min(meq_eeg$meq_total), max(meq_eeg$meq_total), length.out = 30) - meq_mean) / meq_sd

d_meq_top <- add_meq(dat_top)
m_meq_top <- lmer(mmn ~ deviant * interval * meq_z + site + (1 | subject), data = d_meq_top)
a3 <- anova(m_meq_top)["deviant:interval:meq_z", ]

mmn_meq_pred <- pairs(emmeans(m_meq_top, ~ deviant | interval * meq_z, at = list(meq_z = meq_grid),
                              lmer.df = "satterthwaite")) %>%
  summary(infer = TRUE) %>%
  as.data.frame() %>%
  mutate(meq_total = meq_z * meq_sd + meq_mean)

mmn_meq_pts <- d_meq_top %>%
  select(subject, interval, meq_total, deviant, mmn) %>%
  pivot_wider(names_from = deviant, values_from = mmn) %>%
  mutate(diff = `Across-category` - `Within-category`)

mmn_meq_r <- mmn_meq_pts %>%
  group_by(interval) %>%
  group_modify(~ {
    ct <- cor.test(.x$meq_total, .x$diff)
    tibble(n = nrow(.x), r = unname(ct$estimate), p = ct$p.value)
  }) %>%
  ungroup() %>%
  mutate(label = sprintf("r = %.2f, p = %.3f\nn = %d", r, p, n))
mmn_meq_r

p_mmn_meq <- ggplot(mmn_meq_pred, aes(meq_total, estimate)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  geom_point(data = mmn_meq_pts, aes(y = diff), alpha = 0.35, size = 1.3, colour = "grey30") +
  geom_ribbon(aes(ymin = lower.CL, ymax = upper.CL), fill = qlab_blue, alpha = 0.2) +
  geom_line(colour = qlab_blue, linewidth = 1) +
  geom_text(data = mmn_meq_r, aes(x = Inf, y = -Inf, label = label),
            hjust = 1.05, vjust = 1.3, size = 3.8, inherit.aes = FALSE) +
  facet_wrap(~ interval, nrow = 1) +
  scale_y_reverse() +
  labs(title = "Across - within MMN by MEQ and training interval - Participant_specific channels",
       subtitle = sprintf("deviant x interval x MEQ: F(%d, %.0f) = %.2f, p = %.3f",
                          a3$NumDF, a3$DenDF, a3$`F value`, a3$`Pr(>F)`),
       x = "MEQ total (higher = more morning-type)",
       y = "Across - within MMN (µV)\n(more negative = larger across MMN, plotted up)",
       caption = paste0("Lines: model-predicted across - within MMN ± 95% CI, averaged over site ",
                        "(mmn ~ deviant * interval * MEQ + site + (1 | subject)).\n",
                        "Points = participants. r = Pearson correlation of MEQ with across - within, unadjusted.")) +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12),
        strip.text = element_text(size = 12))
p_mmn_meq
ggsave(file.path(output_dir, "t2l_mmn_meq_interval_interaction.png"), p_mmn_meq,
       width = 11, height = 5.5, dpi = 300, bg = "white")

####################################################
# Sensitivity: sleep quality (global PSQI) as a covariate of the MEQ x interval model
#   mmn ~ deviant * interval * meq_z + site + deviant * psqi_z + (1 | subject)
#   fitted with and without PSQI on the same subsample, so any change is due to the covariate.
#   PSQI needs the deviant interaction: a participant-level main effect alone shifts both
#   deviants equally and cannot change the across - within terms.
####################################################
# Global PSQI (0-21, higher = worse sleep), scored in score_meq_psqi.R; same site rule as MEQ
psqi <- read_csv(file.path(root, "analysis/behavioral_scores/t2l_meq_psqi_scored.csv"),
                 col_types = cols(.default = col_character())) %>%
  filter((site == "NU" & grepl("^6", participant_id)) | (site == "UD" & grepl("^8", participant_id)),
         !is.na(psqi_global)) %>%
  distinct(subject = participant_id, .keep_all = TRUE) %>%
  transmute(subject, psqi_global = as.numeric(psqi_global))

# EEG participants with MEQ but no PSQI
setdiff(meq_eeg$subject, psqi$subject)

psqi_subj <- meq_eeg %>% inner_join(psqi, by = "subject")
cat("PSQI n =", nrow(psqi_subj), " mean =", round(mean(psqi_subj$psqi_global), 1),
    " SD =", round(sd(psqi_subj$psqi_global), 1),
    " poor sleep (> 5) =", sum(psqi_subj$psqi_global > 5), "\n")
cor.test(psqi_subj$psqi_global, psqi_subj$meq_total)

# re-standardize MEQ and PSQI within this subsample
add_psqi <- function(dat) {
  dat %>%
    inner_join(psqi_subj, by = "subject") %>%
    mutate(meq_z  = (meq_total - mean(psqi_subj$meq_total)) / sd(psqi_subj$meq_total),
           psqi_z = (psqi_global - mean(psqi_subj$psqi_global)) / sd(psqi_subj$psqi_global))
}

fit_meq_psqi <- function(dat) {
  d  <- add_psqi(dat)
  m0 <- lmer(mmn ~ deviant * interval * meq_z + site + (1 | subject), data = d)
  m1 <- lmer(mmn ~ deviant * interval * meq_z + site + deviant * psqi_z + (1 | subject), data = d)
  # MEQ slope of across - within, compared between intervals
  slope_contr <- function(m) {
    sl <- pairs(emtrends(m, ~ deviant | interval, var = "meq_z"))
    list(slopes    = summary(sl, infer = TRUE),
         contrasts = summary(contrast(sl, method = sched_contr$interval, by = NULL),
                             infer = TRUE, adjust = "none"))
  }
  list(anova_without_psqi = anova(m0),
       anova_with_psqi    = anova(m1),
       slopes_without     = slope_contr(m0),
       slopes_with        = slope_contr(m1),
       n                  = n_distinct(d$subject))
}

# individualized channels
psqi_top <- fit_meq_psqi(dat_top)
psqi_top

# a priori ROI
psqi_roi <- fit_meq_psqi(dat_roi)
psqi_roi

####################################################
# MMN per deviant: start and interval in separate models (site + MEQ covariates;
# participants with MEQ only)
####################################################
to_wide <- function(dat) {
  dat %>%
    select(subject, site, training_schedule, start, interval, grp, deviant, mmn) %>%
    mutate(deviant = dplyr::recode(as.character(deviant),
                                   "Across-category" = "across",
                                   "Within-category" = "within")) %>%
    pivot_wider(names_from = deviant, values_from = mmn) %>%
    mutate(sched = factor(training_schedule, levels = letters[1:6]))
}

mmn_wide_roi <- to_wide(dat_roi)
mmn_wide_top <- to_wide(dat_top)

# covars = c("site", "meq_z") for MMN, c("D1", "site", "meq_z") for behavior
run_sched <- function(dat_wide, outcome, covars = "site") {
  lapply(c(start = "start", interval = "interval"), function(sv) {
    m   <- lm(reformulate(c(covars, sv), outcome), data = dat_wide)
    emm <- emmeans(m, reformulate(sv))
    list(test      = joint_tests(m),
         emm       = summary(emm, infer = TRUE),
         contrasts = summary(contrast(emm, method = sched_contr[[sv]]),
                             infer = TRUE, adjust = "none"),
         resid_sd  = sigma(m),
         n         = nobs(m))
  })
}

# a priori ROI
res_roi_across <- run_sched(add_meq(mmn_wide_roi), "across", c("site", "meq_z"))
res_roi_across
res_roi_within <- run_sched(add_meq(mmn_wide_roi), "within", c("site", "meq_z"))
res_roi_within

# individualized channels
res_top_across <- run_sched(add_meq(mmn_wide_top), "across", c("site", "meq_z"))
res_top_across
res_top_within <- run_sched(add_meq(mmn_wide_top), "within", c("site", "meq_z"))
res_top_within

####################################################
# 2) A + D (24 h) vs B + E (split) - disregarding the starting timepoint
#    site + MEQ covariates; participants with MEQ only
####################################################
run_grp <- function(dat_wide, outcome, covars = "site") {
  d <- filter(dat_wide, training_schedule %in% grp_use, !is.na(grp))
  m <- lm(reformulate(c(covars, "grp"), outcome), data = d)
  list(
    emm   = summary(emmeans(m, ~ grp), infer = TRUE),
    contr = summary(pairs(emmeans(m, ~ grp)), infer = TRUE),
    n     = table(model.frame(m)$grp)
  )
}

run_grp(add_meq(mmn_wide_roi), "across", c("site", "meq_z"))
run_grp(add_meq(mmn_wide_roi), "within", c("site", "meq_z"))
run_grp(add_meq(mmn_wide_top), "across", c("site", "meq_z"))
run_grp(add_meq(mmn_wide_top), "within", c("site", "meq_z"))

####################################################
# Since I can either use roi or individually selected channels, which one 
# shows a stronger interaction btw across vs. within and schedules?
# (kept as in v1 for the ROI vs individualized comparison: start x interval, no site)
####################################################
library(effectsize)
options(contrasts = c("contr.sum", "contr.poly"))

fit_b1 <- function(dat) {
  aov_ez("subject", "mmn", data = dat,
         within  = "deviant",
         between = c("start", "interval"))
}

b1_roi <- fit_b1(dat_roi)
b1_top <- fit_b1(dat_top)

es_b1 <- function(fit, label) {
  eta_squared(fit, ci = .95, alternative = "two.sided") %>%
    as.data.frame() %>%
    mutate(channels = label, .before = 1)
}

b1_table <- bind_rows(es_b1(b1_roi, "ROI"),
                      es_b1(b1_top, "Individualized")) %>%
  filter(grepl("deviant", Parameter)) %>%
  arrange(Parameter, channels)

b1_roi       # F tests, a priori ROI
b1_top       # F tests, individualized channels
b1_table     # the comparison your advisor asked for

####################################################
# Inside each schedule, is across different from within?
# using ROI channels
####################################################
mmn_pair <- dat_roi %>%
  select(subject, training_schedule, deviant, mmn) %>%
  pivot_wider(names_from = deviant, values_from = mmn) %>%
  rename(across = `Across-category`, within = `Within-category`)

b2 <- mmn_pair %>%
  group_by(training_schedule) %>%
  group_modify(~ {
    tt <- t.test(.x$across, .x$within, paired = TRUE)
    tibble(n = nrow(.x), m_diff = unname(tt$estimate),
           ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2],
           t = unname(tt$statistic), df = unname(tt$parameter),
           p = tt$p.value,
           dz = unname(tt$statistic) / sqrt(nrow(.x)))
  }) %>%
  ungroup() %>%
  mutate(p_bh = p.adjust(p, "BH"))

b2

####################################################
# Behavioral data
####################################################
d_cols  <- paste0("D", 1:5)
id_cols <- paste0("ID", 1:4)

beh_long <- participant_info %>%
  select(subject, all_of(c(d_cols, id_cols))) %>%
  mutate(across(-subject, ~ suppressWarnings(parse_number(as.character(.x))))) %>%
  pivot_longer(-subject, names_to = "session", values_to = "score") %>%
  mutate(task = if_else(startsWith(session, "ID"), "Identification", "Discrimination"),
         session = factor(session, levels = c(d_cols, id_cols))) %>%
  inner_join(distinct(dat_roi, subject, site, training_schedule, start, interval, grp), by = "subject")

# all schedules
sum_beh <- beh_long %>%
  filter(!is.na(score)) %>%
  group_by(task, start, interval, session) %>%
  summarise(n = n(), m = mean(score), ci = qt(.975, n - 1) * sd(score)/sqrt(n), .groups = "drop")

plot_beh <- function(tk) {
  ggplot(filter(sum_beh, task == tk), aes(session, m, colour = interval, group = interval)) +
    geom_line(position = position_dodge(0.3)) +
    geom_pointrange(aes(ymin = m - ci, ymax = m + ci), position = position_dodge(0.3)) +
    facet_wrap(~ start, labeller = labeller(start = c(AM = "Morning start", PM = "Evening start"))) +
    scale_colour_brewer(palette = "Set2", name = "Continued training") +
    labs(x = "Session", y = paste(tk, "score"),
         caption = "Mean ± 95% CI of the mean (t-based, between-subject).") +
    theme_bw(base_size = 12) +
    theme(legend.position = "top", axis.title = element_text(size = 16),
          axis.text = element_text(size = 14))
}

p_beh_top_d <- plot_beh("Discrimination")
p_beh_top_d 
ggsave(file.path(output_dir, "t2l_participant_specific_beh_all_schedules_discrimination.png"), p_beh_top_d, width = 10, height = 6, dpi = 300, bg = "white")

p_beh_top_id <- plot_beh("Identification")
p_beh_top_id
ggsave(file.path(output_dir, "t2l_participant_specific_beh_all_schedules_identification.png"), p_beh_top_id, width = 10, height = 6, dpi = 300, bg = "white")


# A & D vs B & E
p_beh_ab_be <-beh_long %>%
                    filter(training_schedule %in% grp_use, !is.na(score)) %>%
                    group_by(task, grp, session) %>%
                    summarise(n = n(), m = mean(score), ci = qt(.975, n - 1) * sd(score)/sqrt(n), .groups = "drop") %>%
                    ggplot(aes(session, m, colour = grp, group = grp)) +
                    geom_line(position = position_dodge(0.3)) +
                    geom_pointrange(aes(ymin = m - ci, ymax = m + ci), position = position_dodge(0.3)) +
                    facet_wrap(~ task, scales = "free_x") +
                    scale_colour_brewer(palette = "Set1", name = NULL) +
                    labs(x = "Session", y = "Score", caption = "Mean ± 95% CI (between-subject).") +
                    theme_bw(base_size = 12) +
                    theme(legend.position = "top", axis.title = element_text(size = 16),
                          axis.text = element_text(size = 14))

p_beh_ab_be
ggsave(file.path(output_dir, "t2l_participant_specific_beh_ad_be_schedule_d_id.png"), p_beh_ab_be, width = 10, height = 6, dpi = 300, bg = "white")

####################################################
# Behavioral: start, interval, A+D vs B+E (baseline-adjusted on D1, site covariate)
####################################################
options(contrasts = c("contr.sum", "contr.poly"))

wide <- beh_long %>%
  select(subject, training_schedule, session, score) %>%
  pivot_wider(names_from = session, values_from = score) %>%
  mutate(sched = factor(training_schedule, levels = letters[1:6]))

# add design factors (wide drops start/interval/grp)
beh_wide <- wide %>%
  inner_join(distinct(dat_roi, subject, site, start, interval, grp), by = "subject")

####################################################
# 1) Start and interval in separate models (D1 + site + MEQ covariates; participants with MEQ only)
####################################################
res_beh_D5  <- run_sched(add_meq(beh_wide), "D5",  c("D1", "site", "meq_z"))
res_beh_ID4 <- run_sched(add_meq(beh_wide), "ID4", c("D1", "site", "meq_z"))

res_beh_D5
res_beh_ID4

####################################################
# 2) A + D (24 h) vs B + E (split) - D1 + site + MEQ covariates; participants with MEQ only
####################################################
run_grp(add_meq(beh_wide), "D5",  c("D1", "site", "meq_z"))
run_grp(add_meq(beh_wide), "ID4", c("D1", "site", "meq_z"))

####################################################
# 3) MEQ as a moderator: outcome ~ D1 + site + schedule * meq_z
####################################################
run_sched_meq <- function(outcome) {
  d <- add_meq(beh_wide)
  lapply(c(start = "start", interval = "interval"), function(sv) {
    m  <- lm(reformulate(c("D1", "site", paste(sv, "* meq_z")), outcome), data = d)
    sl <- emtrends(m, reformulate(sv), var = "meq_z")
    list(test            = joint_tests(m),
         slopes          = summary(sl, infer = TRUE),   # MEQ slope (per 1 SD) in each group
         slope_contrasts = summary(contrast(sl, method = sched_contr[[sv]]),
                                   infer = TRUE, adjust = "none"),
         # schedule contrasts at evening-leaning (-1 SD), average and morning-leaning (+1 SD) MEQ
         sched_by_meq    = summary(contrast(emmeans(m, as.formula(paste("~", sv, "| meq_z")),
                                                    at = list(meq_z = c(-1, 0, 1))),
                                            method = sched_contr[[sv]]),
                                   infer = TRUE, adjust = "none"),
         n               = nobs(m))
  })
}

res_beh_meq_D5  <- run_sched_meq("D5")
res_beh_meq_D5
res_beh_meq_ID4 <- run_sched_meq("ID4")
res_beh_meq_ID4

####################################################
# Does MMN predict D5 or ID4?
####################################################
options(contrasts = c("contr.sum", "contr.poly"))

b3_data <- beh_wide %>%
  inner_join(select(mmn_pair, subject, across, within), by = "subject")

# outcome ~ D1 + site + meq_z + mmn * schedule factor. The schedule main effect stays in
# so the mmn slope difference isn't forced through a shared intercept. MEQ is a
# covariate, so only participants with MEQ are included.
fit_b3 <- function(outcome, mmn, sched_var) {
  m <- lm(reformulate(c("D1", "site", "meq_z", paste(mmn, "*", sched_var)), outcome),
          data = add_meq(b3_data))
  list(tests  = joint_tests(m),
       slopes = summary(emtrends(m, reformulate(sched_var), var = mmn), infer = TRUE),
       n      = nobs(m))
}

fit_b3("D5",  "across", "start")
fit_b3("D5",  "within", "start")
fit_b3("ID4", "across", "start")
fit_b3("ID4", "within", "start")

fit_b3("D5",  "across", "interval")
fit_b3("D5",  "within", "interval")
fit_b3("ID4", "across", "interval")
fit_b3("ID4", "within", "interval")

#visualization
b3_long <- b3_data %>%
  select(subject, sched, D5, ID4, D1, across, within) %>%
  pivot_longer(c(across, within), names_to = "deviant", values_to = "mmn") %>%
  pivot_longer(c(D5, ID4), names_to = "outcome", values_to = "score")

p_b3 <- ggplot(b3_long, aes(mmn, score)) +
  geom_point(aes(colour = sched), alpha = 0.4, size = 1.2) +
  geom_smooth(method = "lm", colour = "black", linewidth = 0.8) +
  facet_grid(outcome ~ deviant, scales = "free_y") +
  scale_colour_brewer(palette = "Set2", name = "Schedule") +
  labs(x = "MMN (µV)", y = "Score", caption = "Raw scores; the models also control for D1") +
  theme_bw(base_size = 12)
p_b3

ggsave(file.path(output_dir, "mmn_roi_raw_dprime_relationship.png"),    p_b3,  width = 9, height = 7, dpi = 300, bg = "white")

####################################################
# Is D1 related to across- and within-MMN?
####################################################

d1_mmn <- b3_data %>%
  mutate(diff = across - within) %>%
  select(subject, D1, across, within, diff) %>%
  filter(!is.na(D1))

nrow(d1_mmn) #check number of participants since some of them don't have D1

d1_cor <- lapply(c("across", "within", "diff"), function(v) {
  ct <- cor.test(d1_mmn$D1, d1_mmn[[v]])
  tibble(measure = v,
         n     = nrow(d1_mmn),
         r     = unname(ct$estimate),
         ci_lo = ct$conf.int[1],
         ci_hi = ct$conf.int[2],
         t     = unname(ct$statistic),
         df    = unname(ct$parameter),
         p     = ct$p.value)
}) %>% bind_rows() %>%
  mutate(p_fdr = p.adjust(p, "BH"))

d1_cor

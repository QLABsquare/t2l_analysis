file <- read.csv("/Users/heesuyun/Desktop/t2l_data/T2L_oddball_block4_native-8005-1.csv")

#remove first column
file <- file[, -c(1)]

#extract test_trials number and Sound
trial_rows <- grep("TestTrials:", file)
trial_numbers <- as.numeric(gsub("TestTrials: ", "", file[trial_rows]))

sound_rows <- grep("Sound:", file)
sounds <- gsub("Sound: ", "", file[sound_rows])

trial_data <- data.frame(
  Trial_Number = trial_numbers,
  Sound = sounds
)

print(trial_data)

# Count standard sound before deviant sound
std_counts <- c()
current_count <- 0
sequence_info <- c()

for(i in 1:nrow(trial_data)) {
  if(trial_data$Sound[i] == "v1") { # change this to the standard sound based on which file I read
    current_count <- current_count + 1
  } else {
    # Found a non-re1 sound (re2 or den1)
    std_counts <- c(std_counts, current_count)
    sequence_info <- c(sequence_info, paste("standard sound appears", current_count, "times before", trial_data$Sound[i]))
    current_count <- 0
  }
}

# Display the results
cat("Sequence Analysis:\n")
cat("==================\n")
for(i in 1:length(sequence_info)) {
  cat(paste(i, ".", sequence_info[i], "\n"))
}

# Count each specific combination
cat("\nCombination Counts:\n")
cat("===================\n")
combination_table <- table(sequence_info)
for(i in 1:length(combination_table)) {
  combination <- names(combination_table)[i]
  count <- combination_table[i]
  cat(paste(combination, ":", count, "times\n"))
}

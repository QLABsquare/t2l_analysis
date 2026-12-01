library(dplyr)
library(readr)
library(lme4)
library(emmeans)
library(ggplot2)


####################################################
# Figure: session x MEQ in the trial-level discrimination GLMM
#   m_disc_meq from discrimination_glmm_am_pm.R, loaded from its saved .rds:
#   acc ~ baseline_z + start * session * meq_z + (1 + session | subject) + (1 + start | item)
#   lines = predicted accuracy averaged over start, at average baseline; points = participants
####################################################

# Set T2L_ROOT to run on the server (e.g. /nas/projects/t2l); defaults to the Mac mount
root <- Sys.getenv("T2L_ROOT", "/Volumes/data/projects/t2l")
output_dir <- file.path(root, "analysis/eeg/analysis_scripts/cns_2027")

m_disc_meq <- readRDS(file.path(output_dir, "t2l_discrimination_am_pm_meq_glmm.rds"))
fr <- m_disc_meq@frame

# raw MEQ totals, read as in discrimination_glmm_am_pm.R, to put the x-axis in MEQ units
meq <- read_csv(file.path(root, "analysis/behavioral_scores/t2l_meq_psqi_scored.csv"),
                col_types = cols(.default = col_character())) %>%
  filter((site == "NU" & grepl("^6", participant_id)) | (site == "UD" & grepl("^8", participant_id)),
         !is.na(meq_total)) %>%
  distinct(subject = participant_id, .keep_all = TRUE) %>%
  transmute(subject, meq_total = as.numeric(meq_total))

meq_subj <- fr %>%
  distinct(subject, meq_z) %>%
  mutate(subject = as.character(subject)) %>%
  inner_join(meq, by = "subject")
meq_mean <- mean(meq_subj$meq_total)
meq_sd   <- sd(meq_subj$meq_total)
stopifnot(nrow(meq_subj) == n_distinct(fr$subject),
          isTRUE(all.equal(meq_subj$meq_z, (meq_subj$meq_total - meq_mean) / meq_sd)))

# omnibus session x MEQ test from the saved Type III table
anova_meq <- read.csv(file.path(output_dir, "t2l_discrimination_am_pm_meq_glmm_anova.csv"), row.names = 1)
p_int <- anova_meq["session:meq_z", ]

grid_z <- (seq(min(meq_subj$meq_total), max(meq_subj$meq_total), length.out = 30) - meq_mean) / meq_sd

pred <- emmeans(m_disc_meq, ~ session | meq_z, at = list(meq_z = grid_z), data = fr, type = "response") %>%
  summary() %>%
  as.data.frame() %>%
  mutate(meq_total = meq_z * meq_sd + meq_mean)

# MEQ slope (log-odds per 1 SD) in each session
slopes <- emtrends(m_disc_meq, ~ session, var = "meq_z", data = fr) %>%
  summary(infer = TRUE) %>%
  as.data.frame() %>%
  mutate(label = sprintf("slope = %.2f / SD\np = %.3f", meq_z.trend, p.value))
slopes

pts <- fr %>%
  group_by(subject, session) %>%
  summarise(acc = mean(acc), meq_z = first(meq_z), .groups = "drop") %>%
  mutate(meq_total = meq_z * meq_sd + meq_mean)

p_disc_meq_session <- ggplot(pred, aes(meq_total, prob)) +
  geom_point(data = pts, aes(y = acc), alpha = 0.35, size = 1.3, colour = "grey30") +
  geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), fill = "#287bbf", alpha = 0.2) +
  geom_line(colour = "#287bbf", linewidth = 1) +
  geom_text(data = slopes, aes(x = Inf, y = Inf, label = label),
            hjust = 1.05, vjust = 1.2, size = 3.5, inherit.aes = FALSE) +
  facet_wrap(~ session, nrow = 1, labeller = labeller(session = function(x) paste("Session", x))) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = sprintf("Discrimination accuracy by MEQ across sessions (session x MEQ: chi2(%d) = %.2f, p = %.3f)",
                       p_int$Df, p_int$Chisq, p_int$Pr..Chisq.),
       x = "MEQ total (higher = more morning-type)",
       y = "Discrimination accuracy",
       caption = paste0("Lines: GLMM-predicted accuracy ± 95% CI, averaged over AM/PM start, at average baseline. ",
                        "Points = participants' raw session accuracy.\n",
                        "Slopes in log-odds per 1 SD of MEQ (SD = ", round(meq_sd, 1), ").")) +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12),
        strip.text = element_text(size = 12))
p_disc_meq_session
ggsave(file.path(output_dir, "t2l_discrimination_meq_by_session.png"), p_disc_meq_session,
       width = 12, height = 5, dpi = 300, bg = "white")

library(dplyr)
library(readr)
library(lme4)
library(emmeans)
library(car)


####################################################
# Discrimination accuracy: AM (schedules A+B+C) vs PM (D+E+F) training start
# Trial-level binomial GLMM, typical participants only
####################################################

# Set T2L_ROOT to run on the server (e.g. /nas/projects/t2l); defaults to the Mac mount
root <- Sys.getenv("T2L_ROOT", "/Volumes/data/projects/t2l")
beh_file  <- file.path(root, "analysis/behavioral_scores/speech_sound_training_raw_101326",
                       "T2L Exp1 All Participants Selected Columns.csv")
info_file <- file.path(root, "analysis/eeg/analysis_scripts/cns_2027/participant_info.csv")
output_dir <- file.path(root, "analysis/eeg/analysis_scripts/cns_2027")

# participant_info.csv is used only for the list of typical participants. Schedules come from the
# master sheet, which was checked against raw-file timestamps; participant_info has 6153, 6156 and
# 6157 on the wrong schedule (10/30/2026).
participant_info <- read_csv(info_file, show_col_types = FALSE) %>%
  filter(!is.na(participant_id)) %>%
  mutate(subject = as.character(participant_id))

beh <- read_csv(beh_file, col_types = cols(.default = col_character()))

disc <- beh %>%
  filter(Running %in% c("DiscriminationProbePre", "DiscrimPostProbe"),
         ParticipantID %in% participant_info$subject) %>%
  transmute(
    subject  = factor(ParticipantID),
    schedule = factor(ScheduleCondition, levels = LETTERS[1:6]),
    start    = factor(if_else(ScheduleCondition %in% c("A", "B", "C"), "AM", "PM"), levels = c("AM", "PM")),
    session  = factor(`session#`, levels = as.character(0:4)),
    item     = factor(Condition),   # token pair, e.g. r1_d4 (64 pairs)
    pair_type = factor(if_else(CorrectResponse == "1", "same", "different")),
    acc      = as.integer(DiscriminationProbe.ACC)
  )

# Typical participants with no discrimination data
setdiff(participant_info$subject, as.character(disc$subject))

####################################################
# Descriptives
####################################################

disc %>% distinct(subject, start) %>% count(start)
disc %>% distinct(subject, schedule) %>% count(schedule)

desc <- disc %>%
  group_by(subject, start, session) %>%
  summarise(acc = mean(acc), .groups = "drop") %>%
  group_by(start, session) %>%
  summarise(n_subj = n(), mean_acc = mean(acc), sd_acc = sd(acc), .groups = "drop")
desc
write.csv(desc, file.path(output_dir, "t2l_discrimination_am_pm_descriptives.csv"), row.names = FALSE)

####################################################
# GLMM: ACC ~ start * session + (1 + session | subject) + (1 + start | item)
# By-subject session slope: session is within-subject and part of the tested interaction.
# Full model converged without warnings and fit better than (1 | subject) and the
# zero-correlation (1 + session || subject) model (LRT, 10/30/2026); refit with || if it fails.
####################################################

# Sum-to-zero contrasts so the omnibus main effects are averaged over the other factor
contrasts(disc$start)   <- contr.sum(2)
contrasts(disc$session) <- contr.sum(5)

m_disc <- glmer(acc ~ start * session + (1 + session | subject) + (1 + start | item),
                data = disc, family = binomial,
                control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

summary(m_disc)
isSingular(m_disc)
m_disc@optinfo$conv$lme4$messages   # NULL = no convergence warnings

# Omnibus tests (Type III Wald chi-square)
anova_disc <- Anova(m_disc, type = 3)
anova_disc

####################################################
# Follow-up contrasts (log-odds; odds ratios in the _or tables)
####################################################

emm <- emmeans(m_disc, ~ start | session)

# AM vs PM at each session
am_pm_by_session <- contrast(emm, method = "revpairwise", adjust = "holm")
am_pm_by_session
summary(am_pm_by_session, type = "response")   # odds ratios PM/AM

# Change from session 0 within each group
emm_s <- emmeans(m_disc, ~ session | start)
gain_by_group <- contrast(emm_s, method = "trt.vs.ctrl", ref = 1, adjust = "holm")
gain_by_group

# Does the change from session 0 differ between AM and PM? (interaction contrasts)
gain_am_vs_pm <- contrast(emmeans(m_disc, ~ start * session),
                          interaction = list(start = "revpairwise", session = "trt.vs.ctrl"),
                          adjust = "holm")
gain_am_vs_pm

# Predicted accuracy by group and session
pred <- summary(emmeans(m_disc, ~ start * session, type = "response"))
pred

####################################################
# Save
####################################################

write.csv(as.data.frame(anova_disc), file.path(output_dir, "t2l_discrimination_am_pm_glmm_anova.csv"))
write.csv(as.data.frame(summary(am_pm_by_session)), file.path(output_dir, "t2l_discrimination_am_pm_by_session.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(gain_by_group)), file.path(output_dir, "t2l_discrimination_gain_by_group.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(gain_am_vs_pm)), file.path(output_dir, "t2l_discrimination_gain_am_vs_pm.csv"), row.names = FALSE)
write.csv(as.data.frame(pred), file.path(output_dir, "t2l_discrimination_am_pm_predicted.csv"), row.names = FALSE)
saveRDS(m_disc, file.path(output_dir, "t2l_discrimination_am_pm_glmm.rds"))

####################################################
# Baseline-adjusted GLMM: sessions 1-4, controlling for session-0 accuracy
# ACC ~ baseline_z + start * session + (1 + session | subject) + (1 + start | item)
####################################################

# Baseline = each subject's session-0 proportion correct (z-scored across subjects).
# Subjects without session 0 (6117, 8134, 8153 and incomplete datasets) drop out.
baseline <- disc %>%
  filter(session == "0") %>%
  group_by(subject) %>%
  summarise(baseline_acc = mean(acc), n_base = n(), .groups = "drop")

disc_post <- disc %>%
  filter(session != "0") %>%
  inner_join(baseline, by = "subject") %>%
  mutate(session = droplevels(session),
         baseline_z = as.numeric(scale(baseline_acc)))

# Subjects with post-training data but no baseline
setdiff(as.character(unique(disc$subject[disc$session != "0"])), as.character(baseline$subject))
disc_post %>% distinct(subject, start) %>% count(start)

# Baseline accuracy by group
baseline %>%
  inner_join(distinct(disc, subject, start), by = "subject") %>%
  group_by(start) %>%
  summarise(n = n(), mean_baseline = mean(baseline_acc), sd_baseline = sd(baseline_acc))

contrasts(disc_post$start)   <- contr.sum(2)
contrasts(disc_post$session) <- contr.sum(4)

m_disc_base <- glmer(acc ~ baseline_z + start * session + (1 + session | subject) + (1 + start | item),
                     data = disc_post, family = binomial,
                     control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

summary(m_disc_base)
isSingular(m_disc_base)
m_disc_base@optinfo$conv$lme4$messages   # NULL = no convergence warnings

anova_disc_base <- Anova(m_disc_base, type = 3)
anova_disc_base

# AM vs PM at each session, at average baseline
am_pm_by_session_base <- contrast(emmeans(m_disc_base, ~ start | session), method = "revpairwise")
summary(am_pm_by_session_base, type = "response")   # odds ratios PM/AM

# AM vs PM averaged over sessions 1-4, at average baseline
am_pm_overall_base <- contrast(emmeans(m_disc_base, ~ start), method = "revpairwise")
summary(am_pm_overall_base, type = "response")

pred_base <- summary(emmeans(m_disc_base, ~ start * session, type = "response"))
pred_base

write.csv(as.data.frame(anova_disc_base), file.path(output_dir, "t2l_discrimination_am_pm_baseline_glmm_anova.csv"))
write.csv(as.data.frame(summary(am_pm_by_session_base, type = "response")),
          file.path(output_dir, "t2l_discrimination_am_pm_baseline_by_session.csv"), row.names = FALSE)
write.csv(as.data.frame(pred_base), file.path(output_dir, "t2l_discrimination_am_pm_baseline_predicted.csv"), row.names = FALSE)
saveRDS(m_disc_base, file.path(output_dir, "t2l_discrimination_am_pm_baseline_glmm.rds"))

####################################################
# Chronotype (MEQ) as a moderator of the baseline-adjusted model
# ACC ~ baseline_z + start * session * meq_z + (1 + session | subject) + (1 + start | item)
####################################################

# MEQ totals rescored from items (REDCap totals omit item 7); see
# analysis/behavioral_scores/score_meq_psqi.R. 6xxx IDs from the NU export, 8xxx from UD.
meq <- read_csv(file.path(root, "analysis/behavioral_scores/t2l_meq_psqi_scored.csv"),
                col_types = cols(.default = col_character())) %>%
  filter((site == "NU" & grepl("^6", participant_id)) | (site == "UD" & grepl("^8", participant_id)),
         !is.na(meq_total)) %>%
  distinct(subject = participant_id, .keep_all = TRUE) %>%
  transmute(subject, meq_total = as.numeric(meq_total), meq_type3)

disc_meq <- disc_post %>%
  mutate(subject = as.character(subject)) %>%
  inner_join(meq, by = "subject") %>%
  mutate(subject = factor(subject))

# Subjects in the baseline model without MEQ
setdiff(as.character(unique(disc_post$subject)), as.character(unique(disc_meq$subject)))

meq_subj <- disc_meq %>% distinct(subject, start, meq_total, meq_type3, baseline_acc)
meq_subj %>% group_by(start) %>%
  summarise(n = n(), mean_meq = mean(meq_total), sd_meq = sd(meq_total), .groups = "drop")
meq_subj %>% count(start, meq_type3)
cor.test(meq_subj$meq_total, meq_subj$baseline_acc)

meq_mean <- mean(meq_subj$meq_total)
meq_sd   <- sd(meq_subj$meq_total)
disc_meq <- disc_meq %>%
  mutate(meq_z = (meq_total - meq_mean) / meq_sd,
         baseline_z = as.numeric(scale(baseline_acc)))   # re-standardize within this subsample

contrasts(disc_meq$start)   <- contr.sum(2)
contrasts(disc_meq$session) <- contr.sum(4)

m_disc_meq <- glmer(acc ~ baseline_z + start * session * meq_z + (1 + session | subject) + (1 + start | item),
                    data = disc_meq, family = binomial,
                    control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

summary(m_disc_meq)
isSingular(m_disc_meq)
m_disc_meq@optinfo$conv$lme4$messages   # NULL = no convergence warnings

anova_disc_meq <- Anova(m_disc_meq, type = 3)
anova_disc_meq

# MEQ slope (per 1 SD) within each group, averaged over sessions 1-4
meq_slopes <- emtrends(m_disc_meq, ~ start, var = "meq_z")
meq_slopes
contrast(meq_slopes, method = "revpairwise")   # PM slope - AM slope

# AM vs PM at evening-leaning (-1 SD), average, and morning-leaning (+1 SD) MEQ
am_pm_by_meq <- contrast(emmeans(m_disc_meq, ~ start | meq_z, at = list(meq_z = c(-1, 0, 1))),
                         method = "revpairwise")
summary(am_pm_by_meq, type = "response")   # odds ratios PM/AM
cat("MEQ at -1/0/+1 SD:", round(meq_mean + c(-1, 0, 1) * meq_sd, 1), "\n")

write.csv(as.data.frame(anova_disc_meq), file.path(output_dir, "t2l_discrimination_am_pm_meq_glmm_anova.csv"))
write.csv(as.data.frame(summary(meq_slopes)), file.path(output_dir, "t2l_discrimination_meq_slopes_by_group.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(am_pm_by_meq, type = "response")),
          file.path(output_dir, "t2l_discrimination_am_pm_by_meq.csv"), row.names = FALSE)
saveRDS(m_disc_meq, file.path(output_dir, "t2l_discrimination_am_pm_meq_glmm.rds"))

####################################################
# MEQ model + sleep quality (global PSQI) as a covariate
# ACC ~ baseline_z + psqi_z + start * session * meq_z + (1 + session | subject) + (1 + start | item)
####################################################

# Global PSQI (0-21, higher = worse sleep), scored in score_meq_psqi.R; same site rule as MEQ
psqi <- read_csv(file.path(root, "analysis/behavioral_scores/t2l_meq_psqi_scored.csv"),
                 col_types = cols(.default = col_character())) %>%
  filter((site == "NU" & grepl("^6", participant_id)) | (site == "UD" & grepl("^8", participant_id)),
         !is.na(psqi_global)) %>%
  distinct(subject = participant_id, .keep_all = TRUE) %>%
  transmute(subject, psqi_global = as.numeric(psqi_global))

disc_meq_psqi <- disc_meq %>%
  mutate(subject = as.character(subject)) %>%
  inner_join(psqi, by = "subject") %>%
  mutate(subject = factor(subject))

# Subjects in the MEQ model without PSQI
setdiff(as.character(unique(disc_meq$subject)), as.character(unique(disc_meq_psqi$subject)))

psqi_subj <- disc_meq_psqi %>% distinct(subject, start, meq_total, psqi_global, baseline_acc)
psqi_subj %>% group_by(start) %>%
  summarise(n = n(), mean_psqi = mean(psqi_global), sd_psqi = sd(psqi_global),
            poor_sleep = sum(psqi_global > 5), .groups = "drop")
cor.test(psqi_subj$psqi_global, psqi_subj$meq_total)
cor.test(psqi_subj$psqi_global, psqi_subj$baseline_acc)

# Re-standardize all subject-level covariates within this subsample
disc_meq_psqi <- disc_meq_psqi %>%
  mutate(baseline_z = as.numeric(scale(baseline_acc)),
         meq_z = (meq_total - mean(psqi_subj$meq_total)) / sd(psqi_subj$meq_total),
         psqi_z = (psqi_global - mean(psqi_subj$psqi_global)) / sd(psqi_subj$psqi_global))

contrasts(disc_meq_psqi$start)   <- contr.sum(2)
contrasts(disc_meq_psqi$session) <- contr.sum(4)

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# Same subsample without PSQI, so any change can be attributed to the covariate
m_disc_meq_sub <- glmer(acc ~ baseline_z + start * session * meq_z + (1 + session | subject) + (1 + start | item),
                        data = disc_meq_psqi, family = binomial, control = ctrl)
m_disc_meq_psqi <- glmer(acc ~ baseline_z + psqi_z + start * session * meq_z + (1 + session | subject) + (1 + start | item),
                         data = disc_meq_psqi, family = binomial, control = ctrl)

summary(m_disc_meq_psqi)
isSingular(m_disc_meq_psqi)
m_disc_meq_psqi@optinfo$conv$lme4$messages   # NULL = no convergence warnings

anova_disc_meq_psqi <- Anova(m_disc_meq_psqi, type = 3)
anova_disc_meq_psqi
Anova(m_disc_meq_sub, type = 3)
anova(m_disc_meq_sub, m_disc_meq_psqi)   # LRT for PSQI

meq_slopes_psqi <- emtrends(m_disc_meq_psqi, ~ start, var = "meq_z")
meq_slopes_psqi
contrast(meq_slopes_psqi, method = "revpairwise")

am_pm_by_meq_psqi <- contrast(emmeans(m_disc_meq_psqi, ~ start | meq_z, at = list(meq_z = c(-1, 0, 1))),
                              method = "revpairwise")
summary(am_pm_by_meq_psqi, type = "response")

write.csv(as.data.frame(anova_disc_meq_psqi), file.path(output_dir, "t2l_discrimination_am_pm_meq_psqi_glmm_anova.csv"))
write.csv(as.data.frame(summary(meq_slopes_psqi)), file.path(output_dir, "t2l_discrimination_meq_slopes_by_group_psqi.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(am_pm_by_meq_psqi, type = "response")),
          file.path(output_dir, "t2l_discrimination_am_pm_by_meq_psqi.csv"), row.names = FALSE)
saveRDS(m_disc_meq_psqi, file.path(output_dir, "t2l_discrimination_am_pm_meq_psqi_glmm.rds"))

####################################################
# Does sleep quality interact with session and AM/PM?
# ACC ~ baseline_z + start * session * meq_z + start * session * psqi_z + (1 + session | subject) + (1 + start | item)
####################################################

m_disc_psqi_int <- glmer(acc ~ baseline_z + start * session * meq_z + start * session * psqi_z +
                           (1 + session | subject) + (1 + start | item),
                         data = disc_meq_psqi, family = binomial, control = ctrl)

summary(m_disc_psqi_int)
isSingular(m_disc_psqi_int)
m_disc_psqi_int@optinfo$conv$lme4$messages   # NULL = no convergence warnings

anova_disc_psqi_int <- Anova(m_disc_psqi_int, type = 3)
anova_disc_psqi_int
anova(m_disc_meq_psqi, m_disc_psqi_int)   # LRT for all PSQI interaction terms (7 df)

# PSQI slope (per 1 SD) by group and session
psqi_slopes <- emtrends(m_disc_psqi_int, ~ start | session, var = "psqi_z")
psqi_slopes
contrast(emtrends(m_disc_psqi_int, ~ start, var = "psqi_z"), method = "revpairwise")   # PM - AM, averaged over sessions

write.csv(as.data.frame(anova_disc_psqi_int), file.path(output_dir, "t2l_discrimination_psqi_interaction_glmm_anova.csv"))
write.csv(as.data.frame(summary(psqi_slopes)), file.path(output_dir, "t2l_discrimination_psqi_slopes_by_group_session.csv"), row.names = FALSE)
saveRDS(m_disc_psqi_int, file.path(output_dir, "t2l_discrimination_psqi_interaction_glmm.rds"))

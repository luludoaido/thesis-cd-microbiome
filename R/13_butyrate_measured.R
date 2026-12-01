# --- 13 H3a: measured butyrate and propionate (HMP2) ---
# Compares CD and controls in measured butyrate and propionate, and checks whether measured
# butyrate goes with the H2b butyrate producers and the butyrate enzymes of the same stool
# sample. HMP2 only, exploratory (14 controls, see methods 0.9).

# Results:
# - CD effect on butyrate and propionate: lmer with centre and person (main), Wilcoxon on the
#   median per person (check); 95 % CI
# - measured butyrate vs. H2b producers and vs. each butyrate enzyme (same stool sample, lmer)

# Methods: docs/methods.md, section 15

library(tidyverse)
library(lme4)
library(lmerTest)
source("R/00_setup.R")

outdir <- file.path(dir_results, "hypotheses")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
folder <- file.path(dir_processed, "hmp2")

scfa <- read_csv(file.path(folder, "hmp2_scfa.csv"), show_col_types = FALSE) %>%
  mutate(diagnosis = factor(diagnosis, levels = c("control", "cd")),
         log_butyrate = log10(butyrate), log_propionate = log10(propionate))
cat("samples:", nrow(scfa), " persons:", n_distinct(scfa$subject_id), "\n")
print(scfa %>% distinct(subject_id, diagnosis) %>% count(diagnosis))

# --- CD vs. controls (see methods 1.11, 15.2) ---
test_scfa <- function(y) {
  d <- scfa %>% mutate(y = .data[[y]])
  fit <- lmer(y ~ diagnosis + site + (1 | subject_id), data = d)
  pp <- d %>% group_by(subject_id, diagnosis) %>% summarise(y = median(y), .groups = "drop")
  s <- coef(summary(fit))["diagnosiscd", ]
  ci <- ci_cd(fit)
  tibble(measure = y, samples = nrow(d), persons = n_distinct(d$subject_id),
         median_control = 10^median(pp$y[pp$diagnosis == "control"]),
         median_cd = 10^median(pp$y[pp$diagnosis == "cd"]),
         estimate_log10 = s[["Estimate"]], ci_low = ci[1], ci_high = ci[2],
         p_model = s[["Pr(>|t|)"]],
         p_wilcoxon = wilcox.test(y ~ diagnosis, data = pp, exact = FALSE)$p.value)
}
scfa_tests <- map_dfr(c("log_butyrate", "log_propionate"), test_scfa)
print(scfa_tests, width = Inf)
write_csv(scfa_tests, file.path(outdir, "h3a_scfa_tests.csv"))

# --- Chain: does measured butyrate go with producers and enzymes? (see methods 15.3) ---
# same stool sample; log10 with zeros replaced as in 10.3; diagnosis, centre and person in the model
log_pc <- function(x) log10(ifelse(x > 0, x, min(x[x > 0]) / 2))
rel <- function(d) { m <- as.matrix(d[, -1]); rownames(m) <- d$sample_id; m / rowSums(m) }
S <- rel(read_csv(file.path(folder, "hmp2_species.csv"), show_col_types = FALSE))
G <- rel(read_csv(file.path(folder, "hmp2_genus.csv"), show_col_types = FALSE))
producers <- tibble(sample_id = rownames(S),
                    producers = rowSums(S[, c("Faecalibacterium_prausnitzii", "Eubacterium_rectale",
                                              "Anaerostipes_hadrus", "Eubacterium_hallii")]) +
                                rowSums(G[rownames(S), c("Roseburia", "Coprococcus")]))
enz <- read_csv(file.path(folder, "hmp2_enzymes.csv"), show_col_types = FALSE) %>%
  rename_with(~ sub(":.*", "", .x), -sample_id) %>%
  select(sample_id, `2.3.1.19`, `2.7.2.7`, `2.8.3.8`)

paired <- scfa %>% filter(!is.na(sample_id)) %>%
  inner_join(producers, by = "sample_id") %>% inner_join(enz, by = "sample_id") %>%
  mutate(across(c(producers, `2.3.1.19`, `2.7.2.7`, `2.8.3.8`), log_pc))
cat("paired samples:", nrow(paired), " persons:", n_distinct(paired$subject_id), "\n")

chain <- map_dfr(c("producers", "2.3.1.19", "2.7.2.7", "2.8.3.8"), function(x) {
  d <- paired %>% mutate(x = .data[[x]])
  fit <- lmer(log_butyrate ~ x + diagnosis + site + (1 | subject_id), data = d)
  s <- coef(summary(fit))["x", ]
  ci <- confint(fit, parm = "x", method = "Wald")
  pp <- d %>% group_by(subject_id) %>% summarise(x = median(x), y = median(log_butyrate))
  tibble(predictor = x, samples = nrow(d), persons = n_distinct(d$subject_id),
         slope = s[["Estimate"]], ci_low = ci[1], ci_high = ci[2], p = s[["Pr(>|t|)"]],
         spearman_per_person = cor(pp$x, pp$y, method = "spearman"))
})
print(chain, width = Inf)
write_csv(chain, file.path(outdir, "h3a_butyrate_chain.csv"))

# --- Plot: butyrate and propionate per person ---
p <- scfa %>%
  group_by(subject_id, diagnosis) %>%
  summarise(Butyrate = median(butyrate), Propionate = median(propionate), .groups = "drop") %>%
  pivot_longer(c(Butyrate, Propionate), names_to = "metabolite", values_to = "value") %>%
  ggplot(aes(diagnosis, value, colour = diagnosis)) +
  geom_boxplot(outlier.shape = NA, width = .55) +
  geom_jitter(width = .15, alpha = .7, size = 1.5) +
  scale_y_log10() +
  scale_colour_manual(values = col_diag, guide = "none") +
  facet_wrap(~ metabolite, scales = "free_y") +
  labs(x = NULL, y = "Peak intensity (log scale)",
       title = "Measured butyrate and propionate in HMP2 (median per person)") +
  theme_plot
ggsave(file.path(outdir, "h3a_scfa_cd_vs_control.png"), p, width = 7, height = 4.5, dpi = 200)

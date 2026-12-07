# --- 12 H3a: butyrate and propionate genes ---
# Compares CD and controls in the enzymes of butyrate and propionate production, tests whether
# the butyrate producers of H2b explain a difference, and shows which bacteria carry the
# enzymes (HMP2). Franzosa and HMP2 only.

# Results:
# - CD effect per enzyme: 3 butyrate enzymes (main, Holm over 3) and 3 propionate enzymes
#   (exploratory, Holm over the tested ones); Franzosa Wilcoxon (main), lm with centre as check,
#   without antibiotics; HMP2 lmer (main), Wilcoxon on the median per person as check; 95 % CI
# - HMP2 butyrate pathways, same tests (check)
# - CD effect per butyrate enzyme with the H2b butyrate producers in the model
# - HMP2: share of each butyrate enzyme per genus, CD vs. controls

# Methods: docs/methods.md, section 14

library(tidyverse)
library(lme4)
library(lmerTest)
source("R/00_setup.R")

outdir <- file.path(dir_results, "hypotheses")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

enzymes <- tribble(
  ~ec,        ~name,                             ~product,
  "2.3.1.19", "Phosphate butyryltransferase",    "butyrate",
  "2.7.2.7",  "Butyrate kinase",                 "butyrate",
  "2.8.3.8",  "Acetate CoA-transferase",         "butyrate",
  "4.1.1.41", "Methylmalonyl-CoA decarboxylase", "propionate",
  "4.2.1.28", "Propanediol dehydratase",         "propionate",
  "4.2.1.54", "Lactoyl-CoA dehydratase",         "propionate")
butyrate_ec <- enzymes$ec[enzymes$product == "butyrate"]
min_present <- 0.10   # enzyme tested only if found in >= 10 % of the samples (see methods 14.1)

# H2b butyrate producers (see methods 11.3, 11.6)
producer_species <- c("Faecalibacterium_prausnitzii", "Eubacterium_rectale",
                      "Anaerostipes_hadrus", "Eubacterium_hallii")
producer_genera  <- c("Roseburia", "Coprococcus")

# --- Load ---
rel <- function(d) {
  m <- as.matrix(d[, -1])
  rownames(m) <- d$sample_id
  m / rowSums(m)
}

load_cohort <- function(cohort) {
  folder <- file.path(dir_processed, cohort)
  read <- function(name) read_csv(file.path(folder, paste0(cohort, "_", name, ".csv")), show_col_types = FALSE)
  meta <- read("meta") %>% mutate(diagnosis = factor(diagnosis, levels = c("control", "cd")))
  X <- read("enzymes")
  # one column per EC number (Franzosa "X2.3.1.19..Phosphate...", HMP2 "2.3.1.19: Phosphate ...")
  ec_of <- str_extract(names(X), "[0-9]+\\.[0-9]+\\.[0-9]+\\.[0-9]+")
  X <- X[, c(1, match(enzymes$ec, ec_of))] %>% set_names(c("sample_id", enzymes$ec))
  S <- rel(read("species"))
  G <- rel(read("genus"))
  stopifnot(producer_species %in% colnames(S), producer_genera %in% colnames(G))
  prod <- tibble(sample_id = rownames(S),
                 producers = rowSums(S[, producer_species]) + rowSums(G[rownames(S), producer_genera]))
  meta %>% select(sample_id, subject_id, diagnosis, site, antibiotic) %>%
    inner_join(X, by = "sample_id") %>% left_join(prod, by = "sample_id")
}
data <- set_names(map(c("franzosa", "hmp2"), load_cohort), c("franzosa", "hmp2"))

# log10, zeros replaced by half the smallest non-zero value of the cohort (as methods 10.3)
log_pc <- function(x) log10(ifelse(x > 0, x, min(x[x > 0]) / 2))
data <- map(data, ~ mutate(.x, log_producers = log_pc(producers)))

presence <- imap_dfr(data, ~ tibble(cohort = .y, measure = enzymes$ec,
                                    present_pct = colMeans(.x[enzymes$ec] > 0) * 100))
print(presence, n = Inf)
tested <- function(cohort, ecs) intersect(ecs, presence$measure[presence$cohort == cohort &
                                                                  presence$present_pct >= min_present * 100])

# --- Tests (see methods 1.11, 14.2) ---
# Franzosa: Wilcoxon (main) and lm with centre (check); HMP2: lmer with person (main) and
# Wilcoxon on the median per person (check). "extra" adds a covariate (H2b producers).
test_one <- function(d, cohort, y, label, extra = NULL) {
  d$y <- log_pc(d[[y]])
  rhs <- paste(c("diagnosis", extra, "site"), collapse = " + ")
  if (cohort == "hmp2") {
    fit <- lmer(as.formula(paste("y ~", rhs, "+ (1 | subject_id)")), data = d)
    pp <- d %>% group_by(subject_id, diagnosis) %>% summarise(y = median(y), .groups = "drop")
  } else {
    fit <- lm(as.formula(paste("y ~", rhs)), data = d)
    pp <- d
  }
  s <- coef(summary(fit))["diagnosiscd", ]
  ci <- ci_cd(fit)
  tibble(cohort, measure = y, analysis = label, samples = nrow(d), persons = n_distinct(d$subject_id),
         median_control = 10^median(pp$y[pp$diagnosis == "control"]),
         median_cd = 10^median(pp$y[pp$diagnosis == "cd"]),
         p_wilcoxon = if (is.null(extra)) wilcox.test(y ~ diagnosis, data = pp, exact = FALSE)$p.value else NA_real_,
         estimate_log10 = s[["Estimate"]], ci_low = ci[1], ci_high = ci[2],
         p_model = s[[grep("^Pr", names(s))]])
}

# HMP2 pathways as check (see methods 4.8)
paths <- read_csv(file.path(dir_processed, "hmp2/hmp2_pathways.csv"), show_col_types = FALSE) %>%
  rename_with(~ sub(":.*", "", .x), -sample_id)
hmp2_paths <- data$hmp2 %>% select(sample_id, subject_id, diagnosis, site) %>% inner_join(paths, by = "sample_id")
path_ids <- setdiff(names(paths), "sample_id")

fr <- data$franzosa
hm <- data$hmp2
tests <- bind_rows(
  map_dfr(tested("franzosa", enzymes$ec), ~ test_one(fr, "franzosa", .x, "main")),
  map_dfr(tested("franzosa", enzymes$ec), ~ test_one(filter(fr, antibiotic == "No"), "franzosa", .x, "without antibiotics")),
  map_dfr(tested("hmp2", enzymes$ec), ~ test_one(hm, "hmp2", .x, "main")),
  map_dfr(path_ids, ~ test_one(hmp2_paths, "hmp2", .x, "pathway (check)")),
  map_dfr(tested("franzosa", butyrate_ec), ~ test_one(fr, "franzosa", .x, "with H2b producers", "log_producers")),
  map_dfr(tested("hmp2", butyrate_ec), ~ test_one(hm, "hmp2", .x, "with H2b producers", "log_producers"))) %>%
  left_join(select(enzymes, measure = ec, name, product), by = "measure") %>%
  mutate(product = replace_na(product, "butyrate pathway"),
         p_main = if_else(cohort == "franzosa", p_wilcoxon, p_model)) %>%
  group_by(cohort, analysis, product) %>%
  mutate(p_holm = if (first(analysis) == "main") p.adjust(p_main, "holm") else NA_real_) %>%
  ungroup()
print(tests, n = Inf, width = Inf)
write_csv(tests, file.path(outdir, "h3a_enzyme_tests.csv"))

# --- Link to H2b: how much does the CD effect change with the producers in the model? ---
link <- tests %>%
  filter(measure %in% butyrate_ec, analysis %in% c("main", "with H2b producers")) %>%
  select(cohort, measure, name, analysis, estimate_log10) %>%
  pivot_wider(names_from = analysis, values_from = estimate_log10) %>%
  mutate(change_pct = (`with H2b producers` - main) / abs(main) * 100)
print(link)
write_csv(link, file.path(outdir, "h3a_link_h2b.csv"))

# --- HMP2: which bacteria carry the butyrate enzymes? (see methods 14.3) ---
contrib <- read_csv(file.path(dir_processed, "hmp2/hmp2_enzymes_by_species.csv"), show_col_types = FALSE) %>%
  mutate(ec = sub(":.*", "", ec), genus = replace_na(genus, "unclassified")) %>%
  filter(ec %in% butyrate_ec) %>%
  inner_join(select(hm, sample_id, diagnosis), by = "sample_id") %>%
  group_by(ec, diagnosis, genus) %>%
  summarise(cpm = sum(cpm), .groups = "drop_last") %>%
  mutate(share_pct = cpm / sum(cpm) * 100) %>%
  ungroup() %>%
  mutate(h2b_producer = genus %in% c("Faecalibacterium", "Roseburia", "Coprococcus", "Anaerostipes")) %>%
  arrange(ec, diagnosis, desc(share_pct))
print(contrib %>% group_by(ec, diagnosis) %>% slice_head(n = 5), n = Inf)
print(contrib %>% group_by(ec, diagnosis) %>% summarise(h2b_genera_pct = sum(share_pct[h2b_producer]), .groups = "drop"))
write_csv(contrib, file.path(outdir, "h3a_enzyme_contributors.csv"))

# --- Plot: CD effect per enzyme, both cohorts (main analysis) ---
p <- tests %>%
  filter(analysis == "main") %>%
  mutate(label = paste0(name, " (", measure, ")"),
         cohort = recode(cohort, franzosa = "Franzosa", hmp2 = "HMP2"),
         significant = factor(p_holm < 0.05, levels = c(TRUE, FALSE))) %>%
  ggplot(aes(estimate_log10, label, colour = cohort, shape = significant)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), position = position_dodge(width = 0.5)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "Holm p < 0.05", drop = FALSE) +
  facet_grid(product ~ ., scales = "free_y", space = "free_y") +
  labs(x = "CD vs. controls (log10, 95 % CI)", y = NULL, colour = NULL,
       title = "Butyrate and propionate enzymes in CD") +
  theme_plot
ggsave(file.path(outdir, "h3a_enzymes_forest.png"), p, width = 8, height = 6, dpi = 200)

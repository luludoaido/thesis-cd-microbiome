# --- 14 ML: diet score (HMP2) ---
# Trains a classifier for plant-based (vegan + vegetarian) vs. omnivore diet on DeFilippis 2019,
# applies it to HMP2 and compares CD and controls. HMP2 only, because the genera that carry the
# signal are missing in the MetaPhlAn 2 profiles of Franzosa (see methods 16.1). Exploratory.

# Results:
# - cross-validated AUC in DeFilippis and permutation test
# - genera in the final model with their coefficients
# - CD effect on the score: lmer with centre and person
# - CD effect with the MD-index in the model (is it dysbiosis rather than diet?)
# - check: model retrained without Lachnoclostridium (AUC and CD effect)
# - check: both models in centre M only, where CD and controls are balanced
# - check: model retrained without all literature IBD taxa (AUC and CD effect)
# - forest plot of the CD effect in all models
# - bar plot of the genera in the final model

# Methods: docs/methods.md, section 16

library(tidyverse)
library(glmnet)
library(lme4)
library(lmerTest)
source("R/00_setup.R")

outdir <- file.path(dir_results, "hypotheses")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
min_prev <- 0.10   # genus used if present in >= 10 % of the training samples (see methods 1.3)
n_repeats <- 20    # repeats of the 5-fold cross-validation
n_perm <- 100      # permutations of the diet labels

# --- Training data: DeFilippis, genus level ---
raw <- file.path(dir_raw, "cmd")
tax <- read_csv(file.path(raw, "DeFilippisF_2019_taxonomy.csv"), show_col_types = FALSE)
taxa <- read.csv(file.path(raw, "DeFilippisF_2019_taxa.csv"), row.names = 1, check.names = FALSE)
meta_def <- read.csv(file.path(raw, "DeFilippisF_2019_metadata.csv"), row.names = 1, check.names = FALSE)
G_def <- t(rowsum(as.matrix(taxa[!is.na(tax$genus), ]), tax$genus[!is.na(tax$genus)]))
G_def <- G_def / rowSums(G_def)
y <- meta_def[rownames(G_def), "diet"] != "omnivore"   # TRUE = plant-based
print(table(plant_based = y))

# --- HMP2, same genera ---
hm_meta <- read_csv(file.path(dir_processed, "hmp2/hmp2_meta.csv"), show_col_types = FALSE) %>%
  mutate(diagnosis = factor(diagnosis, levels = c("control", "cd")))
G_hm <- read_csv(file.path(dir_processed, "hmp2/hmp2_genus.csv"), show_col_types = FALSE) %>%
  column_to_rownames("sample_id") %>% as.matrix()
G_hm <- G_hm / rowSums(G_hm)

genera <- intersect(colnames(G_def)[colMeans(G_def > 0) >= min_prev], colnames(G_hm))
pc <- min(G_def[, genera][G_def[, genera] > 0]) / 2   # zeros: half the smallest training value (as 10.3)
to_x <- function(G) log10(G[, genera] + pc)
X_def <- to_x(G_def)
X_hm <- to_x(G_hm)
cat("genera used:", length(genera), "\n")

# --- Cross-validated AUC (see methods 16.2) ---
auc <- function(y, p) { r <- rank(p); (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y)) }
cv_auc <- function(X, y) {
  folds <- integer(length(y))   # stratified: same diet share in every fold
  folds[y] <- sample(rep(1:5, length.out = sum(y)))
  folds[!y] <- sample(rep(1:5, length.out = sum(!y)))
  p <- numeric(length(y))
  for (k in 1:5) {
    fit <- cv.glmnet(X[folds != k, ], y[folds != k], family = "binomial", alpha = 1, nfolds = 5)
    p[folds == k] <- predict(fit, X[folds == k, ], s = "lambda.min", type = "response")
  }
  auc(y, p)
}
set.seed(seed)
auc_real <- replicate(n_repeats, cv_auc(X_def, y))
set.seed(seed)
auc_perm <- replicate(n_perm, cv_auc(X_def, sample(y)))
quality <- tibble(auc_mean = mean(auc_real), auc_min = min(auc_real), auc_max = max(auc_real),
                  perm_mean = mean(auc_perm), perm_95 = quantile(auc_perm, .95),
                  p_perm = (sum(auc_perm >= mean(auc_real)) + 1) / (n_perm + 1))
print(quality)
write_csv(quality, file.path(outdir, "ml_diet_cv.csv"))

# --- Final model on all DeFilippis samples ---
set.seed(seed)
final <- cv.glmnet(X_def, y, family = "binomial", alpha = 1, nfolds = 5)
coefs <- coef(final, s = "lambda.min")[-1, 1]
coefs <- tibble(genus = names(coefs), coef = coefs) %>% filter(coef != 0) %>% arrange(coef)
print(coefs)   # positive = more in plant-based diets
write_csv(coefs, file.path(outdir, "ml_diet_model_genera.csv"))

# --- Score in HMP2: log-odds for the tests, probability (0-1) for display ---
scores <- tibble(sample_id = rownames(X_hm),
                 logodds = as.numeric(predict(final, X_hm, s = "lambda.min", type = "link"))) %>%
  mutate(score = plogis(logodds)) %>%
  inner_join(hm_meta %>% select(sample_id, subject_id, diagnosis, site), by = "sample_id")
write_csv(scores, file.path(outdir, "ml_diet_scores_hmp2.csv"))

# --- CD vs. controls: lmer with centre and person (see methods 1.5, 16.3) ---
cd_effect <- function(d, label, extra = NULL) {
  rhs <- paste(c("diagnosis", extra, if (n_distinct(d$site) > 1) "site"), collapse = " + ")
  fit <- lmer(as.formula(paste("logodds ~", rhs, "+ (1 | subject_id)")), data = d)
  s <- coef(summary(fit))["diagnosiscd", ]
  ci <- ci_cd(fit)
  tibble(model = label, samples = nrow(d), persons = n_distinct(d$subject_id),
         estimate_logodds = s[["Estimate"]], ci_low = ci[1], ci_high = ci[2],
         odds_ratio = exp(s[["Estimate"]]), p_model = s[["Pr(>|t|)"]])
}
cd_test <- cd_effect(scores, "Main model") %>% mutate(auc_mean = mean(auc_real))

# --- Check: is the CD effect dysbiosis rather than diet? (see methods 16.3) ---
md <- read_csv(file.path(outdir, "dysbiosis_scores.csv"), show_col_types = FALSE) %>%
  select(sample_id, md_pascal)
md_check <- cd_effect(scores %>% inner_join(md, by = "sample_id"), "With MD-index", "md_pascal")

# --- Check: model without Lachnoclostridium (see methods 16.3) ---
# the CD effect came almost entirely from this genus, which is increased in IBD dysbiosis
# (C. bolteae, C. clostridioforme, C. symbiosum); the model is retrained without it
drop <- "Lachnoclostridium"
keep <- setdiff(genera, drop)
set.seed(seed)
auc_drop <- replicate(n_repeats, cv_auc(X_def[, keep], y))
set.seed(seed)
final_drop <- cv.glmnet(X_def[, keep], y, family = "binomial", alpha = 1, nfolds = 5)
scores_drop <- scores %>%
  mutate(logodds = as.numeric(predict(final_drop, X_hm[sample_id, keep], s = "lambda.min", type = "link")))
drop_effect <- cd_effect(scores_drop, paste("Without", drop)) %>%
  mutate(auc_mean = mean(auc_drop),
         genera_in_model = paste(names(which(coef(final_drop, s = "lambda.min")[-1, 1] != 0)), collapse = ", "))

# --- Check: centre M only (centre C has 1 control and 18 CD, see methods 16.3) ---
centre_m <- bind_rows(cd_effect(filter(scores, site == "M"), "Main model, centre M"),
                      cd_effect(filter(scores_drop, site == "M"), paste0("Without ", drop, ", centre M")))

# --- Check: model without literature IBD taxa (see methods 16.4) ---
# all taxa of the two MD-index signatures (Pascal 2017, Gevers 2014; methods 10.2), both
# directions, plus the genera of the IBD dysbiosis species in Lloyd-Price 2019.
# Gevers orders Bacteroidales and Clostridiales stay: they contain most genera.
ibd_family <- c("Enterobacteriaceae", "Pasteurellaceae", "Veillonellaceae", "Fusobacteriaceae",
                "Neisseriaceae", "Micrococcaceae", "Bifidobacteriaceae", "Akkermansiaceae",
                "Christensenellaceae", "Peptostreptococcaceae")
ibd_order <- c("Erysipelotrichales", "Coriobacteriales", "Eggerthellales")
ibd_genus <- c("Gemella", "Escherichia", "Fusobacterium", "Faecalibacterium", "Anaerostipes",
               "Collinsella", "Methanobrevibacter",   # Pascal 2017
               "Lachnoclostridium", "Hungatella")      # Lloyd-Price 2019
drop_ibd <- tax %>%
  filter(genus %in% genera,
         family %in% ibd_family | order %in% ibd_order | genus %in% ibd_genus) %>%
  pull(genus) %>% unique()
keep_ibd <- setdiff(genera, drop_ibd)
cat("IBD genera removed:", length(drop_ibd), "- genera left:", length(keep_ibd), "\n")
set.seed(seed)
auc_ibd <- replicate(n_repeats, cv_auc(X_def[, keep_ibd], y))
set.seed(seed)
final_ibd <- cv.glmnet(X_def[, keep_ibd], y, family = "binomial", alpha = 1, nfolds = 5)
scores_ibd <- scores %>%
  mutate(logodds = as.numeric(predict(final_ibd, X_hm[sample_id, keep_ibd], s = "lambda.min", type = "link")))
ibd_effect <- cd_effect(scores_ibd, "Without IBD taxa") %>%
  mutate(auc_mean = mean(auc_ibd), auc_min = min(auc_ibd), auc_max = max(auc_ibd),
         genera_in_model = paste(names(which(coef(final_ibd, s = "lambda.min")[-1, 1] != 0)), collapse = ", "))

cd_models <- bind_rows(cd_test, md_check, drop_effect, centre_m, ibd_effect)
print(cd_models, width = Inf)
write_csv(cd_models, file.path(outdir, "ml_diet_cd_vs_control.csv"))

# --- Forest plot: CD effect in all models ---
p <- cd_models %>%
  mutate(model = fct_rev(fct_inorder(model))) %>%
  ggplot(aes(estimate_logodds, model)) +
  geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), colour = col_diag[["cd"]]) +
  labs(x = "CD vs. controls (log-odds plant-based, 95 % CI)", y = NULL,
       title = "Diet score in HMP2", subtitle = "lmer with person (and centre when both centres are used)") +
  theme_plot
ggsave(file.path(outdir, "ml_diet_score_hmp2.png"), p, width = 7.5, height = 4, dpi = 200)

# --- Plot: genera in the final model ---
p_coef <- coefs %>%
  mutate(genus = fct_reorder(genus, coef),
         direction = if_else(coef > 0, "plant-based", "omnivore")) %>%
  ggplot(aes(coef, genus, fill = direction)) +
  geom_col() +
  geom_vline(xintercept = 0, colour = "grey60") +
  scale_fill_manual(values = c(omnivore = okabe_ito[["vermillion"]], `plant-based` = okabe_ito[["green"]])) +
  labs(x = "LASSO coefficient (log10 abundance)", y = NULL, fill = NULL,
       title = "Diet model: 8 genera", subtitle = "Trained on De Filippis 2019") +
  theme_plot
ggsave(file.path(outdir, "ml_diet_model_genera.png"), p_coef, width = 6, height = 3.5, dpi = 200)

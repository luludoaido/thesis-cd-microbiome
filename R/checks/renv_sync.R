# --- renv: lock file in sync with the scripts ---
# Checks which packages the scripts load, records missing ones in renv.lock
# and confirms that the project is consistent.
# Run from the project folder: Rscript R/checks/renv_sync.R

# Result 2026-12-07: Maaslin2 and glmnet (plus 44 dependencies) were missing in renv.lock

# 1. Packages loaded in R/ (data/ and results/ are skipped via .renvignore)
used <- unique(renv::dependencies("R", quiet = TRUE)$Package)

# 2. Packages recorded in renv.lock
locked <- names(renv::lockfile_read()$Packages)

# 3. Loaded but not recorded (base packages such as stats are never recorded)
base_pkgs <- rownames(installed.packages(priority = "base"))
missing <- setdiff(used, c(locked, base_pkgs))

if (length(missing) == 0) {
  message("renv.lock already contains every package the scripts load.")
} else {
  message("Missing in renv.lock: ", paste(sort(missing), collapse = ", "))

  # 4. Not installed at all -> install first (Bioconductor packages via renv too)
  not_installed <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
  if (length(not_installed) > 0) {
    stop("Not installed: ", paste(not_installed, collapse = ", "),
         "\nInstall with renv::install(), e.g. renv::install(\"bioc::Maaslin2\"), then run again.")
  }

  # 5. Record installed versions (incl. dependencies) in renv.lock
  renv::snapshot(prompt = FALSE)
}

# 6. Final check: should print "No issues found"
renv::status()

# prepare_contract_info.R
# Flags contracts that continue earlier projects (Phase 2+, continuation,
# completion of, remaining works), so the manuscript can re-run H4 on new
# starts only. Run ONCE on your laptop, then upload the output file to
# ~/Final Project/data on the server.
#
#   source("prepare_contract_info.R")
#
# Writes: <repo>/data/contracts_info.rds  (contractId, continuation flag)

# ---- EDIT THESE TWO PATHS (same as prepare_manuscript_data.R) ----
gis  <- "C:/Users/Admin/OneDrive - Georgetown University/Desktop/GIS"
repo <- "C:/Users/Admin/OneDrive - Georgetown University/Desktop/manuscript_data"
# ------------------------------------------------------------------

library(dplyr)

out <- file.path(repo, "data")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

pf <- readRDS(file.path(gis, "portal_flood_all.rds")) |>
  distinct(contractId, .keep_all = TRUE)

# Later phases (2 or higher, arabic or roman), continuations, completions
pat <- paste0(
  "phase\\s*-?\\s*(0?[2-9]|1[0-9]|ii|iii|iv|v|vi|vii|viii|ix|x)\\b",
  "|\\bcontinuation\\b|\\bcont'?d?\\.(\\s|$)|\\bcompletion of\\b",
  "|\\bremaining (works|portion|section)")

info <- pf |>
  transmute(contractId,
            continuation = grepl(pat, tolower(description), perl = TRUE))

saveRDS(info, file.path(out, "contracts_info.rds"))

# ---- Quick check: share flagged and examples to eyeball ----
cat("Contracts flagged as continuations:",
    sum(info$continuation), "of", nrow(info),
    sprintf("(%.1f%%)\n", 100 * mean(info$continuation)))
set.seed(1)
pf |>
  filter(contractId %in% info$contractId[info$continuation]) |>
  slice_sample(n = 15) |>
  pull(description) |>
  print()

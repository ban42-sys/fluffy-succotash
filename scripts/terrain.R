# terrain.R
# Does terrain raise flood control costs?
# 1. Builds district terrain variables
#    from a 1 km elevation grid (SRTM,
#    via the geodata package):
#    mean elevation, mean slope,
#    ruggedness (TRI), share of steep
#    land (slope > 18%), share of
#    lowland (< 20 m).
# 2. Tests terrain against three
#    outcomes: total money, number of
#    contracts, average contract size,
#    on top of the M4 controls.
# 3. Panel: does the terrain pattern
#    change in the 2023-25 formula
#    period (district envelopes)?
# Needs: flood_panel.rds,
#        analysis_units.rds
# Writes: terrain_units.rds / .csv,
#         reg_terrain.csv
# Run with: source(file.choose())

setwd(paste0("C:/Users/Admin/",
  "OneDrive - Georgetown University",
  "/Desktop/GIS"))
pk <- c("geodata", "terra", "sf",
  "dplyr", "sandwich", "lmtest")
miss <- pk[!pk %in%
  rownames(installed.packages())]
if (length(miss)) install.packages(miss)
library(geodata); library(terra)
library(sf); library(dplyr)
library(sandwich); library(lmtest)
sf_use_s2(FALSE)

# ---- 1. Elevation and terrain ----
message("Downloading elevation ",
  "(about 1 km grid)...")
dem <- elevation_30s(country = "PHL",
  path = ".")
slp <- terrain(dem, "slope",
  unit = "degrees")
tri <- terrain(dem, "TRI")
steep <- slp > 10.2  # = 18% slope
low <- dem < 20
st <- c(dem, slp, tri, steep, low)
names(st) <- c("elev_mean",
  "slope_mean", "tri_mean",
  "share_steep", "share_lowland")

au <- readRDS("analysis_units.rds") |>
  select(unit)
v <- vect(st_transform(au, crs(dem)))
message("Summarising by district...")
ex <- extract(st, v, fun = mean,
  na.rm = TRUE, ID = FALSE)
tu <- bind_cols(
  st_drop_geometry(au), ex)
saveRDS(tu, "terrain_units.rds")
write.csv(tu, "terrain_units.csv",
  row.names = FALSE)

cat("\n===== TERRAIN SUMMARY =====\n")
print(summary(tu[, -1]))

# ---- 2. District cross-section ----
panel <- readRDS("flood_panel.rds")
isl <- function(r) case_when(
  grepl("NCR", r) ~ "NCR",
  grepl("Region (VI|VII|VIII)\\b|Negros",
    r) ~ "Visayas",
  grepl(paste0("Region (IX|X|XI|XII|",
    "XIII)\\b|Bangsamoro|BARMM"), r) ~
    "Mindanao",
  TRUE ~ "Luzon")

cs <- panel |>
  group_by(unit) |>
  summarise(
    spend = sum(spend_all),
    n_con = sum(n_contracts),
    oda_any = as.integer(
      sum(oda_amt, na.rm = TRUE) > 0),
    across(c(region, pop, exp_high,
      exp_med, exp_low, poverty_avg,
      area_km2, dist_manila_km,
      zero_exposed_flag, noah_missing),
      first),
    .groups = "drop") |>
  filter(noah_missing == 0,
    spend > 0, n_con > 0) |>
  left_join(tu, by = "unit") |>
  mutate(
    ls = log(spend),
    ln = log(n_con),
    lavg = log(spend / n_con),
    lhigh = log1p(exp_high),
    lmed = log1p(exp_med),
    llow = log1p(exp_low),
    lpop = log(pop),
    larea = log(area_km2),
    ldist = log1p(dist_manila_km),
    island = factor(isl(region),
      levels = c("Luzon", "NCR",
        "Visayas", "Mindanao")),
    barmm = as.integer(grepl(
      "Bangsamoro|BARMM", region)))

ctrl <- paste("lhigh + lmed + llow +",
  "zero_exposed_flag + poverty_avg +",
  "lpop + larea + ldist + island +",
  "barmm + oda_any")
terr <- "slope_mean + share_lowland"

tidy_hc <- function(m, name) {
  ct <- coeftest(m,
    vcov. = vcovHC(m, type = "HC1"))
  data.frame(model = name,
    term = rownames(ct),
    est = round(ct[, 1], 4),
    se = round(ct[, 2], 4),
    p = round(ct[, 4], 3),
    row.names = NULL)
}

outs <- c(
  "Total money" = "ls",
  "Number of contracts" = "ln",
  "Average contract size" = "lavg")

cat("\n===== TERRAIN, DISTRICT",
  "TOTALS 2016-2025 =====\n")
cat("(M4 controls included; robust SE)\n")
res <- list()
for (o in names(outs)) {
  m0 <- lm(as.formula(paste(outs[o],
    "~", ctrl)), data = cs)
  m1 <- lm(as.formula(paste(outs[o],
    "~", ctrl, "+", terr)), data = cs)
  t <- tidy_hc(m1, o)
  res[[o]] <- t
  cat("\n", o, " (n =", nobs(m1),
    ") R2 without terrain",
    round(summary(m0)$r.squared, 3),
    "-> with",
    round(summary(m1)$r.squared, 3),
    "\n")
  print(t[t$term %in% c("slope_mean",
    "share_lowland", "lhigh"),
    c("term", "est", "se", "p")],
    row.names = FALSE)
}

# Alternative terrain measure
cat("\n--- Check: ruggedness and steep",
  "share instead of slope ---\n")
for (o in names(outs)) {
  m2 <- lm(as.formula(paste(outs[o],
    "~", ctrl,
    "+ tri_mean + share_steep +",
    "share_lowland")), data = cs)
  t <- tidy_hc(m2, o)
  cat(o, "\n")
  print(t[t$term %in% c("tri_mean",
    "share_steep", "share_lowland"),
    c("term", "est", "se", "p")],
    row.names = FALSE)
}

# ---- 3. Panel: formula period ----
cat("\n===== PANEL: TERRAIN x FORMULA",
  "PERIOD (year FE, SE clustered by",
  "district) =====\n")
pn <- panel |>
  filter(noah_missing == 0) |>
  left_join(tu, by = "unit") |>
  mutate(
    ly = log1p(spend_all),
    lnc = log1p(n_contracts),
    lexp = log1p(pop_exposed),
    lpop = log(pop))
pres <- list()
for (o in c(ly = "Money",
  lnc = "Contracts")) {
  y <- names(which(c(ly = "Money",
    lnc = "Contracts") == o))
  m <- lm(as.formula(paste(y,
    "~ slope_mean * formula_period +",
    "share_lowland * formula_period +",
    "lexp + lpop + poverty +",
    "zero_exposed_flag + factor(year)")),
    data = pn)
  ct <- coeftest(m, vcov. =
    vcovCL(m, cluster = ~unit))
  d <- data.frame(model = o,
    term = rownames(ct),
    est = round(ct[, 1], 4),
    se = round(ct[, 2], 4),
    p = round(ct[, 4], 3),
    row.names = NULL)
  d <- d[grepl("slope|lowland", d$term), ]
  pres[[o]] <- d
  cat("\n", o, "\n")
  print(d[, -1], row.names = FALSE)
}

write.csv(bind_rows(c(res, pres)),
  "reg_terrain.csv", row.names = FALSE)
cat("\nSaved terrain_units.csv and",
  "reg_terrain.csv\n")

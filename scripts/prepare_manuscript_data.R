# prepare_manuscript_data.R
# Copies small, render-ready data from the GIS working folder into the
# manuscript repo's data/ folder, and runs the slow Monte Carlo hazard
# test once (so the manuscript renders quickly).
#
# Run ONCE from Positron (or RStudio) after cloning your repo:
#   1. Edit the two paths below.
#   2. source("scripts/prepare_manuscript_data.R")
#
# Writes into <repo>/data/:
#   flood_panel.rds      district x year panel (main dataset)
#   units_sf.rds         simplified district boundaries
#   contracts_pts.rds    contract locations (points)
#   mc_hazard.rds        Monte Carlo hazard-intensity test (999 sims)

# ---- EDIT THESE TWO PATHS ----
gis  <- "C:/Users/Admin/OneDrive - Georgetown University/Desktop/GIS"
repo <- "C:/Users/Admin/OneDrive - Georgetown University/Desktop/manuscript_data"
# ------------------------------

pk <- c("dplyr", "sf", "terra")
miss <- pk[!pk %in% rownames(installed.packages())]
if (length(miss)) install.packages(miss)
library(dplyr); library(sf); library(terra)
sf_use_s2(FALSE)
set.seed(6805)

out <- file.path(repo, "data")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
setwd(gis)

# ---- 1. Panel ----
panel <- readRDS("flood_panel.rds")
saveRDS(panel, file.path(out, "flood_panel.rds"))

# ---- 2. Simplified boundaries ----
units <- readRDS("analysis_units.rds") |>
  select(unit) |>
  st_transform(32651) |>
  st_simplify(dTolerance = 400,
              preserveTopology = TRUE) |>
  st_transform(4326)
saveRDS(units, file.path(out, "units_sf.rds"))

# ---- 3. Contract points ----
pf <- readRDS("portal_flood_all.rds") |>
  distinct(contractId, .keep_all = TRUE) |>
  mutate(year = as.integer(infraYear),
         budget = suppressWarnings(as.numeric(budget)),
         lat = suppressWarnings(as.numeric(latitude)),
         lon = suppressWarnings(as.numeric(longitude))) |>
  filter(year >= 2016, year <= 2025,
         !is.na(lat), !is.na(lon),
         lat > 4, lat < 22, lon > 116, lon < 127)

pts <- pf |>
  select(contractId, year, budget, status, lon, lat) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

# attach unit and drop districts without a NOAH map
measured <- panel |>
  distinct(unit, noah_missing) |>
  filter(noah_missing == 0) |>
  pull(unit)
pts <- pts |>
  st_join(units, join = st_within) |>
  filter(unit %in% measured)
saveRDS(pts, file.path(out, "contracts_pts.rds"))

# ---- 4. Monte Carlo hazard-intensity test ----
# Observed: share of contracts (and pesos) located in medium- or
# high-hazard cells of the NOAH 100-year map.
# Nulls (999 simulations each, same number of points):
#   pop  = points placed where people live (WorldPop-weighted)
#   land = points placed uniformly over land
message("Monte Carlo hazard test (several minutes)...")
h   <- rast("noah_100yr_hazard.tif")
pop <- rast("phl_ppp_2020_UNadj_constrained.tif")
if (!compareGeom(h, pop, stopOnError = FALSE))
  h <- resample(h, pop, method = "near")

haz2 <- ifel(is.na(h), 0, h >= 2)       # 1 = medium/high hazard

pv <- vect(st_transform(pts, crs(h)))
obs_cell <- extract(haz2, pv, ID = FALSE)[, 1]
obs_cell[is.na(obs_cell)] <- 0

# 1 km grid for fast sampling
popA  <- aggregate(pop, 10, sum, na.rm = TRUE)
hpopA <- aggregate(haz2 * ifel(is.na(pop), 0, pop), 10, sum,
                   na.rm = TRUE)
hareA <- aggregate(haz2, 10, mean, na.rm = TRUE)
land  <- rasterize(vect(st_transform(
           units |> filter(unit %in% measured), crs(popA))),
           popA, field = 1)

d <- data.frame(pop  = values(popA)[, 1],
                hpop = values(hpopA)[, 1],
                harea = values(hareA)[, 1],
                land = values(land)[, 1])
d <- d[!is.na(d$land), ]
d$pop[is.na(d$pop)] <- 0
d$fpop <- ifelse(d$pop > 0, d$hpop / d$pop, 0)
d$harea[is.na(d$harea)] <- 0

sim_share <- function(n, w_budget, type) {
  if (type == "pop") {
    idx <- sample.int(nrow(d), n, replace = TRUE, prob = d$pop)
    z <- rbinom(n, 1, d$fpop[idx])
  } else {
    idx <- sample.int(nrow(d), n, replace = TRUE)
    z <- rbinom(n, 1, d$harea[idx])
  }
  b <- sample(w_budget)
  c(count = mean(z), pesos = sum(b * z) / sum(b))
}

periods <- list(`2016-2025` = 2016:2025,
                `2016-2022` = 2016:2022,
                `2023-2025` = 2023:2025)
mc <- list()
for (p in names(periods)) {
  keep <- pts$year %in% periods[[p]]
  z <- obs_cell[keep]
  b <- pts$budget[keep]
  b[is.na(b)] <- 0
  n <- sum(keep)
  obs <- c(count = mean(z), pesos = sum(b * z) / sum(b))
  sims <- list()
  for (type in c("pop", "land")) {
    s <- t(replicate(999, sim_share(n, b, type)))
    sims[[type]] <- s
  }
  mc[[p]] <- list(n = n, obs = obs, sims = sims)
  message("  done: ", p)
}
saveRDS(mc, file.path(out, "mc_hazard.rds"))

cat("\nSaved to", out, ":\n")
print(file.info(list.files(out, full.names = TRUE))[, "size",
      drop = FALSE])

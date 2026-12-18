# check-register.R
#
# RETIRED 2026-12-18: kept as the record of the 8 Dec register check. load-data.R now reads the
# 18 Dec site workbook and the 16 Dec cost workbook, so this script is pinned to the inputs it
# checked then (the 27 Oct audit export, the 9 Jul cost workbook in z-old/, the Shelamar enclosure
# list) rather than to the live scripts.
#
# Read-only check of an asset-register copy (toad-containment-zone/asset-register output) against
# what TCZ-sims reads now (Phase 3, docs/roadmap.md): the Fulcrum audit export in load-data.R, the
# cost workbook ("Analysis": ParentID + Cost/Site), the fence-lengths sheet (Site.ID) and the fence
# enclosures in build-tcz-units.R. Everything joins on the Fulcrum record ID
# (register fulcrum_record_id = export X_record_id = cost ParentID = fence Site.ID).
#
# It answers: which sites are new, gone or merged; whose status or location changed; whether every
# cost and fence row still finds an active site (or which survivor it must move to); which sites
# with works have no cost; and which active sites are within 100 m of each other (merged into one
# unit by build_tcz_units()). It changes nothing; load-data.R still reads the export until the
# warehouse research export exists (the lead's decision, 2026-12-01).
#
# Usage, from the repo root with DATA_PATH set:
#   Rscript src/tcz-sims/check-register.R [register dir]
# The register dir defaults to DATA_PATH/Toads/TCZ/infrastructure/optimisation-data/asset-register.
# Writes out/register-check/ (one CSV per check) and prints a summary.

suppressPackageStartupMessages({ library(sf); library(dplyr) })
sf_use_s2(FALSE)

data.dir <- file.path(Sys.getenv("DATA_PATH"), "Toads/TCZ/infrastructure")
args <- commandArgs(trailingOnly = TRUE)
reg.dir <- if (length(args)) args[1] else file.path(data.dir, "optimisation-data/asset-register")
out.dir <- "out/register-check"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
MERGE_DIST <- 100 # m, as build_tcz_units()

# the inputs load-data.R read before 2026-12-18
data.dump.id <- "089e7bef-6ea8-45d7-a819-a1c964d552fb"
fence.enclosures <- tibble::tribble(
  ~fence,             ~X_record_id,                           ~name,                               ~role,
  "Shelemar Station", "4b523d19-0507-4f30-a6fa-57198c64b1db", "Homestead",                         "anchor",
  "Shelemar Station", "b0494d15-3276-4a99-bfe8-5062215a205f", "P6 bore",                           "enclosed",
  "Shelemar Station", "1726d2c6-8086-4a9e-815b-29ee7fbcf26a", "P3 bore",                           "enclosed",
  "Shelemar Station", "84f4db18-592b-4465-ae3d-aad472f707a6", "Roper 1 bore",                      "enclosed",
  "Shelemar Station", "58ebddd8-4b98-4c82-8d44-c28ccacae11d", "Roper 2 bore",                      "enclosed",
  "Shelemar Station", "c03563db-a23d-42f2-889e-d656ab5402fe", "Typical valve installation",        "enclosed",
  "Shelemar Station", "62bcba07-9446-461b-aba0-644ab6b24354", "Perimeter fence",                   "fence-line",
  "Shelemar Station", "8f4d571c-d68e-4ada-98f4-ba8b55445225", "Shelemar Perimeter Fence West - 3", "fence-line"
)

######## inputs ########
read_reg <- function(f) read.csv(file.path(reg.dir, f), stringsAsFactors = FALSE, na.strings = c("", "NA"))
site <- read_reg("site.csv") |> mutate(active = as.logical(active))
asset <- read_reg("asset.csv")
pw <- read_reg("planned_work.csv")
pw$site_id <- asset$site_id[match(pw$asset_id, asset$asset_id)]

export <- st_read(file.path(data.dir, data.dump.id, "water_point_audit.geojson"), quiet = TRUE) |>
  st_transform(3577)
ex <- st_drop_geometry(export) |>
  transmute(fulcrum_record_id = X_record_id, export_name = name_of_site, export_status = X_status,
            ex_x = st_coordinates(export)[, 1], ex_y = st_coordinates(export)[, 2])

wb <- file.path(data.dir, "optimisation-data/Draft QRA data - Fencing unit rates.xlsx")
costs <- readxl::read_xlsx(file.path(data.dir, "optimisation-data/z-old/Activity Steps Toad project - 4 crew - 9Jul26.xlsx"),
                           sheet = "Analysis", .name_repair = "unique_quiet") |>
  filter(!is.na(ParentID)) |>
  transmute(fulcrum_record_id = ParentID, station = Station, cost_site_name = Site, cost = `Cost/Site`)
fences <- readxl::read_xlsx(wb, sheet = "fence-lengths") |>
  transmute(fulcrum_record_id = Site.ID, fence = Fence, distance, n.gates, erad.units)

# register sites in Albers, plus each site's survivor (itself if active, else the site it merged into)
reg.sf <- st_as_sf(site, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) |> st_transform(3577)
site$x <- st_coordinates(reg.sf)[, 1]; site$y <- st_coordinates(reg.sf)[, 2]
survivor <- function(id) {
  out <- id
  for (k in seq_len(10)) { # follow merge chains
    m <- site$merged_into_site_id[match(out, site$site_id)]
    step <- !is.na(m); if (!any(step)) break
    out[step] <- m[step]
  }
  out
}
site$survivor_id <- survivor(site$site_id)
reg <- site |>
  transmute(fulcrum_record_id, site_id, property_id, site_name, status = site_status_audit, active,
            merged_into_site_id, survivor_id, outside_tcz_works, x, y)
by_fid <- function(ids) reg[match(ids, reg$fulcrum_record_id), ]

######## 1. sites: register vs the export TCZ-sims reads ########
sites.cmp <- full_join(ex, reg, by = "fulcrum_record_id") |>
  mutate(change = case_when(
    is.na(site_id)                 ~ "in export, not in register",
    is.na(export_name) & active    ~ "new in register",
    is.na(export_name)             ~ "new in register, merged",
    !active                        ~ "merged in register",
    !is.na(outside_tcz_works)      ~ "outside the TCZ works",
    TRUE                           ~ "in both"),
    status_changed = !is.na(export_status) & !is.na(status) & export_status != status,
    moved_m = round(sqrt((ex_x - x)^2 + (ex_y - y)^2)))
write.csv(sites.cmp |> select(-ex_x, -ex_y, -x, -y), file.path(out.dir, "sites.csv"), row.names = FALSE)

######## 2. costs: does every cost row reach an active site? ########
cost.cmp <- costs |>
  mutate(site_id = by_fid(fulcrum_record_id)$site_id,
         site_name = by_fid(fulcrum_record_id)$site_name,
         active = by_fid(fulcrum_record_id)$active,
         survivor_id = by_fid(fulcrum_record_id)$survivor_id,
         outside_tcz_works = by_fid(fulcrum_record_id)$outside_tcz_works,
         check = case_when(
           is.na(site_id)              ~ "no register site",
           !active                     ~ "site merged: cost moves to survivor",
           !is.na(outside_tcz_works)   ~ "site outside the TCZ works",
           TRUE                        ~ "ok"))
write.csv(cost.cmp, file.path(out.dir, "costs.csv"), row.names = FALSE)

# register sites with works (status other than "Nothing", or any planned work) but no cost reaching them
cost.survivors <- unique(na.omit(cost.cmp$survivor_id))
uncosted <- reg |>
  filter(active, is.na(outside_tcz_works)) |>
  mutate(n_planned = as.integer(table(factor(pw$site_id, levels = site_id))),
         works = status != "Nothing" | n_planned > 0) |>
  filter(works, !site_id %in% cost.survivors) |>
  select(site_id, property_id, site_name, status, n_planned)
write.csv(uncosted, file.path(out.dir, "works-without-cost.csv"), row.names = FALSE)

######## 3. fences: lengths sheet and enclosures ########
fence.cmp <- fences |>
  mutate(site_id = by_fid(fulcrum_record_id)$site_id, site_name = by_fid(fulcrum_record_id)$site_name,
         active = by_fid(fulcrum_record_id)$active, survivor_id = by_fid(fulcrum_record_id)$survivor_id,
         check = case_when(is.na(fulcrum_record_id) ~ "no Site.ID on the sheet",
                           is.na(site_id)           ~ "no register site",
                           !active                  ~ "site merged: moves to survivor",
                           TRUE                     ~ "ok"))
encl.cmp <- fence.enclosures |>
  rename(fulcrum_record_id = X_record_id, code_name = name) |>
  mutate(site_id = by_fid(fulcrum_record_id)$site_id, site_name = by_fid(fulcrum_record_id)$site_name,
         active = by_fid(fulcrum_record_id)$active, survivor_id = by_fid(fulcrum_record_id)$survivor_id,
         check = case_when(is.na(site_id) ~ "no register site",
                           !active        ~ "site merged: moves to survivor",
                           TRUE           ~ "ok"))
write.csv(fence.cmp, file.path(out.dir, "fence-lengths.csv"), row.names = FALSE)
write.csv(encl.cmp, file.path(out.dir, "fence-enclosures.csv"), row.names = FALSE)

######## 4. active sites within 100 m (build_tcz_units() makes each group one unit) ########
act <- reg |> filter(active, is.na(outside_tcz_works))
d <- as.matrix(dist(act[, c("x", "y")]))
grp <- cutree(hclust(as.dist(d), method = "single"), h = MERGE_DIST)
near <- act |> mutate(group = grp, row = row_number()) |> group_by(group) |> filter(n() > 1) |>
  summarise(sites = paste(site_id, collapse = "; "), names = paste(site_name, collapse = "; "),
            n = n(), span_m = round(max(d[row, row])), .groups = "drop") |>
  select(-group)
write.csv(near, file.path(out.dir, "within-100m.csv"), row.names = FALSE)

######## summary ########
money <- function(x) paste0("$", format(round(sum(x, na.rm = TRUE)), big.mark = ","))
cat(sprintf("Register: %s\n  %d sites, %d active (%d outside the TCZ works) | export %s: %d sites\n",
            reg.dir, nrow(reg), sum(reg$active), sum(reg$active & !is.na(reg$outside_tcz_works)),
            substr(data.dump.id, 1, 8), nrow(ex)))
cat("\n1. Sites\n"); print(table(sites.cmp$change))
cat(sprintf("   status changed on %d sites; %d moved more than %d m\n",
            sum(sites.cmp$status_changed, na.rm = TRUE), sum(sites.cmp$moved_m > MERGE_DIST, na.rm = TRUE), MERGE_DIST))
cat(sprintf("\n2. Costs: %d rows, %s\n", nrow(cost.cmp), money(cost.cmp$cost)))
for (k in unique(cost.cmp$check))
  cat(sprintf("   %-38s %3d rows  %s\n", k, sum(cost.cmp$check == k), money(cost.cmp$cost[cost.cmp$check == k])))
cat(sprintf("   active sites with works but no cost: %d\n", nrow(uncosted)))
cat("\n3. Fences\n"); print(table(fence = fence.cmp$check)); print(table(enclosure = encl.cmp$check))
cat(sprintf("\n4. Groups of active sites within %d m: %d (%d sites)\n", MERGE_DIST, nrow(near), sum(near$n)))
cat("\nDetails in", out.dir, "\n")

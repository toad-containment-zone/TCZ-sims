# Script to load all background data required for TCZ sims

######## load functions and libraries ########
source("src/pprocess_functions.R") # functions for point process model
source("src/tcz-sims/get-invasion-front.R") # function for bringing in current invasion front
source("src/tcz-sims/build-tcz-units.R") # audit records -> intervention units for tcz-sims.R

######## load posteriors ########
load_posteriors() # the shared calibration, POSTERIORS_FILE in pprocess_functions.R

######## define the data directories ########
data.dir <- file.path(Sys.getenv("DATA_PATH"), "Toads/TCZ/infrastructure")
spatial.dir <- file.path(Sys.getenv("DATA_PATH"), "GIS - General", "GIS_layers_read_only/")

######## Load point data ########
# TCZ sites: the 18 Dec 2026 site workbook, one row per 2026 audit record (Fulcrum Water Point Audit
# of 11 Dec plus the cultural audit, with the review's corrections and merges). Interim: TCZ-sims
# reads the warehouse research export once it exists (project lead, 2026-12-18).
opt.dir <- file.path(data.dir, "optimisation-data")
sites.file <- file.path(opt.dir, "TCZ sites - all sites for the optimisation (18 Dec).xlsx")
tcz.register <- readxl::read_xlsx(sites.file, sheet = "Sites") |>
  transmute(site_code = Site, X_record_id = `Fulcrum record ID`, name_of_site = `Local name`,
            lat = Latitude, lon = Longitude,
            current = `Record is current` == "TRUE", merged_into = `Merged into`,
            X_status = `Audit site status`,
            role = case_when(Active == "TRUE" ~ "Active", Maintenance == "TRUE" ~ "Maintenance",
                             Monitoring == "TRUE" ~ "Monitoring", Inactive == "TRUE" ~ "Inactive"),
            cultural = `Cultural audit colour`, fence = Fence, fence.place = `Place in the fence`)
# roles the lead has changed since the workbook (2026-12-18): APS-114 (Telstra regen) is
# Monitoring, so controlled at no cost
role.overrides <- c("APS-114" = "Monitoring")
stopifnot(all(names(role.overrides) %in% tcz.register$site_code[tcz.register$current]))
tcz.register$role[match(names(role.overrides), tcz.register$site_code)] <- unname(role.overrides)
stopifnot(!anyDuplicated(tcz.register$X_record_id), !anyDuplicated(tcz.register$site_code),
          !anyNA(tcz.register$role[tcz.register$current]),
          all(tcz.register$merged_into[!tcz.register$current] %in% tcz.register$site_code[tcz.register$current]))
# The model's TCZ sites (project lead, 2026-12-18): current records only (merged records' costs move
# to the site they went into, below); Inactive sites (no water, or not managed) are dropped entirely;
# Red cultural-audit sites stay as open, uncontrolled water (tcz.open), not intervention units.
tcz.sites <- tcz.register |>
  filter(current, role != "Inactive") |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  mutate(origin_des = "Manmade", inside_tcz = TRUE,
         uncontrolled = grepl("red", cultural, ignore.case = TRUE))
message(sprintf("TCZ sites: %d current of %d records; %d Inactive dropped; %d open (Red), %d to units",
                sum(tcz.register$current), nrow(tcz.register),
                sum(tcz.register$current & tcz.register$role == "Inactive"),
                sum(tcz.sites$uncontrolled), sum(!tcz.sites$uncontrolled)))

# load costing data (16 Dec 2026 activity-steps workbook, 4 crews). Site costs are on its
# "Cost-sheet" tab (values, with the sites the review added: Shamrock Stn Pivots and others); the
# project totals are on "Analysis".
cost.file <- file.path(opt.dir, "Activity Steps Toad project - 4 crew - 16Dec26.xlsx")
cost.sheet <- readxl::read_xlsx(path = cost.file, sheet = "Analysis", .name_repair = "unique_quiet")
## Project totals, for reporting. Cost/Site spreads only the direct infrastructure cost across
## sites, so site costs sum to the direct construction cost, not the total project cost.
cost.totals <- c(total.project = as.numeric(cost.sheet$`Total Project Cost`[1]),
                 direct.construction = as.numeric(cost.sheet$`Direct Construction Cost`[1]))
## Site-level costs, keyed on ParentID: a Fulcrum record ID, or a register site code (FDS-044).
## A cost on a merged record moves to the site it was merged into.
tcz.costs <- readxl::read_xlsx(path = cost.file, sheet = "Cost-sheet") |>
  filter(!is.na(ParentID)) |>
  select(1:6)
names(tcz.costs) <- tolower(make.names(names(tcz.costs)))
stopifnot(!anyDuplicated(tcz.costs$parentid), !anyNA(tcz.costs$cost.site))
reg.row <- match(tcz.costs$parentid, tcz.register$X_record_id)
reg.row[is.na(reg.row)] <- match(tcz.costs$parentid[is.na(reg.row)], tcz.register$site_code)
if (anyNA(reg.row)) warning("Cost rows matching no register record, left out: ",
                            paste(tcz.costs$site[is.na(reg.row)], collapse = ", "))
tcz.costs <- tcz.costs |>
  mutate(site_code = ifelse(tcz.register$current[reg.row], tcz.register$site_code[reg.row],
                            tcz.register$merged_into[reg.row])) |>
  filter(!is.na(site_code)) |>
  group_by(site_code) |>
  summarise(cost.site = sum(cost.site), cost.rows = n(), .groups = "drop") |>
  mutate(parentid = tcz.register$X_record_id[match(site_code, tcz.register$site_code)])
dropped.costs <- tcz.costs |> filter(!parentid %in% tcz.sites$X_record_id[!tcz.sites$uncontrolled])
if (nrow(dropped.costs) > 0) message("Costs on Inactive or Red sites, left out: ", paste(dropped.costs$site_code, collapse = ", "))

## Fence lengths for long fencing areas
fence.lengths <- readxl::read_xlsx(path = file.path(data.dir, "optimisation-data/Draft QRA data - Fencing unit rates.xlsx"),
                               sheet = "fence-lengths")
# the site workbook's Fences tab must agree with the lengths and gates used here
fence.tab <- readxl::read_xlsx(sites.file, sheet = "Fences")
fence.check <- fence.lengths |>
  mutate(fence = tcz.register$fence[match(Site.ID, tcz.register$X_record_id)]) |>
  left_join(fence.tab, by = join_by(fence == Fence))
if (anyNA(fence.check$fence) || any(fence.check$distance != fence.check$`Length (m)` | fence.check$n.gates != fence.check$Gates, na.rm = TRUE) ||
    anyNA(fence.check$`Length (m)`) || !setequal(fence.check$fence, fence.tab$Fence))
  stop("fence-lengths sheet and the site workbook's Fences tab disagree")
# fences with no Site.ID have no location or cost, so they're left out until they have one, and a
# Site.ID that isn't a TCZ site joins to nothing, so that fence is left out too, with a warning
if (any(is.na(fence.lengths$Site.ID)))
  message("Skipping fence(s) with no Site.ID: ", paste(fence.lengths$Fence[is.na(fence.lengths$Site.ID)], collapse = ", "))
fence.lengths <- fence.lengths |> filter(!is.na(Site.ID))
# a Site.ID that isn't in the audit export would join to nothing below and drop out silently
fence.missing <- fence.lengths |> filter(!Site.ID %in% tcz.sites$X_record_id)
if (nrow(fence.missing) > 0)
  warning("Fence(s) whose Site.ID isn't in the audit export, left out of the model: ",
          paste(fence.missing$Fence, collapse = ", "))
# eradication: a fence's erad.units (crews of two + quad bike needed to cover it in a night) times the
# total cost per erad-unit per response (the sheet's day rate x n-days, from its
# Eradication-days-calculations sheet)
erad.sheet <- readxl::read_xlsx(path = file.path(data.dir, "optimisation-data/Draft QRA data - Fencing unit rates.xlsx"),
                                sheet = "eradication-costs-per-erad-unit")
erad.cost.per.unit <- erad.sheet$`cost-per erad-unit`[erad.sheet$Item %in% "Total-cost-per-erad-unit"]
stopifnot(length(erad.cost.per.unit) == 1, erad.cost.per.unit > 0, !anyNA(fence.lengths$erad.units))
# eradication failure, from the same sheet's N_0, nightly detection probability and n-days: each of
# N_0 toads escapes every night with probability 1 - p, and a response fails when 2 or more toads are
# left, since a single toad can't breed (project lead, 2026-12-08). At N_0 = 660 and p = 0.45, 15 nights
# gives a 99% chance of eradication (ms/Eradication-cost-methods-results.Rmd), so a response fails
# about 0.3% of the time (15 nights since 2026-12-15; 10.86 nights and 26% before).
erad.days <- readxl::read_xlsx(path = file.path(data.dir, "optimisation-data/Draft QRA data - Fencing unit rates.xlsx"),
                               sheet = "Eradication-days-calculations", col_names = FALSE, .name_repair = "unique_quiet")
erad.param <- setNames(suppressWarnings(as.numeric(erad.days[[2]])), erad.days[[1]])
erad.fail.prob <- 1 - pbinom(1, size = round(erad.param[["N_0"]]),
                             prob = (1 - erad.param[["detection-probability"]])^erad.param[["n-days"]])
stopifnot(is.finite(erad.fail.prob), erad.fail.prob > 0, erad.fail.prob < 1)
# maintenance: the fencing workbook's "maintenance" sheet, one row per control type (tank, fence):
# annual maintenance as a % of installation cost, and asset life in years (project lead, 2026-12-08;
# see add_maintenance() in build-tcz-units.R). Until the sheet exists maintenance is costed at $0,
# and tcz-optimise.R refuses a full run.
fence.wb <- file.path(data.dir, "optimisation-data/Draft QRA data - Fencing unit rates.xlsx")
maint.rates <- if ("maintenance" %in% readxl::excel_sheets(fence.wb)) {
  readxl::read_xlsx(fence.wb, sheet = "maintenance") |>
    transmute(control.type = tolower(trimws(`control.type`)),
              annual.pct = as.numeric(`annual-maintenance-pct`),
              life.years = as.numeric(`life-years`))
} else {
  warning("No 'maintenance' sheet in the fencing workbook: maintenance is costed at $0")
  NULL
}
# sensitivity cases (sensitivity-cases.R): scale the annual % and shift the asset lives
if (exists("sens") && !is.null(maint.rates)) {
  maint.rates <- maint.rates |>
    mutate(annual.pct = annual.pct * sens("maint.mult"), life.years = life.years + sens("life.shift"))
  if (any(maint.rates$life.years <= 0)) stop("sensitivity case gives an asset life of 0 or less")
}
message(sprintf("Eradication: %.2f nights per response, $%s per erad-unit, P(failure) = %.3f",
                erad.param[["n-days"]], format(round(erad.cost.per.unit), big.mark = ","), erad.fail.prob))

# load background points (from Southwell et al)
old.lagrange.points <- st_read(file.path(spatial.dir, "Edited-layers/merged-points_rainfall_LaGrange.shp")) |> 
  select(fcsubtype_, full_name, perennia_1, origin_des, watercou_1, area_m, st_perimet) |> 
  st_transform(4326) # switch to WGS84 to match other data sources

## Note the manmade points in the TCZ here ^ have been replaced by the TCZ sites in tcz.sites
# these old.lagrange.points also do a bad job of identifying natural waterpoints in TCZ.  Need to replace with something else
# Living waters points make the most sense
# (Fulcrum export, Nov 2026: ground-truthing status and the drying survey's group_assessment)
living.waters <- st_read(file.path(Sys.getenv("DATA_PATH"), "Toads/TCZ/living-waters/living_waters_points.geojson")) |>
  select(lw_record_id = X_record_id, lw_status = X_status, group_assessment) |> # drop free-text and people fields
  mutate(origin_des = "Natural") |>
  st_transform(4326) # switch to WGS84 to match other data sources


# read in additional points from aerial imagery ()
d_extra <- st_read(file.path(spatial.dir, "additional-waterpoints/additional-waterpoints.kml")) |> 
  mutate(
    origin_des = case_when(
      # "point" in name → Manmade (catches watering point, waterpoint, etc.)
      str_detect(Name, regex("point", ignore_case = TRUE)) ~ "Manmade",
      # Natural water features
      str_detect(Name, regex("lagoon|lgoon|lake|geegully|creek|seep|spring|soak|salt", ignore_case = TRUE)) ~ "Natural",
      # Remaining manmade infrastructure
      str_detect(Name, regex("water|dam|tank|trough|irrigat|borrow|pond|ditch|resort|homestead|campsite|station|park", ignore_case = TRUE)) ~ "Manmade",
      TRUE ~ NA_character_
    )
  )
  # add additional records onto old.lagrange.points
old.lagrange.points <- bind_rows(old.lagrange.points, d_extra)


######## Load rasters ########
# load rainfall data (Number of days where at least 1mm of rain falls)
rainfall.raster <- terra::rast(file.path(spatial.dir, "annual-rainfall/rdann-1.asc"))

######## Load polygons ########
# load TCZ poly
tcz.boundary <- st_read(file.path(spatial.dir, "TCZ_boundary/Toad_Containment_Zone_Boundary_July 26.shp"))
# load wa coastline poly
wa.coast <- st_read(file.path(spatial.dir, "coast-poly_wa.shp")) |> 
  st_transform(crs = 4326) |>
  st_make_valid() |>
  st_intersection(old.lagrange.points |> st_transform(4326) |> st_bbox() |> st_as_sfc())
# load pastoral boundaries
pastoral.boundaries <- st_read(file.path(spatial.dir, "Pastoral_Stations_DPLH_083.gdb")) |> 
  st_transform(crs = 4326) |>
  st_make_valid() |>
  st_intersection(old.lagrange.points |> st_transform(4326) |> st_bbox() |> st_as_sfc())

# write out trimmed pastoral boundaries for use elsewhere
st_write(pastoral.boundaries, "out/pastoral-boundaries.shp", append = FALSE)

####### Merge and filter datasets #######
# 1. Flag which lagrange points fall inside the TCZ boundary
inside_tcz <- st_within(old.lagrange.points, tcz.boundary, sparse = FALSE)[, 1]
old.lagrange.points <- old.lagrange.points |>
  mutate(inside_tcz = inside_tcz)

# 2. Remove Manmade points that are inside the TCZ
lagrange.filtered <- old.lagrange.points |>
  filter(!inside_tcz) # remove all these points, natural and manmade

# 3. Intervention units for tcz-sims.R: fenced units, the Cardingy merge and single sites, with
#    summed costs and roles (see build-tcz-units.R). Red sites stay open water (control "none").
tcz.units <- build_tcz_units(tcz.sites |> filter(!uncontrolled), tcz.costs, fence.lengths) |>
  add_maintenance(maint.rates) |>
  mutate(origin_des = "Manmade", inside_tcz = TRUE)
tcz.open <- tcz.sites |> filter(uncontrolled) |> mutate(control.type = "none") |>
  select(site_code, name_of_site, origin_des, inside_tcz, control.type)
write.csv(st_drop_geometry(tcz.units), "out/tcz-units.csv", row.names = FALSE)
tcz.units <- tcz.units |> select(-X, -Y) |> st_transform(4326) # X/Y are re-added below

# 4. Rainfall, colonisation status and Albers coordinates for a merged point set
finish_points <- function(pts) {
  pts$inside_tcz <- st_within(pts, tcz.boundary, sparse = FALSE)[, 1]
  rainfall.vals <- terra::extract(rainfall.raster, terra::vect(pts))
  pts <- pts |> mutate(rainfall = rainfall.vals[[2]])
  colnsd <- score_colonised_multi_year(pts)
  pts <- colnsd$scored.points # includes colonised (0/1) and colonisation_year
  albers <- pts |> st_transform(crs = 3577) |> st_coordinates()
  list(points = bind_cols(pts, albers), fronts = colnsd$fronts, fp = colnsd$fp)
}

# all.points: every TCZ site with water as its own point (forecast.R, the do-nothing scenario);
# Inactive sites are left out (2026-12-18)
fin <- finish_points(bind_rows(lagrange.filtered, tcz.sites, living.waters))
all.points <- fin$points
inv.front <- fin$fronts # one front line per modelled year
fp <- fin$fp
# tcz.points: TCZ audit records replaced by intervention units (tcz-sims.R)
tcz.points <- finish_points(bind_rows(lagrange.filtered, tcz.units, tcz.open, living.waters))$points
rm(fin)

####### Plot it #######
bbox <- st_bbox(all.points)

time.to.tcz.fig <-ggplot() +
  geom_sf(data = wa.coast, fill = NA, color = "grey30") +
  geom_sf(data = tcz.boundary, fill = NA, color = "red") +
  geom_sf(data = inv.front, aes(group = factor(year)), color = "red", lty = 2) +
  geom_sf(data = all.points, aes(color = factor(colonised))) +
  scale_color_manual(name = NULL, values = c("0" = "#132B43", "1" = "#56B1F7"),
                     labels = c("0" = "Not yet colonised", "1" = "Colonised at the start")) +
  geom_sf(data = fp, color = "red") +
  coord_sf(xlim = c(bbox["xmin"], bbox["xmax"]),
           ylim = c(bbox["ymin"], bbox["ymax"])) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom")
ggsave(filename = "out/time-to-tcz.png", plot = time.to.tcz.fig, width = 6, height = 6.5, dpi = 300)

bbox <- st_bbox(tcz.boundary)
tcz.waterpoints.fig <- ggplot() +
  geom_sf(data = wa.coast, fill = NA, color = "grey30") +
  geom_sf(data = tcz.boundary, fill = NA, color = "red") +
  geom_sf(data = all.points, aes(color = origin_des)) +
  coord_sf(xlim = c(bbox["xmin"], bbox["xmax"]),
           ylim = c(bbox["ymin"], bbox["ymax"]))
ggsave(filename = "out/tcz-waterpoints.pdf", plot = tcz.waterpoints.fig)

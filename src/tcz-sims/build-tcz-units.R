# build-tcz-units.R
#
# Turns the TCZ site register into "intervention units": one simulated waterpoint per unit,
# carrying the unit's cost and control. The greedy optimiser removes interventions one unit at a
# time, so every intervention has to be its own point with the right cost.
#
# Input: the 18 Dec 2026 site workbook ("TCZ sites - all sites for the optimisation (18 Dec).xlsx",
# read in load-data.R), current sites only, Inactive sites already dropped. Decisions (project lead,
# 2026-12-18):
#   1. The register's sites are final: there is no distance merge. The only merges are the ones in
#      `merge.groups` (Cardingy, which the register leaves for the station to confirm).
#   2. A fence and every site inside it are one fenced unit (the workbook's Fence / "Place in the
#      fence" columns), placed at the centroid of the sites inside it, or at the fence's own record
#      when nothing is inside. Toads that get through the fence reach everything inside it.
#   3. Control: fence units are fences; every other unit is a toad-proof tank. Dams are tanks too.
#      Plumbing sites (pipeline valves, PRVs, breathers, mainlines: `plumbing.sites`) are costed as
#      their own type ("plumbing", cost.type) but fail like tanks, so the engine sees a tank.
#   4. Roles: Active and Maintenance units carry costs and are candidates for removal. Monitoring
#      units are controlled (they fail like a tank) at no cost and are never removed; any cost on a
#      Monitoring site is dropped.
#   5. Unit cost = the members' summed Cost/Site (direct infrastructure cost), x 2 for members whose
#      cultural audit colour is Pause (Yellow). Red sites are not units at all: load-data.R keeps
#      them as open, uncontrolled water. Other colours change nothing.
#
# Inputs:  tcz.sites (sf: X_record_id, site_code, name_of_site, X_status, role, cultural, fence,
#          fence.place), costs (parentid = Fulcrum record ID of a current site, cost.site),
#          fence.lengths (Site.ID/Fence/distance/n.gates/erad.units)
# Output:  sf POINT (Albers, EPSG:3577) with one row per unit.

library(sf)
library(dplyr)

# Sites merged into one unit although the register keeps them apart (project lead, 2026-12-18).
merge.groups <- tribble(
  ~group,     ~site_code,
  "Cardingy", "APS-001", # Cardingy bore
  "Cardingy", "APS-002", # Cardingy Concrete
  "Cardingy", "APS-015"  # Cardingy poly
)

# Maintenance sites that are pipeline plumbing, not a tank (project lead, 2026-12-18): costed at a
# fixed installation value with the "plumbing" row of the maintenance sheet, failing like a tank.
# SHEL-007 (a valve) is inside the Shelamar fence, so it is part of that fence's unit, not here.
plumbing.sites <- c("APS-023", "APS-028", "APS-029", "APS-030", "APS-033", "APS-051", "APS-132",
                    "FDS-043", "SHAMS-003", "SHAMS-011", "SHAMS-012", "SHAMS-013", "SHAMS-014",
                    "SHAMS-015", "SHAMS-016", "SHAMS-017", "SHAMS-018", "SHAMS-029", "SHAMS-047")
PLUMBING_INSTALL <- 1000 # $ installation value of a plumbing site (project lead, 2026-12-18)
YELLOW_MULT <- 2         # installation-cost multiplier for Pause (Yellow) sites; flows into maintenance

build_tcz_units <- function(tcz.sites, costs, fence.lengths, groups = merge.groups,
                            plumbing = plumbing.sites) {
  sites <- tcz.sites |>
    st_transform(3577) |>
    select(X_record_id, site_code, name_of_site, X_status, role, cultural, fence, fence.place) |>
    mutate(cost = coalesce(costs$cost.site[match(X_record_id, costs$parentid)], 0),
           mult = if_else(cultural %in% "Pause (Yellow)", YELLOW_MULT, 1),
           plumbing = site_code %in% plumbing)

  # -- checks on the inputs --
  stopifnot(!anyDuplicated(sites$X_record_id), !anyDuplicated(sites$site_code), !anyDuplicated(costs$parentid),
            all(sites$role %in% c("Active", "Maintenance", "Monitoring")))
  if (!all(groups$site_code %in% sites$site_code))
    stop("merge.groups sites not among the current sites: ", paste(setdiff(groups$site_code, sites$site_code), collapse = ", "))
  bad.plumb <- setdiff(plumbing, sites$site_code[sites$role == "Maintenance"])
  if (length(bad.plumb)) stop("plumbing.sites that aren't current Maintenance sites: ", paste(bad.plumb, collapse = ", "))
  if (any(sites$role == "Monitoring" & sites$cost > 0)) {
    message("Costs dropped from Monitoring sites (controlled at no cost): ",
            paste(sites$site_code[sites$role == "Monitoring" & sites$cost > 0], collapse = ", "))
    sites$cost[sites$role == "Monitoring"] <- 0
  }

  # -- 1. unit membership: fences, then merge groups, else the site itself --
  sites$unit_key <- case_when(!is.na(sites$fence) ~ paste0("fence:", sites$fence),
                              sites$site_code %in% groups$site_code ~
                                paste0("group:", groups$group[match(sites$site_code, groups$site_code)]),
                              TRUE ~ paste0("site:", sites$site_code))
  if (any(grepl("^fence:", sites$unit_key) & sites$site_code %in% groups$site_code))
    stop("a merge-group site is also in a fence")
  # a fenced unit sits among the sites inside it; a fence with nothing inside sits at its own record
  sites <- sites |> group_by(unit_key) |>
    mutate(locates = if (any(fence.place %in% "inside the fence")) fence.place %in% "inside the fence" else TRUE) |>
    ungroup()

  # -- 2. fence geometry: one fence-lengths row per fence unit, none elsewhere --
  fence.row <- match(sites$X_record_id, fence.lengths$Site.ID)
  if (any(!is.na(fence.row) & is.na(sites$fence)))
    stop("fence-lengths rows on sites with no fence: ", paste(sites$site_code[!is.na(fence.row) & is.na(sites$fence)], collapse = ", "))
  sites$fence.distance <- fence.lengths$distance[fence.row]
  sites$fence.gates <- fence.lengths$n.gates[fence.row]
  sites$fence.erad.units <- fence.lengths$erad.units[fence.row]

  # -- 3. one row per unit --
  xy <- st_coordinates(sites)
  sites$x <- xy[, 1]; sites$y <- xy[, 2]
  units <- sites |>
    st_drop_geometry() |>
    group_by(unit_key) |>
    summarise(
      record_ids = paste(X_record_id, collapse = ";"),
      sites = paste(site_code, collapse = "; "),
      names = paste(name_of_site, collapse = "; "),
      n_records = n(),
      n_fence_rows = sum(!is.na(fence.distance)),
      role = if (all(role == "Monitoring")) "Monitoring" else if (any(role == "Active")) "Active" else "Maintenance",
      base.cost = sum(cost), # before the cultural multiplier (computed first: summarise() is sequential)
      cost = sum(cost * mult),
      mult = max(mult),
      control.type = if (any(!is.na(fence))) "fence" else "tank",
      cost.type = if (any(!is.na(fence))) "fence" else if (all(plumbing)) "plumbing" else if (!any(plumbing)) "tank" else NA_character_,
      distance = sum(fence.distance, na.rm = TRUE),
      n.gates = sum(fence.gates, na.rm = TRUE),
      erad.units = sum(fence.erad.units, na.rm = TRUE),
      n_uncosted_works = sum(X_status != "Nothing" & cost == 0 & role != "Monitoring" & !fence.place %in% "inside the fence"),
      X = mean(x[locates]),
      Y = mean(y[locates]),
      .groups = "drop"
    ) |>
    mutate(across(c(distance, n.gates, erad.units), ~ if_else(control.type == "fence", .x, NA_real_))) |>
    arrange(desc(cost), unit_key) |>
    mutate(unit_id = sprintf("U%03d", row_number())) |>
    relocate(unit_id)

  # -- checks on the output --
  if (anyNA(units$cost.type)) stop("a unit mixes plumbing and tank sites: ", paste(units$sites[is.na(units$cost.type)], collapse = " | "))
  bad.f <- units |> filter(control.type == "fence", n_fence_rows != 1)
  if (nrow(bad.f)) stop("fence units without exactly one fence-lengths row: ", paste(bad.f$unit_key, collapse = ", "))
  member.ids <- unlist(strsplit(units$record_ids, ";"))
  stopifnot(setequal(member.ids, sites$X_record_id), !anyDuplicated(member.ids))
  stopifnot(isTRUE(all.equal(sum(units$base.cost), sum(sites$cost))))

  # -- report --
  orphan.costs <- costs |> filter(!parentid %in% sites$X_record_id)
  cat(sprintf("TCZ units: %d from %d sites (%d into fenced units, %d into merge groups)\n",
              nrow(units), nrow(sites),
              sum(units$n_records[grepl("^fence:", units$unit_key)] - 1),
              sum(units$n_records[grepl("^group:", units$unit_key)] - 1)))
  cat("  by role and cost type:\n"); print(table(units$role, units$cost.type))
  cat(sprintf("  installation cost $%s (%d units x %g for Pause (Yellow) sites)\n",
              format(round(sum(units$cost)), big.mark = ","), sum(units$mult > 1), YELLOW_MULT))
  ud <- as.matrix(dist(units[, c("X", "Y")])); diag(ud) <- Inf
  if (any(ud < 100)) message("  ", sum(ud < 100) / 2, " pair(s) of units are closer than 100 m (kept apart: the register's sites are final)")
  uncosted <- units |> filter(n_uncosted_works > 0, cost == 0)
  if (nrow(uncosted) > 0) {
    cat("  Units with works but no cost (valued at the median of their type for maintenance):\n")
    print(as.data.frame(uncosted |> select(unit_id, sites, names, role)), row.names = FALSE)
  }
  if (nrow(orphan.costs) > 0) {
    cat("  Cost rows matching no current TCZ site (excluded):\n")
    print(as.data.frame(orphan.costs), row.names = FALSE)
  }

  units |>
    select(-unit_key, -n_fence_rows) |>
    st_as_sf(coords = c("X", "Y"), crs = 3577, remove = FALSE)
}

# 50-year maintenance cost of each unit (project lead, 2026-12-08, revised 2026-12-18). Undiscounted,
# like the eradication costs:
#   - each year costs a percentage of the unit's installation value, by cost type (tank, fence,
#     plumbing: the fencing workbook's "maintenance" sheet);
#   - the unit is replaced at its installation value at the end of each asset life that falls inside
#     the horizon (life 25 in 50 years -> 1 replacement, at year 25; life 20 -> 2);
#   - installation value: the unit's cost when it has one; plumbing units a fixed PLUMBING_INSTALL;
#     other units with no cost (no works now, but they will need maintenance and replacement) the
#     median cost of costed units of the same type, before the cultural multiplier; Monitoring units
#     $0. The Pause (Yellow) multiplier applies to the installation value, so it doubles the
#     maintenance too.
# `rates`: one row per cost type with annual.pct (% of installation value a year) and life.years,
# from load-data.R. NULL = no rates yet: maintenance is $0.
# Adds value.source, install.value, maint.cost, rank.cost (installation + maintenance; the
# optimiser's ranking cost, which tcz-optimise.R extends with expected eradication) and candidate
# (rank.cost > 0, so Monitoring units are never removed).
add_maintenance <- function(units, rates, years = 50) {
  costed <- units$cost > 0
  typical <- tapply(units$base.cost[costed], units$cost.type[costed], median)
  units$value.source <- case_when(units$role == "Monitoring" ~ "monitoring",
                                  costed ~ "costed",
                                  units$cost.type == "plumbing" ~ "plumbing",
                                  TRUE ~ "typical")
  units$install.value <- case_when(units$value.source == "monitoring" ~ 0,
                                   units$value.source == "costed" ~ units$cost,
                                   units$value.source == "plumbing" ~ PLUMBING_INSTALL * units$mult,
                                   TRUE ~ unname(typical[units$cost.type]) * units$mult)
  if (is.null(rates)) {
    units$maint.cost <- 0
  } else {
    r <- rates[match(units$cost.type, rates$control.type), ]
    if (anyNA(r$annual.pct) || anyNA(r$life.years))
      stop("maintenance sheet has no rate for cost type(s): ",
           paste(unique(units$cost.type[is.na(r$annual.pct) | is.na(r$life.years)]), collapse = ", "))
    stopifnot(all(r$annual.pct >= 0), all(r$life.years > 0), !anyNA(units$install.value))
    n.replace <- pmax(ceiling(years / r$life.years) - 1, 0)
    units$maint.cost <- units$install.value * (r$annual.pct / 100 * years + n.replace)
  }
  units$rank.cost <- units$cost + units$maint.cost
  units$candidate <- units$rank.cost > 0
  cat(sprintf("  Maintenance over %d years: $%s (%d units at a typical value, %d plumbing), %d candidates of %d\n",
              years, format(round(sum(units$maint.cost)), big.mark = ","),
              sum(units$value.source == "typical"), sum(units$value.source == "plumbing"),
              sum(units$candidate), nrow(units)))
  units
}

# ms-figures.R
#
# Figures for the TCZ optimisation paper (ms/tcz-optimisation.qmd) and its supplement (Phase 5,
# 2026-12-20). Reads the Phase 4 outputs in out/optimisation/ and the forecast in out/forecast.RData,
# and writes PDF + PNG to out/ms/. Each figure is skipped (with a message) if its inputs are missing.
#
# The map data come from one tcz-setup.R session, cached in out/ms/fig-data.rds; delete that file
# to rebuild it after the inputs change.
#
# Colours: the dataviz reference palette's first three categorical slots (blue, orange, aqua), the
# only three it validates all-pairs for maps and scatters; control type is also coded by shape, so
# identity never rests on colour alone. Background water is neutral grey.

suppressPackageStartupMessages({ library(sf); library(dplyr); library(ggplot2); library(patchwork) })

fig.dir <- "out/ms"
dir.create(fig.dir, recursive = TRUE, showWarnings = FALSE)
run.dir <- "out/optimisation"

COL <- c(fence = "#257de0", tank = "#f47230", removed = "#00b894")
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e6e6e6"; WATER <- "#9c9c9c"

theme_ms <- function(base = 9) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
          plot.title = element_text(colour = INK, face = "bold", size = base + 1),
          legend.text = element_text(colour = INK), legend.title = element_text(colour = INK),
          strip.text = element_text(colour = INK, face = "bold", hjust = 0),
          plot.tag = element_text(face = "bold"))
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig.dir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(fig.dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  cat("wrote", name, "\n")
}
have <- function(...) { f <- c(...); ok <- all(file.exists(f)); if (!ok) message("skipping: missing ", paste(f[!file.exists(f)], collapse = ", ")); ok }
money <- function(x) paste0("$", formatC(x / 1e6, format = "f", digits = 1), "M")

######## map data (one tcz-setup.R session, cached) ########
fig.data.file <- file.path(fig.dir, "fig-data.rds")
if (!file.exists(fig.data.file)) {
  CASE <- "base"; SMOKE <- FALSE
  source("src/tcz-sims/sensitivity-cases.R")
  source("src/tcz-sims/tcz-setup.R")
  alb <- st_crs(3577)
  pts <- data.frame(spread.table[, c("X", "Y", "target", "Pres", "nats")],
                    unit_id = tcz.units.sim$unit_id, drying = drying.spec$class)
  xy <- st_coordinates(st_transform(tcz.units, alb))
  units <- st_drop_geometry(tcz.units) |>
    select(unit_id, names, sites, role, control.type, cost.type, cost, n_records) |>
    mutate(X = xy[, 1], Y = xy[, 2])
  fig.data <- list(pts = pts, units = units,
                   boundary = st_transform(tcz.boundary, alb), buffer = st_transform(tcz_buffer_80, alb),
                   coast = st_transform(wa.coast, alb), pastoral = st_transform(pastoral.boundaries, alb))
  saveRDS(fig.data, fig.data.file)
}
fig.data <- readRDS(fig.data.file)

######## Figure: the design map, full vs final ########
if (have(file.path(run.dir, "design.csv"))) {
  design <- read.csv(file.path(run.dir, "design.csv"))
  u <- fig.data$units |>
    left_join(design[, c("unit_id", "rank.cost", "retained", "candidate")], by = "unit_id") |>
    mutate(type = case_when(role == "Monitoring" ~ "Monitoring (no cost)",
                            cost.type == "fence" ~ "Fence",
                            cost.type == "plumbing" ~ "Plumbing",
                            TRUE ~ "Tank and trough"))
  stopifnot(!anyNA(u$retained), nrow(u) == 240)
  lv <- c("Fence", "Tank, trough or plumbing", "Monitoring (no cost)", "Removed (open water)")
  u$type <- factor(u$type, levels = c("Fence", "Tank and trough", "Plumbing", "Monitoring (no cost)"))
  u$status <- ifelse(u$type %in% c("Tank and trough", "Plumbing"), "Tank, trough or plumbing", as.character(u$type))
  panel <- function(df, final) {
    df$shown <- if (final) ifelse(df$retained, df$status, "Removed (open water)") else df$status
    df$shown <- factor(df$shown, levels = lv)
    df$wl <- pmax(df$rank.cost, 2e4) # Monitoring units cost nothing: smallest symbol
    df
  }
  m <- rbind(cbind(panel(u, FALSE), design.name = "Full design (240 units)"),
             cbind(panel(u, TRUE), design.name = sprintf("Final design (%d units)", sum(u$retained))))
  m$design.name <- factor(m$design.name, levels = unique(m$design.name))
  bg <- fig.data$pts[is.na(fig.data$pts$unit_id), ]
  bg$what <- ifelse(bg$target == 1, "Target (breach if colonised)",
                    ifelse(bg$Pres == 1, "Colonised at start", "Open water"))
  bb <- st_bbox(fig.data$buffer)
  fill.v <- c("Fence" = COL[["fence"]], "Tank, trough or plumbing" = COL[["tank"]],
              "Monitoring (no cost)" = "white", "Removed (open water)" = COL[["removed"]])
  shape.v <- c("Fence" = 22, "Tank and trough" = 21, "Plumbing" = 24, "Monitoring (no cost)" = 21,
               "Removed (open water)" = 21)
  p <- ggplot() +
    geom_sf(data = fig.data$coast, fill = "#f7f7f5", colour = "#cfcfcf", linewidth = 0.2) +
    geom_sf(data = fig.data$buffer, fill = NA, colour = INK2, linetype = 2, linewidth = 0.3) +
    geom_sf(data = fig.data$boundary, fill = "#fdf2ec", colour = INK, linewidth = 0.4) +
    geom_point(data = bg, aes(X, Y, colour = what), size = 0.45) +
    scale_colour_manual(name = "Other waterpoints",
                        values = c("Open water" = "#b8b8b8", "Colonised at start" = "#707070",
                                   "Target (breach if colonised)" = "#1f1f1f"),
                        guide = guide_legend(order = 4, override.aes = list(size = 2))) +
    geom_point(data = m[order(-m$wl), ], aes(X, Y, size = wl, fill = shown, shape = type),
               colour = INK, stroke = 0.25, alpha = 0.9) +
    scale_fill_manual(name = "Control", values = fill.v, drop = FALSE,
                      guide = guide_legend(order = 1, override.aes = list(size = 3, shape = 21))) +
    scale_shape_manual(name = "Intervention", values = shape.v[1:4],
                       guide = guide_legend(order = 2, override.aes = list(size = 3, fill = "white"))) +
    scale_size_area(name = "Whole-life cost", max_size = 9, breaks = c(1e5, 1e6, 1e7),
                    labels = c("$0.1M", "$1M", "$10M"),
                    guide = guide_legend(order = 3, override.aes = list(shape = 21, fill = "white"))) +
    coord_sf(xlim = bb[c(1, 3)], ylim = bb[c(2, 4)], crs = st_crs(3577), datum = st_crs(4326), expand = FALSE) +
    facet_wrap(~design.name) +
    labs(x = NULL, y = NULL) +
    theme_ms() + theme(legend.position = "right", panel.background = element_rect(fill = "#eef3f7", colour = NA))
  save_fig(p, "fig-design-map", 10, 5.2)
}

######## Figure: how the optimiser works ########
if (have(file.path(run.dir, c("greedy-log.csv", "restorations.csv")))) {
  gl <- read.csv(file.path(run.dir, "greedy-log.csv"))
  rs <- read.csv(file.path(run.dir, "restorations.csv"))
  gl$decision <- factor(ifelse(gl$decision == "removed", "Removed (0 breaches in 100 runs)",
                               "Kept (a breach in 100 runs)"),
                        levels = c("Removed (0 breaches in 100 runs)", "Kept (a breach in 100 runs)"))
  pa <- ggplot(gl, aes(step, rank.cost)) +
    geom_point(aes(fill = decision, shape = decision), size = 1.8, colour = INK, stroke = 0.2) +
    scale_y_log10(labels = scales::label_dollar(scale_cut = scales::cut_short_scale())) +
    scale_fill_manual(name = NULL, values = c(COL[["removed"]], COL[["tank"]])) +
    scale_shape_manual(name = NULL, values = c(21, 24)) +
    annotate("text", x = 6, y = max(gl$rank.cost) * 0.9, label = "the two large fences, removed first", hjust = 0, size = 2.8, colour = INK2) +
    labs(x = "Candidate tested (in order of whole-life cost)", y = "Whole-life cost of candidate",
         title = "Screen: each candidate removed if 100 runs find no breach") +
    theme_ms() + theme(legend.position = "bottom")
  # confirmation trace: breaches in each block before each restoration, then the final pass
  blk <- do.call(rbind, strsplit(rs$breaches.by.block, "+", fixed = TRUE))
  conf <- data.frame(k = seq_len(nrow(rs)), b1 = as.integer(blk[, 1]), b2 = as.integer(blk[, 2]), unit = rs$unit_id)
  fin <- if (file.exists(file.path(run.dir, "optimisation.RData"))) {
    e <- new.env(); load(file.path(run.dir, "optimisation.RData"), envir = e)
    vapply(e$greedy$confirmation, function(x) sum(x$breach), integer(1))
  } else c(NA, NA)
  conf <- rbind(conf, data.frame(k = nrow(rs) + 1, b1 = fin[1], b2 = fin[2], unit = "pass"))
  cl <- tidyr::pivot_longer(conf, c(b1, b2), names_to = "block", values_to = "breaches")
  cl$block <- factor(cl$block, labels = c("Confirmation block 1", "Confirmation block 2"))
  pb <- ggplot(cl, aes(k, breaches)) +
    geom_hline(yintercept = 5, colour = INK2, linetype = 2, linewidth = 0.3) +
    annotate("text", x = 1, y = 5, label = "tolerance: 5 in 1,000", vjust = -0.6, hjust = 0, size = 2.8, colour = INK2) +
    geom_line(aes(linetype = block), colour = INK, linewidth = 0.5) +
    geom_point(aes(shape = block), fill = "white", colour = INK, size = 1.8) +
    scale_shape_manual(name = NULL, values = c(21, 24)) +
    scale_linetype_manual(name = NULL, values = c(1, 3)) +
    scale_x_continuous(breaks = conf$k, labels = c(paste0("+", conf$unit[conf$unit != "pass"]), "pass")) +
    labs(x = "Unit restored before the next confirmation", y = "Breaches in 1,000 runs",
         title = "Confirmation: restore the best-value unit until both blocks pass") +
    theme_ms() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 0))
  save_fig(pa / pb + plot_annotation(tag_levels = "a"), "fig-optimiser", 7.5, 7)
}

######## Figure: cost-benefit curve ########
cc.file <- file.path(run.dir, "cost-curve", "cost-curve.csv")
cc <- if (have(cc.file)) tryCatch(read.csv(cc.file), error = function(e) NULL) else NULL
if (!is.null(cc) && !"ce.per.million" %in% names(cc)) { message("cost curve still running: skipped"); cc <- NULL }
if (!is.null(cc)) {
  path <- cc[cc$path != "final", ]
  path <- path[order(path$units.removed), ]
  key <- rbind(transform(cc[cc$path == "greedy" & cc$step == 0, ], lab = "Full design"),
               transform(cc[cc$path == "final", ], lab = "Final design"))
  key$lab <- sprintf("%s\n%s", key$lab, money(key$cost))
  path$seg <- ifelse(path$path == "greedy", "Search path (screen removals)", "Beyond the screen (kept units)")
  path$feas <- factor(ifelse(path$p.breach <= 0.005, "Meets the 0.5% constraint", "Fails it"),
                      levels = c("Meets the 0.5% constraint", "Fails it"))
  base <- function(y, ylab) {
    ggplot(path, aes(cost / 1e6, .data[[y]])) +
      geom_path(colour = INK2, linewidth = 0.5) +
      geom_point(aes(shape = seg, fill = feas), colour = INK, size = 1.6, stroke = 0.3) +
      scale_fill_manual(name = NULL, values = c("Meets the 0.5% constraint" = INK, "Fails it" = "white"),
                        guide = guide_legend(override.aes = list(shape = 21, size = 2.5))) +
      geom_point(data = key, colour = INK, fill = COL[["fence"]], shape = 21, size = 3) +
      scale_shape_manual(name = NULL, values = c("Search path (screen removals)" = 21,
                                                 "Beyond the screen (kept units)" = 24)) +
      labs(x = "Total 50-year cost ($M)", y = ylab) + theme_ms() + theme(legend.position = "bottom")
  }
  p1 <- base("ce.per.million", "Toad point-years avoided per $M") + scale_y_log10() +
    ggrepel::geom_text_repel(data = key, aes(label = lab), size = 2.6, colour = INK, min.segment.length = 0,
                             nudge_y = 0.35, direction = "y")
  p2 <- base("py.tcz", "Toad point-years inside the TCZ") + scale_y_log10()
  p3 <- base("p.breach", "Breach probability") +
    geom_hline(yintercept = 0.005, colour = INK2, linetype = 2, linewidth = 0.3) +
    geom_errorbar(aes(ymin = p.lower95, ymax = p.upper95), width = 0, colour = INK2, linewidth = 0.3) +
    scale_y_continuous(labels = scales::percent)
  save_fig((p1 / p2 / p3) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
             theme(legend.position = "bottom", legend.box = "vertical"), "fig-cost-curve", 6.5, 8.8)
}

######## Figure: arrival-time forecast ########
if (have("out/forecast.RData")) {
  fe <- new.env(); load("out/forecast.RData", envir = fe)
  arr <- if (exists("output", fe)) fe$output else NULL # save_outputs() saves run_sims()'s list as `output`
  # first arrival in the TCZ per run: the generation at which the run stopped
  gen <- tryCatch(vapply(arr, function(x) as.numeric(x$gen), numeric(1)), error = function(e) NULL)
  if (!is.null(gen)) {
    yr <- 2026 + gen
    df <- as.data.frame(table(year = yr))
    df$p <- df$Freq / sum(df$Freq)
    p <- ggplot(df, aes(year, p)) +
      geom_col(fill = COL[["fence"]], width = 0.7) +
      geom_text(aes(label = scales::percent(p, accuracy = 1)), vjust = -0.4, size = 2.8, colour = INK) +
      scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.1))) +
      labs(x = "Year toads first reach the TCZ", y = sprintf("Share of %d runs", length(gen))) +
      theme_ms()
    save_fig(p, "fig-arrival", 5, 3.2)
    write.csv(data.frame(year = as.integer(as.character(df$year)), runs = df$Freq),
              file.path(fig.dir, "arrival.csv"), row.names = FALSE)
  } else message("forecast.RData has no per-run gen: arrival figure skipped")
}

######## Supplement: sensitivity ########
sens.file <- file.path(run.dir, "sensitivity", "summary.csv")
if (have(sens.file)) {
  s <- read.csv(sens.file)
  lab <- c(base = "Base", "p.avg-low" = "Drying p 0.10", "p.avg-high" = "Drying p 0.50",
           "tank.fail-low" = "Tank failure 0.5%", "tank.fail-high" = "Tank failure 5%",
           "fence.breach-low" = "Fence breach 2.5%", "fence.breach-high" = "Fence breach 10%",
           "maint-low" = "Maintenance halved", "maint-high" = "Maintenance doubled",
           "lives-short" = "Lives -10 years", "lives-long" = "Lives +10 years")
  s$lab <- factor(lab[s$case], levels = rev(lab))
  s$kind <- ifelse(s$case == "base", "Base", ifelse(s$units.removed == 0 & s$breaches > 5, "No feasible design",
                   ifelse(s$breaches > 5, "Over the tolerance", "Within the tolerance")))
  pa <- ggplot(s, aes(cost / 1e6, lab)) +
    geom_vline(xintercept = s$cost[s$case == "base"] / 1e6, colour = INK2, linetype = 2, linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = cost / 1e6, yend = lab), colour = GRID, linewidth = 0.6) +
    geom_point(aes(fill = kind, shape = kind), colour = INK, size = 2.4, stroke = 0.3) +
    labs(x = "Optimised design: 50-year cost ($M)", y = NULL) + theme_ms()
  pb <- ggplot(s, aes(breaches / 10, lab)) +
    geom_vline(xintercept = 0.5, colour = INK2, linetype = 2, linewidth = 0.3) +
    geom_errorbar(aes(xmin = 0, xmax = p.breach.upper95 * 100), width = 0, orientation = "y", colour = INK2, linewidth = 0.3) +
    geom_point(aes(fill = kind, shape = kind), colour = INK, size = 2.4, stroke = 0.3) +
    labs(x = "Breach probability in the evaluation (%), with 95% upper bound", y = NULL) +
    theme_ms() + theme(axis.text.y = element_blank())
  sc <- list(scale_fill_manual(name = NULL, values = c("Base" = COL[["fence"]], "Within the tolerance" = "white",
                                                       "Over the tolerance" = COL[["tank"]], "No feasible design" = INK)),
             scale_shape_manual(name = NULL, values = c("Base" = 21, "Within the tolerance" = 21, "Over the tolerance" = 24,
                                                        "No feasible design" = 23)))
  save_fig(((pa + sc) | (pb + sc)) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
             theme(legend.position = "bottom"), "figS-sensitivity", 8, 4)

  # which units each case drops
  rm <- strsplit(ifelse(is.na(s$removed), "", s$removed), ";")
  ids <- sort(unique(unlist(rm)))
  mat <- expand.grid(unit_id = ids, case = s$case, stringsAsFactors = FALSE)
  mat$removed <- mapply(function(u, c) u %in% rm[[which(s$case == c)]], mat$unit_id, mat$case)
  mat$lab <- factor(lab[mat$case], levels = rev(lab))
  ord <- names(sort(table(unlist(rm)), decreasing = TRUE))
  mat$unit_id <- factor(mat$unit_id, levels = ord)
  p <- ggplot(mat[mat$removed, ], aes(unit_id, lab)) +
    geom_tile(fill = COL[["removed"]], colour = "white", linewidth = 0.6) +
    labs(x = "Unit removed", y = NULL) + theme_ms() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6), panel.grid.major = element_blank())
  save_fig(p, "figS-removed-units", 9, 3.6)
}
cat("Figures in", fig.dir, "\n")

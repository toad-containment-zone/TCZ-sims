# tcz-cost-curve.R
#
# Cost-benefit curve for the paper (Phase 5, 2026-12-20): evaluates a nested sequence of designs
# from the full design down to every candidate removed, so cost, toad point-years avoided and breach
# risk can be plotted against cost.
#   - path "greedy": the base run's screen removals in the order the greedy made them (one design
#     per removal), i.e. the designs the search actually passed through;
#   - path "beyond": then the candidates the screen kept, removed in descending rank.cost in
#     N_BEYOND batches, down to every candidate removed (Monitoring units, which cost nothing, stay);
#   - the final optimised design (after the confirmation's restorations), for reference.
# Every design uses the evaluation's seed block (seed + 2e6) and 1,000 full-horizon runs, so the
# full and final designs reproduce out/optimisation/summary.csv exactly (common random numbers).
#
# Needs the base run's out/optimisation/optimisation.RData. Writes out/optimisation/cost-curve/,
# saving after every design so an interrupted run resumes.

CASE <- "base"
SMOKE <- FALSE
source("src/tcz-sims/sensitivity-cases.R")
source("src/tcz-sims/tcz-setup.R")
source("src/tcz-sims/optimise-functions.R")

n.runs <- if (exists("N_COST_CURVE")) N_COST_CURVE else 1000
n.beyond <- if (exists("N_BEYOND")) N_BEYOND else 10
seed <- 20261126 + 2e6
out.dir <- "out/optimisation/cost-curve"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
res.file <- file.path(out.dir, "cost-curve.csv")

base.env <- new.env()
load("out/optimisation/optimisation.RData", envir = base.env)
st <- spread.table
tcz.rows <- !is.na(tcz.units.sim$unit_id)
none <- rep(FALSE, nrow(st))
g <- base.env$greedy
# the base run's rank.cost (it includes each fence's expected eradication cost from the full design)
rank.cost <- setNames(base.env$design$rank.cost, base.env$design$unit_id)

screen.rows <- g$log$row[g$log$decision == "removed"] # removal order
kept.rows <- g$log$row[g$log$decision == "kept"]
kept.rows <- kept.rows[order(-rank.cost[tcz.units.sim$unit_id[kept.rows]])]
batches <- split(kept.rows, cut(seq_along(kept.rows), n.beyond, labels = FALSE))

designs <- list(list(path = "greedy", step = 0L, remove = none))
for (k in seq_along(screen.rows)) {
  r <- none; r[screen.rows[seq_len(k)]] <- TRUE
  designs[[length(designs) + 1]] <- list(path = "greedy", step = k, remove = r)
}
cum <- designs[[length(designs)]]$remove
for (b in seq_along(batches)) {
  cum[batches[[b]]] <- TRUE
  designs[[length(designs) + 1]] <- list(path = "beyond", step = length(screen.rows) + b, remove = cum)
}
designs[[length(designs) + 1]] <- list(path = "final", step = NA_integer_, remove = g$remove)
stopifnot(sum(designs[[length(designs) - 1]]$remove) == sum(tcz.units.sim$candidate %in% TRUE))

done <- if (file.exists(res.file)) read.csv(res.file) else NULL
t0 <- Sys.time()
for (d in seq_along(designs)) {
  if (!is.null(done) && d %in% done$design.no) next
  x <- designs[[d]]
  e <- eval_design(apply_design(st, x$remove), pairs, n.runs, stop.on.target = FALSE, seed = seed,
                   tcz.rows = tcz.rows, erad.cost.row = erad.cost.row, pairs.extreme = pairs.extreme,
                   extreme.ref = rain.years$ref$extreme, drying.spec = drying.spec)
  ci <- binom.test(sum(e$breach), nrow(e))$conf.int
  last <- if (x$path == "final") NA_character_ else if (x$step == 0) "" else
    paste(tcz.units.sim$unit_id[which(x$remove & !designs[[d - 1]]$remove)], collapse = ";")
  row <- data.frame(design.no = d, path = x$path, step = x$step,
                    units.removed = sum(x$remove), units.retained = sum(tcz.rows & !x$remove),
                    last.removed = last,
                    capital = design_capital(tcz.units.sim, x$remove),
                    maintenance = design_maintenance(tcz.units.sim, x$remove),
                    erad.cost = mean(e$erad.cost),
                    cost = design_cost(tcz.units.sim, x$remove, eradication = mean(e$erad.cost)),
                    runs = nrow(e), breaches = sum(e$breach), p.breach = mean(e$breach),
                    p.lower95 = ci[1], p.upper95 = ci[2],
                    py.total = mean(e$py.total), py.tcz = mean(e$py.tcz), n.erad = mean(e$n.erad))
  done <- rbind(done, row)
  write.csv(done, res.file, row.names = FALSE)
  cat(sprintf("[%2d/%d] %-6s step %3s  removed %3d  $%6.2fM  breaches %4d  py.tcz %7.1f  (%.1f min)\n",
              d, length(designs), x$path, x$step, sum(x$remove), row$cost / 1e6, row$breaches, row$py.tcz,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# the full and final designs must reproduce the base run's evaluation (same seeds, same runs)
s <- base.env$summary.tab
f <- done[done$path == "greedy" & done$step == 0, ]; o <- done[done$path == "final", ]
if (n.runs == 1000)
  stopifnot(isTRUE(all.equal(f$py.tcz, s$py.tcz[s$design == "full"])),
            isTRUE(all.equal(o$py.tcz, s$py.tcz[s$design == "optimised"])))
nothing <- s[s$design == "do-nothing", ]
done$py.avoided <- nothing$py.total - done$py.total
done$ce.per.million <- ifelse(done$cost > 0, done$py.avoided / (done$cost / 1e6), NA)
write.csv(done, res.file, row.names = FALSE)
cat(sprintf("Done in %.1f min. Outputs in %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), out.dir))

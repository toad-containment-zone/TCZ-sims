# tcz-optimise.R
#
# Optimises the TCZ design (ms/tcz-optimisation-methods.qmd, "Cost optimisation"):
# With the extreme-wet-year kernel (rain-years.R), natural-point drying (drying-model.R) and fence
# eradication responses costed per fence (erad.units x $ per erad-unit night, load-data.R).
#   1. do-nothing counterfactual (every intervention removed) and full design, 1,000 full-horizon runs each
#   2. backward greedy search (most expensive first, 100 runs per test) + a confirmation on two
#      1,000-run blocks, restoring the best-value removed unit while either finds more than max.breach
#   3. optimised design, 1,000 full-horizon runs; breach probability, point-years avoided, cost and CE
# Outputs go to out/optimisation/.
#
# Set SMOKE <- TRUE before sourcing to check the plumbing quickly (5 candidates, tiny run counts).
# Set CASE to a sensitivity case (sensitivity-cases.R) to run it; tcz-sensitivity.R runs them all.

if (!exists("SMOKE")) SMOKE <- FALSE
source("src/tcz-sims/sensitivity-cases.R") # sets SENS for CASE (default "base")
# a full run needs the maintenance rates (the "maintenance" sheet of the fencing workbook, load-data.R)

source("src/tcz-sims/tcz-setup.R")
source("src/tcz-sims/optimise-functions.R")
if (!SMOKE && is.null(maint.rates)) stop("No maintenance rates: add the 'maintenance' sheet to the fencing workbook")

out.dir <- file.path(if (SMOKE) "out/optimisation/smoke" else "out/optimisation",
                     if (CASE == "base") "" else file.path("sensitivity", CASE))
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

n.eval    <- if (SMOKE) 4 else 1000 # full-horizon evaluation runs per design
n.screen  <- if (SMOKE) 2 else 100
n.confirm <- if (SMOKE) 4 else 1000
# confirmation tolerance (the lead, 2026-12-19): stop restoring at <= 5 breaches in 1,000 (0.5%;
# 95% upper bound about 1.2%). "0 in 1,000" (about 0.3%) let 3 noisy runs keep $32.5M of fences
# (docs/roadmap.md, "Phase 4: final runs").
max.breach <- if (SMOKE) 0 else 5
# two confirmation blocks, both of which must pass (the lead, 2026-12-19): with one, the search
# stopped at designs that passed by luck, and 3 sensitivity cases breached 11-16 in 1,000 at evaluation
conf.blocks <- 2
max.cand  <- if (SMOKE) 5 else Inf
seed      <- 20261126

st <- spread.table
tcz.rows <- !is.na(tcz.units.sim$unit_id)
none <- rep(FALSE, nrow(st))

# sanity checks on the design machinery
stopifnot(identical(apply_design(st, none), st),
          all(apply_design(st, tcz.rows)[, "control.type"] == CONTROL_NONE))

summarise_design <- function(name, ev, remove) {
  data.frame(design = name,
             units.retained = sum(tcz.rows & !remove),
             capital = design_capital(tcz.units.sim, remove),
             maintenance = design_maintenance(tcz.units.sim, remove),
             erad.cost = mean(ev$erad.cost),
             cost = design_cost(tcz.units.sim, remove, eradication = mean(ev$erad.cost)),
             erad.events = mean(ev$n.erad),
             runs = nrow(ev),
             breaches = sum(ev$breach),
             p.breach = mean(ev$breach),
             p.breach.upper95 = binom.test(sum(ev$breach), nrow(ev))$conf.int[2],
             py.total = mean(ev$py.total),
             py.tcz = mean(ev$py.tcz))
}
eval_full <- function(remove, seed.offset) {
  eval_design(apply_design(st, remove), pairs, n.eval, stop.on.target = FALSE,
              seed = seed + seed.offset, tcz.rows = tcz.rows, erad.cost.row = erad.cost.row,
              pairs.extreme = pairs.extreme, extreme.ref = rain.years$ref$extreme,
              drying.spec = drying.spec)
}

######## 1. counterfactual and full design ########
t0 <- Sys.time()
cat("Do-nothing counterfactual...\n")
ev.nothing <- eval_full(tcz.rows, 2e6)
cat("Full design...\n")
ev.full <- eval_full(none, 2e6)

# whole-life ranking cost (project lead, 2026-12-08): installation + 50-year maintenance + expected
# eradication cost, i.e. each fence's mean responses per run in the full design x its $ per response.
# It sets only the greedy order and best-value restoration; a design's eradication cost is still the
# run mean from its own evaluation.
tcz.units.sim$erad.exp <- ifelse(tcz.rows, attr(ev.full, "erad.events.row") * erad.cost.row, NA)
tcz.units.sim$rank.cost <- tcz.units.sim$cost + tcz.units.sim$maint.cost + tcz.units.sim$erad.exp
stopifnot(!anyNA(tcz.units.sim$rank.cost[tcz.rows]),
          isTRUE(all.equal(sum(tcz.units.sim$erad.exp, na.rm = TRUE), mean(ev.full$erad.cost))))

######## 2. greedy search ########
cat("Greedy search...\n")
greedy <- greedy_backward(st, pairs, tcz.units.sim, n.screen = n.screen, n.confirm = n.confirm,
                          seed = seed, max.candidates = max.cand,
                          pairs.extreme = pairs.extreme, extreme.ref = rain.years$ref$extreme,
                          drying.spec = drying.spec, restore = "best", max.breach = max.breach,
                          conf.blocks = conf.blocks)

######## 3. optimised design ########
cat("Optimised design...\n")
ev.opt <- eval_full(greedy$remove, 2e6)

######## summaries ########
summary.tab <- rbind(summarise_design("do-nothing", ev.nothing, tcz.rows),
                     summarise_design("full", ev.full, none),
                     summarise_design("optimised", ev.opt, greedy$remove))
summary.tab$py.avoided <- summary.tab$py.total[1] - summary.tab$py.total
summary.tab$ce.per.million <- ifelse(summary.tab$cost > 0, summary.tab$py.avoided / (summary.tab$cost / 1e6), NA)
print(summary.tab)

design <- data.frame(tcz.units.sim[tcz.rows, c("unit_id", "control.type", "cost", "maint.cost", "erad.exp", "rank.cost", "candidate")],
                     retained = !greedy$remove[tcz.rows])
design$names <- st_drop_geometry(tcz.units)$names[match(design$unit_id, tcz.units$unit_id)]

# check: each candidate tested once; capital + maintenance removed adds up (eradication isn't
# additive: it comes from each design's own runs)
stopifnot(!anyDuplicated(greedy$log$unit_id),
          isTRUE(all.equal(design_cost(tcz.units.sim, none) - design_cost(tcz.units.sim, greedy$remove),
                           sum((design$cost + design$maint.cost)[!design$retained], na.rm = TRUE))))

write.csv(greedy$log, file.path(out.dir, "greedy-log.csv"), row.names = FALSE)
write.csv(greedy$restorations, file.path(out.dir, "restorations.csv"), row.names = FALSE)
write.csv(design, file.path(out.dir, "design.csv"), row.names = FALSE)
write.csv(summary.tab, file.path(out.dir, "summary.csv"), row.names = FALSE)
save(greedy, ev.nothing, ev.full, ev.opt, summary.tab, design, file = file.path(out.dir, "optimisation.RData"))
cat(sprintf("Done in %.1f min. Outputs in %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), out.dir))

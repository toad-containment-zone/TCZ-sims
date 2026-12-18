# tcz-fence-check.R
#
# How much breach risk do the two big fences buy? (Phase 4, 2026-12-18)
# In the base optimisation the greedy removed U001 (Shelamar fence) and U002 (Shamrock Station
# perimeter fence) first and restored them last, to clear the final 3 of 1,000 confirmation
# breaches. 1,000 runs can't tell 0.1% from 0.3%, so this evaluates the base optimised design with
# and without both fences on 10,000 full-horizon runs each, with common random numbers (run r uses
# the same seed in both), on a fresh seed block (seed + 3e6) independent of the screen (seed),
# confirmation (seed + 1e6) and evaluation (seed + 2e6) runs.
#
# Needs the base run's out/optimisation/optimisation.RData. Outputs go to out/optimisation/fence-check/.

CASE <- "base"
SMOKE <- FALSE
source("src/tcz-sims/sensitivity-cases.R")
source("src/tcz-sims/tcz-setup.R")
source("src/tcz-sims/optimise-functions.R")

n.runs <- if (exists("N_FENCE_CHECK")) N_FENCE_CHECK else 10000
seed <- 20261126 + 3e6
fences <- c("U001", "U002")
out.dir <- "out/optimisation/fence-check"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

base.env <- new.env()
load("out/optimisation/optimisation.RData", envir = base.env)
st <- spread.table
tcz.rows <- !is.na(tcz.units.sim$unit_id)
base.remove <- base.env$greedy$remove
stopifnot(length(base.remove) == nrow(st),
          setequal(tcz.units.sim$unit_id[base.remove], base.env$design$unit_id[!base.env$design$retained]),
          !any(base.remove[tcz.units.sim$unit_id %in% fences]))
no.fence.remove <- base.remove | tcz.units.sim$unit_id %in% fences
stopifnot(sum(no.fence.remove) == sum(base.remove) + 2)

ev <- function(remove)
  eval_design(apply_design(st, remove), pairs, n.runs, stop.on.target = FALSE, seed = seed,
              tcz.rows = tcz.rows, erad.cost.row = erad.cost.row, pairs.extreme = pairs.extreme,
              extreme.ref = rain.years$ref$extreme, drying.spec = drying.spec)

t0 <- Sys.time()
cat("Base optimised design,", n.runs, "runs...\n")
ev.base <- ev(base.remove)
cat(sprintf("  %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("Base design without U001 and U002...\n")
ev.nofence <- ev(no.fence.remove)
stopifnot(identical(ev.base$run, ev.nofence$run), identical(ev.base$lambda, ev.nofence$lambda))

summ <- function(name, e, remove) {
  ci <- binom.test(sum(e$breach), nrow(e))$conf.int
  data.frame(design = name, units.retained = sum(tcz.rows & !remove),
             capital = design_capital(tcz.units.sim, remove),
             maintenance = design_maintenance(tcz.units.sim, remove),
             erad.cost = mean(e$erad.cost),
             cost = design_cost(tcz.units.sim, remove, eradication = mean(e$erad.cost)),
             runs = nrow(e), breaches = sum(e$breach), p.breach = mean(e$breach),
             p.lower95 = ci[1], p.upper95 = ci[2],
             py.total = mean(e$py.total), py.tcz = mean(e$py.tcz))
}
tab <- rbind(summ("base optimised", ev.base, base.remove),
             summ("without U001, U002", ev.nofence, no.fence.remove))

# paired comparison: same seeds, so the discordant runs show what the fences do
only.nofence <- sum(ev.nofence$breach & !ev.base$breach)
only.base <- sum(ev.base$breach & !ev.nofence$breach)
paired <- data.frame(breach.both = sum(ev.base$breach & ev.nofence$breach),
                     breach.only.without.fences = only.nofence,
                     breach.only.with.fences = only.base,
                     p.extra = (only.nofence - only.base) / n.runs,
                     sign.test.p = if (only.nofence + only.base > 0)
                       binom.test(only.nofence, only.nofence + only.base)$p.value else NA,
                     cost.saved = tab$cost[1] - tab$cost[2],
                     cost.per.extra.breach.avoided = if (only.nofence > only.base)
                       (tab$cost[1] - tab$cost[2]) / ((only.nofence - only.base) / n.runs) else NA)
print(tab); print(paired)

runs <- data.frame(run = ev.base$run, lambda = ev.base$lambda, start = ev.base$start,
                   breach.base = ev.base$breach, gen.base = ev.base$gen,
                   breach.nofence = ev.nofence$breach, gen.nofence = ev.nofence$gen,
                   py.tcz.base = ev.base$py.tcz, py.tcz.nofence = ev.nofence$py.tcz)
write.csv(tab, file.path(out.dir, "summary.csv"), row.names = FALSE)
write.csv(paired, file.path(out.dir, "paired.csv"), row.names = FALSE)
write.csv(runs, file.path(out.dir, "runs.csv"), row.names = FALSE)
save(ev.base, ev.nofence, tab, paired, base.remove, no.fence.remove, seed, file = file.path(out.dir, "fence-check.RData"))
cat(sprintf("Done in %.1f min. Outputs in %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), out.dir))

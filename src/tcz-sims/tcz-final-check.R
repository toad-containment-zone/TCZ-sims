# tcz-final-check.R
#
# Precise breach risk for the final base design (Phase 4, 2026-12-20). The optimiser's 1,000-run
# evaluation can't pin a risk near the 5-in-1,000 tolerance (4/1000 has a 95% upper bound of about
# 1%), so this evaluates the base optimised design, and the full design for reference, on 10,000
# full-horizon runs each with common random numbers, on seed block seed + 3e6: independent of the
# screen (seed), the two confirmation blocks (seed + 1e6, + 1.5e6) and the evaluation (seed + 2e6).
#
# Needs the base run's out/optimisation/optimisation.RData. Outputs go to out/optimisation/final-check/.

CASE <- "base"
SMOKE <- FALSE
source("src/tcz-sims/sensitivity-cases.R")
source("src/tcz-sims/tcz-setup.R")
source("src/tcz-sims/optimise-functions.R")

n.runs <- if (exists("N_FINAL_CHECK")) N_FINAL_CHECK else 10000
seed <- 20261126 + 3e6
out.dir <- "out/optimisation/final-check"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

base.env <- new.env()
load("out/optimisation/optimisation.RData", envir = base.env)
st <- spread.table
tcz.rows <- !is.na(tcz.units.sim$unit_id)
none <- rep(FALSE, nrow(st))
opt.remove <- base.env$greedy$remove
stopifnot(length(opt.remove) == nrow(st),
          setequal(tcz.units.sim$unit_id[opt.remove], base.env$design$unit_id[!base.env$design$retained]))

ev <- function(remove)
  eval_design(apply_design(st, remove), pairs, n.runs, stop.on.target = FALSE, seed = seed,
              tcz.rows = tcz.rows, erad.cost.row = erad.cost.row, pairs.extreme = pairs.extreme,
              extreme.ref = rain.years$ref$extreme, drying.spec = drying.spec)

t0 <- Sys.time()
cat("Optimised base design,", n.runs, "runs...\n")
ev.opt <- ev(opt.remove)
cat(sprintf("  %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("Full design...\n")
ev.full <- ev(none)
stopifnot(identical(ev.opt$run, ev.full$run), identical(ev.opt$lambda, ev.full$lambda))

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
tab <- rbind(summ("optimised base", ev.opt, opt.remove), summ("full", ev.full, none))
paired <- data.frame(breach.both = sum(ev.opt$breach & ev.full$breach),
                     breach.only.optimised = sum(ev.opt$breach & !ev.full$breach),
                     breach.only.full = sum(ev.full$breach & !ev.opt$breach))
print(tab); print(paired)

write.csv(tab, file.path(out.dir, "summary.csv"), row.names = FALSE)
write.csv(paired, file.path(out.dir, "paired.csv"), row.names = FALSE)
write.csv(data.frame(run = ev.opt$run, lambda = ev.opt$lambda, start = ev.opt$start,
                     breach.opt = ev.opt$breach, gen.opt = ev.opt$gen,
                     breach.full = ev.full$breach, gen.full = ev.full$gen,
                     py.tcz.opt = ev.opt$py.tcz, py.tcz.full = ev.full$py.tcz),
          file.path(out.dir, "runs.csv"), row.names = FALSE)
save(ev.opt, ev.full, tab, paired, opt.remove, seed, file = file.path(out.dir, "final-check.RData"))
cat(sprintf("Done in %.1f min. Outputs in %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), out.dir))

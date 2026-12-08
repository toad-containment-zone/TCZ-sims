# sensitivity-cases.R
#
# The Phase 4 sensitivity set (project lead, 2026-12-08; docs/roadmap.md). Each case re-runs the
# whole optimisation (tcz-optimise.R with CASE set) with one assumption moved to a low or high
# value, everything else at base. Cases share seeds with the base run (common random numbers), so
# differences come from the assumption.
#
# SENS holds the current case's settings; sens() reads one, falling back to the base value. The
# scripts that read them:
#   p.avg         drying probability in an average year (tcz-setup.R -> build_drying_spec())
#   tank.fail     annual tank/trough control failure (tcz-setup.R -> control.fail)
#   fence.breach  breach probability per km of fence and per gate (tcz-setup.R -> setup())
#   maint.mult    multiplier on every annual maintenance % (load-data.R -> maint.rates)
#   life.shift    years added to every asset life, tanks and fences together (load-data.R)
# Not varied (the lead's choice): lambda, eradication failure, eradication cost, installation cost.

SENS_BASE <- list(p.avg = 0.25, tank.fail = 0.01, fence.breach = 0.05, maint.mult = 1, life.shift = 0)

SENS_CASES <- list(
  "base"             = list(),
  "p.avg-low"        = list(p.avg = 0.10),
  "p.avg-high"       = list(p.avg = 0.50),
  "tank.fail-low"    = list(tank.fail = 0.005),
  "tank.fail-high"   = list(tank.fail = 0.05),
  "fence.breach-low" = list(fence.breach = 0.025),
  "fence.breach-high"= list(fence.breach = 0.10),
  "maint-low"        = list(maint.mult = 0.5),
  "maint-high"       = list(maint.mult = 2),
  "lives-short"      = list(life.shift = -10),
  "lives-long"       = list(life.shift = 10)
)

if (!exists("CASE")) CASE <- "base"
if (!CASE %in% names(SENS_CASES)) stop("Unknown sensitivity case: ", CASE)
SENS <- modifyList(SENS_BASE, SENS_CASES[[CASE]])
sens <- function(name) SENS[[name]]

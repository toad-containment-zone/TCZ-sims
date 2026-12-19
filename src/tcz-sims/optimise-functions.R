# optimise-functions.R
#
# Design evaluation and the backward greedy optimiser for the TCZ (ms/tcz-optimisation-methods.qmd,
# "Cost optimisation"). Works on the spread.table/pairs left by tcz-setup.R, plus tcz.units.sim
# (intervention-unit metadata aligned row-for-row with spread.table; NA unit_id = not a TCZ unit).
#
# A "design" is a logical vector over spread.table rows: TRUE = intervention removed. Removing an
# intervention leaves the water in place, uncontrolled: once colonised the point persists and
# emits propagules like any other artificial waterpoint. A removed fence keeps its effective
# radius (the wet area is still there); it loses only the breach thinning and the control test.

library(parallel)

# copy of spread.table with the interventions at rows `remove` taken out
apply_design <- function(st, remove) {
  stopifnot(is.logical(remove), length(remove) == nrow(st))
  if (any(remove)) {
    st[remove, "control.type"] <- CONTROL_NONE
    # r.eff is kept: an unfenced wet area is still as big a target as the fenced one was (project
    # lead's decision, 2026-11-26), it just loses the fence's thinning and the control test
    st[remove, "p.breach"] <- 0
    st[remove, "control.fail.prob"] <- 0
  }
  st
}

# n stochastic 50-year runs of one design, split across cores.
# Common random numbers: run r always uses set.seed(seed + r), so every design is tested against the
# same lambda draws and random streams, and differences between designs come from the design.
# Returns one row per run. With stop.on.target = TRUE a run stops at its first breach (fast; only
# `breach` is then meaningful); use FALSE for point-years over the full horizon.
# `runs` picks which run numbers to do (default 1:n), e.g. to replay only the runs that breached.
# The result's attribute "erad.events.row" is the run-mean number of eradication responses at each
# spread.table row (the per-fence figure the optimiser ranks on).
eval_design <- function(st, pairs, n, gens = 50, stop.on.target = TRUE, seed = 1,
                        tcz.rows = rep(FALSE, nrow(st)), drying.matrix = NULL,
                        pairs.extreme = NULL, extreme.ref = NULL, drying.spec = NULL,
                        cores = max(1, detectCores() - 2), runs = seq_len(n),
                        erad.cost.row = rep(0, nrow(st))) {
  one_run <- function(r) {
    set.seed(seed + r)
    lambda <- 10^rnorm(1, mean = sample.lambda, sd = sample.lambda.sd) # as in run_sims()
    start <- NA; extreme.years <- NULL; drying.run <- drying.matrix
    n.ref <- if (!is.null(extreme.ref)) length(extreme.ref) else if (!is.null(drying.spec)) nrow(drying.spec$x1) else NA
    if (!is.na(n.ref)) { # random start in the reference years, as in run_sims()
      start <- sample.int(n.ref, 1)
      idx <- year_index(n.ref, gens, start)
      if (!is.null(extreme.ref)) extreme.years <- extreme.ref[idx]
      if (!is.null(drying.spec)) drying.run <- draw_drying_matrix(drying.spec, idx, draw_drying_beta(drying.spec))
    }
    invisible(capture.output( # silence spread.pilb()'s progress bar
      out <- spread.pilb(pop = st, gens = gens, pairs = pairs, delta = lambda, r = R_DETECT,
                         plot = FALSE, rollup = FALSE, control.step = TRUE,
                         stop.on.target = stop.on.target, drying.matrix = drying.run,
                         pairs.extreme = pairs.extreme, extreme.years = extreme.years)
    ))
    pm <- out$popmatrix
    d <- data.frame(run = r, lambda = lambda, start = start, breach = !is.na(out$gen), gen = out$gen,
                    py.total = sum(pm[, "occ.years"]), py.tcz = sum(pm[tcz.rows, "occ.years"]),
                    n.erad = sum(pm[, "erad.events"]),
                    erad.cost = sum(pm[, "erad.events"] * erad.cost.row))
    attr(d, "erad.row") <- pm[, "erad.events"]
    d
  }
  res <- mclapply(runs, one_run, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(res, inherits, logical(1), "try-error")
  if (any(failed)) stop("eval_design: ", sum(failed), " run(s) failed: ", res[[which(failed)[1]]])
  out <- do.call(rbind, res)
  attr(out, "erad.events.row") <- colMeans(do.call(rbind, lapply(res, attr, "erad.row")))
  out
}

# total design cost over the horizon: capital and 50-year maintenance (add_maintenance(),
# build-tcz-units.R) for retained units, plus the run-mean eradication cost (eval_design()'s
# erad.cost, fence by fence). design_capital() and design_maintenance() give the parts.
design_capital <- function(units.sim, remove)
  sum(units.sim$cost[!is.na(units.sim$unit_id) & !remove], na.rm = TRUE)
design_maintenance <- function(units.sim, remove)
  sum(units.sim$maint.cost[!is.na(units.sim$unit_id) & !remove], na.rm = TRUE)
design_cost <- function(units.sim, remove, eradication = 0)
  design_capital(units.sim, remove) + design_maintenance(units.sim, remove) + eradication

# backward greedy search (single pass, most expensive first by rank.cost: installation + 50-year
# maintenance (add_maintenance()) + expected eradication cost (tcz-optimise.R, from the full design)). A candidate whose removal produces any
# breach in n.screen runs is kept and never retested. The final design is confirmed with n.confirm
# runs on each of conf.blocks separate seed blocks; while any block finds more than max.breach
# breaches (the tolerance: 0 = "0 in n.confirm"; 5 in 1,000 since 2026-12-19, the lead), one
# removed unit is restored and the design re-confirmed. Two blocks (the lead, 2026-12-19) guard
# against the winner's curse: the search stops at a design that only just passes one block, so it
# is partly chosen for luck on those runs; a second block it must also pass corrects most of that.
# Restoration uses the breaching runs of the failing blocks:
#   restore = "best"    (default; project lead's decision, 2026-11-27) replay the runs that breached
#                       with each still-removed unit restored in turn, and restore the unit that fixes
#                       the most breaches per rank.cost dollar (ties: cheaper, then unit_id). If no single unit
#                       fixes any, restore the most recently removed one ("fallback").
#   restore = "reverse" restore the most recently removed unit (the steps 3-5 rule).
greedy_backward <- function(st, pairs, units.sim, n.screen = 20, n.confirm = 100, gens = 50,
                            seed = 20261126, max.candidates = Inf,
                            cores = max(1, detectCores() - 2), drying.matrix = NULL,
                            pairs.extreme = NULL, extreme.ref = NULL, drying.spec = NULL,
                            restore = c("best", "reverse"), max.breach = 0, conf.blocks = 1) {
  restore <- match.arg(restore)
  ev_args <- list(pairs = pairs, gens = gens, stop.on.target = TRUE, cores = cores,
                  drying.matrix = drying.matrix, pairs.extreme = pairs.extreme,
                  extreme.ref = extreme.ref, drying.spec = drying.spec)
  ev <- function(remove, n, seed, runs = seq_len(n))
    do.call(eval_design, c(list(st = apply_design(st, remove), n = n, seed = seed, runs = runs), ev_args))
  money <- function(x) format(round(x), big.mark = ",")

  cand <- which(units.sim$candidate %in% TRUE)
  ord <- cand[order(-units.sim$rank.cost[cand], units.sim$unit_id[cand])]
  ord <- ord[seq_len(min(length(ord), max.candidates))]
  remove <- rep(FALSE, nrow(st))
  log <- vector("list", length(ord))
  t0 <- Sys.time()

  for (k in seq_along(ord)) {
    row <- ord[k]
    trial <- remove; trial[row] <- TRUE
    n.breach <- sum(ev(trial, n.screen, seed)$breach)
    if (n.breach == 0) remove <- trial
    log[[k]] <- data.frame(step = k, unit_id = units.sim$unit_id[row], row = row,
                           control.type = units.sim$control.type[row], cost = units.sim$cost[row],
                           rank.cost = units.sim$rank.cost[row],
                           n.runs = n.screen, n.breach = n.breach,
                           decision = if (n.breach == 0) "removed" else "kept",
                           cost.removed.cum = sum(units.sim$rank.cost[remove], na.rm = TRUE))
    cat(sprintf("[%3d/%d] %s %-5s $%10s  breaches %2d/%d -> %-7s (removed so far: %d, $%s; %.1f min)\n",
                k, length(ord), units.sim$unit_id[row], units.sim$control.type[row],
                money(units.sim$rank.cost[row]), n.breach, n.screen,
                log[[k]]$decision, sum(remove), money(log[[k]]$cost.removed.cum),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  log <- do.call(rbind, log)

  # confirmation, restoring one unit at a time until every block finds at most max.breach breaches.
  # Block k uses seed + 1e6 + (k - 1) * 5e5, clear of the screen (seed) and evaluation (seed + 2e6).
  removal.order <- log$row[log$decision == "removed"]
  restorations <- list()
  stopifnot(conf.blocks >= 1, n.confirm < 5e5)
  conf.seeds <- seed + 1e6 + (seq_len(conf.blocks) - 1) * 5e5
  repeat {
    conf <- lapply(conf.seeds, function(sd) ev(remove, n.confirm, sd))
    n.breach.block <- vapply(conf, function(x) sum(x$breach), integer(1))
    fail <- n.breach.block > max.breach
    cat(sprintf("Confirmation: %s/%d breaches with %d units removed\n",
                paste(n.breach.block, collapse = " + "), n.confirm, sum(remove)))
    if (!any(fail)) break
    n.breach <- sum(n.breach.block[fail]) # the breaching runs a restoration can fix
    still.removed <- removal.order[remove[removal.order]]
    if (length(still.removed) == 0) {
      warning("confirmation still finds breaches with every unit restored")
      break
    }
    rule <- "reverse"; fixed <- NA_integer_
    back <- tail(still.removed, 1)
    if (restore == "best") {
      # replay only the breaching runs of the failing blocks (same run numbers and seeds = same
      # random streams) with each unit back
      bad <- lapply(which(fail), function(k) conf[[k]]$run[conf[[k]]$breach])
      fixes <- vapply(still.removed, function(u) {
        trial <- remove; trial[u] <- FALSE
        n.breach - sum(mapply(function(k, runs) sum(ev(trial, n.confirm, conf.seeds[k], runs = runs)$breach),
                              which(fail), bad))
      }, numeric(1))
      if (any(fixes > 0)) {
        score <- fixes / units.sim$rank.cost[still.removed]
        pick <- order(-score, units.sim$rank.cost[still.removed], units.sim$unit_id[still.removed])[1]
        back <- still.removed[pick]; rule <- "best"
      } else {
        rule <- "fallback"
      }
      fixed <- as.integer(fixes[match(back, still.removed)])
    }
    remove[back] <- FALSE
    restorations[[length(restorations) + 1]] <- data.frame(
      unit_id = units.sim$unit_id[back], row = back, cost = units.sim$cost[back],
      rank.cost = units.sim$rank.cost[back],
      n.breach.before = n.breach, breaches.by.block = paste(n.breach.block, collapse = "+"),
      n.runs = n.confirm, rule = rule,
      breaches.fixed = fixed, n.tested = if (restore == "best") length(still.removed) else NA_integer_)
    cat(sprintf("  restored %s ($%s; %s%s)\n", units.sim$unit_id[back], money(units.sim$rank.cost[back]), rule,
                if (is.na(fixed)) "" else sprintf(", fixes %d of %d breaching runs", fixed, n.breach)))
  }
  restorations <- if (length(restorations)) do.call(rbind, restorations) else
    data.frame(unit_id = character(), row = integer(), cost = numeric(), rank.cost = numeric(),
               n.breach.before = integer(), breaches.by.block = character(),
               n.runs = integer(), rule = character(), breaches.fixed = integer(), n.tested = integer())

  list(log = log, remove = remove, restorations = restorations, confirmation = conf, conf.seeds = conf.seeds,
       restore = restore, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

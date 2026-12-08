# tcz-sensitivity.R
#
# Phase 4 sensitivity analysis: re-runs the whole optimisation (tcz-optimise.R) once per case in
# sensitivity-cases.R, each in a fresh R session (the scripts fill the global environment), then
# compares every case with the base run.
#   - base: out/optimisation/ (the final run; run here too if it isn't there yet)
#   - each case: out/optimisation/sensitivity/<case>/
#   - comparison: out/optimisation/sensitivity/summary.csv (the optimised design per case: units
#     retained, cost by part, breach risk, CE, and how many units differ from the base design)
# A case whose summary.csv already exists is skipped, so a long batch resumes; delete a case's
# folder to rerun it. Each case takes as long as the final run (tens of minutes on 8 cores).
#
# Set SMOKE <- TRUE before sourcing for a quick plumbing check (smoke-sized runs, smoke folders).

if (!exists("SMOKE")) SMOKE <- FALSE
source("src/tcz-sims/sensitivity-cases.R")
root <- if (SMOKE) "out/optimisation/smoke" else "out/optimisation"
case_dir <- function(case) if (case == "base") root else file.path(root, "sensitivity", case)

for (case in names(SENS_CASES)) {
  if (file.exists(file.path(case_dir(case), "summary.csv"))) {
    cat(sprintf("%-18s done already, skipped\n", case))
    next
  }
  cat(sprintf("%-18s running... ", case)); t0 <- Sys.time()
  expr <- sprintf('SMOKE <- %s; CASE <- "%s"; source("src/tcz-sims/tcz-optimise.R")', SMOKE, case)
  log.file <- file.path(root, "sensitivity", paste0(case, ".log"))
  dir.create(dirname(log.file), recursive = TRUE, showWarnings = FALSE)
  status <- system2("Rscript", c("-e", shQuote(expr)), stdout = log.file, stderr = log.file)
  if (status != 0) stop("case ", case, " failed; see ", log.file)
  cat(sprintf("%.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# compare each case's optimised design with the base
read_case <- function(case) {
  d <- case_dir(case)
  s <- read.csv(file.path(d, "summary.csv"))
  s <- s[s$design == "optimised", ]
  des <- read.csv(file.path(d, "design.csv"))
  c(as.list(s[1, ]), case = case, removed = list(sort(des$unit_id[!des$retained])))
}
cases <- lapply(names(SENS_CASES), read_case)
base.removed <- cases[[1]]$removed
tab <- do.call(rbind, lapply(cases, function(x) {
  rem <- x$removed
  data.frame(case = x$case,
             setting = if (x$case == "base") "" else paste(names(SENS_CASES[[x$case]]),
                                                           unlist(SENS_CASES[[x$case]]), sep = " = "),
             units.removed = length(rem),
             not.in.base = length(setdiff(rem, base.removed)), # removed here but kept in the base design
             kept.vs.base = length(setdiff(base.removed, rem)), # removed in the base design but kept here
             capital = x$capital, maintenance = x$maintenance, erad.cost = x$erad.cost, cost = x$cost,
             breaches = x$breaches, runs = x$runs, p.breach.upper95 = x$p.breach.upper95,
             py.avoided = x$py.avoided, ce.per.million = x$ce.per.million,
             removed = paste(rem, collapse = ";"))
}))
write.csv(tab, file.path(root, "sensitivity", "summary.csv"), row.names = FALSE)
print(tab[, setdiff(names(tab), "removed")], row.names = FALSE)

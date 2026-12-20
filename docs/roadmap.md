# TCZ work — roadmap to finalise

Goal: finish the TCZ modelling, so that its results can be reported and acted on. That means:
- a Kimberley calibration that transfers to the TCZ;
- an annual forecast built on it;
- an optimised TCZ design built on checked inputs;
- a finished methods and results paper, a program summary report and an updated public forecast;
- everything merged into `main`.

This is the overall roadmap. Each phase gets a detailed plan (under "Detailed phase plans") when
we start it, and this file is updated as phases change or finish. It replaces
`docs/optimisation-plan.md`, which is archived as
[`docs/archive/optimisation-plan-2026-11.md`](archive/optimisation-plan-2026-11.md): the record of
optimisation steps 1–6, with every decision, result table and check.

## Where we are (2026-11-28)

- **Optimisation steps 1–6 are done** on branch `tcz-optimisation` (see the archive).
  - The model has the control step, intervention units, eradication responses, the
    extreme-wet-year kernel, natural-point drying and best-value restoration.
  - **Final design (provisional):** remove 17 of 261 units (the Shelemar and Shamrock Gardens
    fences and 15 tanks). That costs $14.74M ($12.41M capital and $2.33M eradication), against
    $34.85M for the full design. It found 0/1000 breaches at confirmation and 1/1000 in the
    independent evaluation, and CE is 1,181 against 509.
  - The design is provisional until Phases 1, 3 and 4: the calibration, the inputs and the cost
    model can all still change it.
- **Phase 1 (the Kimberley refit) is done (2026-11-27).**
  - New calibration: log₁₀ λ = 4.472 (SD 0.019), in `dat/Posteriors_2026-11-27.RData`.
    `POSTERIORS_FILE` points to it, so every live application now uses it.
  - The model structure changed with it: c ≥ 2, `season.days = 212`, kernels for 1–365 days,
    r = 300 m, and thinning to non-overlapping discs. See the standing decisions.
  - **Every TCZ output on disk is stale,** including the provisional design above. They were run
    with the old λ and structure, and are rerun in Phase 4.
- **Phase 2 (forecast and null model) is done (2026-11-28).** Both now run on the shared
  calibration and structure; see "Detailed phase plans".
  - The new forecast has toads first reaching the TCZ in **2031** (median; 2031–2032 in 93% of
    1,000 runs), against 2033 in the September 2026 forecast.
  - The null model's average front speed matches the observed one (27–28 km a year against 29.3),
    but it doesn't reproduce the year-to-year swings.
  - The public site still shows the September forecast until Phase 5.
- **Phase 5 paper drafted (2026-12-20).** Methods, results and a supplement in
  `ms/tcz-optimisation.qmd` and `ms/tcz-optimisation-supplement.qmd`, with figures from
  `ms-figures.R` and a cost-benefit curve from `tcz-cost-curve.R`. The Introduction and
  Discussion are left for the authors; the site is re-exported and the summary report drafted; the merge remains.
- **Phase 4 final runs and sensitivity batch done (2026-12-20).** Confirmation rule (the lead,
  2026-12-19): at most 5 breaches in 1,000 on each of two independent 1,000-run blocks. The base
  design keeps 221 of 240 units for **$49.72M** over 50 years (0.39% breach risk, 95% CI
  0.28–0.53%, on 10,000 runs), against $86.41M and 0.07% for the full design. It drops the Shelamar and Shamrock Station
  fences, which a 10,000-run check showed buy no measurable breach-risk reduction, only lower toad
  presence inside the TCZ. Tank failure at 5% breaches even with every unit kept. See "Phase 4:
  final runs".
- **Phase 3 (input-data review) is done (2026-12-18).** The review produced a site workbook,
  which `load-data.R` now reads (an interim input until the warehouse research export exists). See
  "Detailed phase plans" for what was decided.

## Standing decisions (carried forward)

These are settled unless the project lead reopens them. Dates are when each was decided; the
archive has the reasons.

- Costs are direct infrastructure costs (`Cost/Site`), with no overheads (2026-11-26).
- A removed fence keeps its effective radius `r.eff` and loses only its breach thinning and
  control test (2026-11-26).
- `days.per.rain = 4`: movement on the rainy day plus the 3 days after it (2026-11-26).
- Movement days come from `rain_to_days()` with `season.days = 212`. That is the Nov–May movable
  season, since toads don't move from June to October. Only Nov–May rainy days count. The
  mapping is a rough, saturating guess: about 4 days per rainy day early in the season, levelling
  off at the season length. It isn't worth refining without data on movement against water
  balance (2026-11-27).
- All TCZ rainfall comes from SILO. The reference years are 2002–2026, extreme years are the top
  20% by wet-season rainfall, and each run starts at a random reference year (2026-11-26).
- Drying: the TO assessment decides whether a point dries, and DEA only how drying responds to
  rainfall. "Don't Know" counts as Sometimes Dry, p = 0.25 in an average year, and natural points
  with no TO assessment never dry (2026-11-26; blank Living Waters points too since 2026-12-08).
- Restoration is best value, with 100 runs per screen, a 1,000-run confirmation and 1,000-run
  evaluations (2026-11-27).
- Eradication costs $27,000 per erad-unit per response (2026-12-15; was $19,547 from 2026-12-08
  and $37,469 from 2026-11-27). The workbook's figures are N₀ = 660 and a nightly detection
  probability of 0.45, and a response now takes 15 nights at $1,800 a night: the fewest nights
  with a 99% chance of leaving at most one toad. It was 10.86 nights, the point where 660 toads are
  expected to fall to one. The derivation and a cost per site are in
  `ms/Eradication-cost-methods-results.Rmd`.
- Control parameters (2026-12-08): tank failure stays 1% a year, and fence breach stays 5% per km
  of fence and per gate, with toads exploring a quarter of the perimeter. Eradication failure is no
  longer an assumed 5%: `load-data.R` derives it from the workbook's N₀, detection probability and
  nights. A response fails when 2 or more toads are left, since one toad can't breed, which gives
  0.33% at N₀ = 660, p = 0.45 and 15 nights (2026-12-15; 26.4% at 10.86 nights before).
- Living Waters points with a blank assessment never dry (2026-12-08). All 12 are outside the TCZ,
  9 of them in the 80 km buffer. At the TCZ, 11 points can now dry, against 20 before.
- The Kimberley refit uses the same model structure as the TCZ runs (2026-11-27).
- **One calibration and model structure for every live application (2026-11-27).**
  - All live applications use the same λ posterior, kernel table, movement mapping, colonisation
    threshold and rain source.
  - The calibration is set in one place, `POSTERIORS_FILE` in `pprocess_functions.R`, and loaded
    with `load_posteriors()`.
  - When the calibration or the structure changes, update every live application in the same
    piece of work, and flag each change as it's made.
  - The live applications are listed under "Applications" below. Everything else is in
    `src/archive/` and is not maintained.
- The Kimberley fit has no natural-point drying. There's no TO assessment there, so under the
  current rule its natural points never dry. That keeps the control step off and rollup on
  (2026-11-27).
- The Kimberley SILO fetch covers 4,325 cells for 1999–2026. The fetch and the ABC both run
  locally (2026-11-27).
- **r = 300 m** (`R_DETECT` in `pprocess_functions.R`), changed from 100 m (2026-11-27).
  - 300 m is closer to biology.
  - The calibration only fixes λ·r². A fence's target (`r.eff`) is set by its area, not by r, so
    r sets how hard fences are pressed compared with open water.
  - A fence is never a smaller target than open water: the model uses `max(r, r.eff)`. This
    matters for 3 small fences, with `r.eff` of 179–219 m.
  - Points are thinned so that no detection discs overlap (`thin_overlapping()`, which replaced
    the 100 m dedup). Overlapping discs double-count arrivals and break the multinomial: at
    r = 300 with the 100 m dedup, the median disc was 44% double-counted, and 53 Kimberley
    sources had more than 100% of their propagules "landing" (2026-11-27).
    - Survivors are chosen by priority: units, then colonised points, then observed points,
      then targets, then the rest.
    - Units and natural waterpoints inside the TCZ are always kept, even where they overlap
      (44 pairs at the TCZ). Without this, a spring beside a tank would be hidden and the place
      would be modelled as controlled (`setup(keep.id=)`).
    - In the Kimberley this keeps 15,698 of 31,521 points; at the TCZ it keeps 619 of 848,
      including all 22 Living Waters points.

## Applications

The applications that must stay on the shared calibration and model structure. "Aligned" means
everything except λ, which changes for all of them when Phase 1 sets `POSTERIORS_FILE`.

| Application | Rain / kernels | Status |
|---|---|---|
| `src/ABC/` (the calibration itself) | SILO mean + extreme, real 2010–23 sequence | Done (Phase 1) |
| `tcz-setup.R` → `tcz-sims.R`, `tcz-optimise.R` | SILO mean + extreme, random start, drying | Aligned; final runs in Phase 4 |
| `forecast.R` → public site | SILO mean + extreme, random start, drying | Done (Phase 2); site in Phase 5 |
| `null-model/predict-front-displacement.R` | SILO mean + extreme, real extreme years; per-year Nov–May SILO | Done (Phase 2) |
| `control-step-demo.R` (synthetic checks) | constant movement days | Aligned |

Archived on 2026-11-27 (`src/archive/README.md`): `tingley-sims/`, `pilbara-impact-sims/` (Dunlop
*et al.*, submitted 2025), `paruku-impact-sims/` and the original VRD ABC scripts.

## Phases

The phases are in dependency order: each uses only the outputs of earlier phases.

1. **Refit the Kimberley calibration** (`src/ABC/`). **Done 2026-11-27**; see "Detailed phase plans".
   - **Why:** λ (`dat/Posteriors_2026.RData`) was fitted with the Kimberley points' `ndays_1`
     rainy days. SILO, which the TCZ runs now use, counts about 50% more (42.6 against 28.3 at
     the TCZ points, r = 0.90). So the TCZ runs move toads further each year than the calibration
     assumed.
   - First check: compare `ndays_1` with SILO at the Kimberley points
     (`dat/waterpoint-data_Kimberley_trimmed.csv`), and find out where `ndays_1` came from.
   - Get daily SILO for the Kimberley cells. Reuse `rain_years()` (`src/tcz-sims/rain-years.R`,
     cached per cell). `dat/silo-actual-rain-days-cache.RData` (from `src/null-model/`) may
     already hold some of them.
   - Fit with the **same model structure as the TCZ runs**:
     - year-by-year SILO rainy days over the actual invasion years (following real history, not
       a random start);
     - the extreme-wet-year kernel by the same top-20% rule;
     - SILO for both kernels.
   - **Switch the colonisation threshold to c ≥ 2** (`realised_n >= 2` in `spread.pilb()`,
     `src/pprocess_functions.R`). Two arrivals are enough to found a population. The ABC, the TCZ
     runs and the forecast share this function, so it changes once, here, together with the
     refit.
   - Re-run the ABC (probably on the cluster) and score it against the 2022 and 2023 presence
     data, as `spread_Kimberley_ABC_concat.R` does.
   - Save the posteriors as `dat/Posteriors_<date>.RData`, compare them with
     `Posteriors_2026.RData`, and update the methods' calibration paragraph.
2. **Annual forecast** (`src/tcz-sims/forecast.R`). **Done 2026-11-28**; see "Detailed phase plans".
   - Use the Phase 1 posteriors and SILO mean rainy days in place of the raster
     (`rain.id = "rainfall"`).
   - Add inter-annual variation as the optimisation runs have it: a random reference-year start
     per run, the extreme kernel and the drying matrix (via `run_sims(extreme.ref=, drying.spec=)`).
   - Factor the setup shared with `tcz-setup.R` into one path for both pipelines.
   - Move the null model (`src/null-model/predict-front-displacement.R`) onto the same path. Its
     static scenario takes SILO mean and extreme kernels, with real extreme years. Its per-year
     scenario counts Nov–May rainy days with `season.days = 212`. Then rerun it as an
     out-of-sample check of the Phase 1 calibration against the observed front movement.
   - Compare the new arrival-time forecast with the current one.
   - Regenerate the public site in Phase 5, not here, so it changes once, with the final text.
3. **Input-data review for the optimisation.** **Started 2026-12-01**; see "Detailed phase plans".
   A checklist to work through with the project lead. Each item ends as confirmed, corrected, or an accepted assumption stated in the methods.
   - **Audit and units:**
     - uncosted works: "Erin B yards" and "Refuse tip" (fixed points now), plus 5 uncosted
       records inside costed units;
     - the orphan cost rows: "Two tree well" and "Sea Ranger base", $20k each, which match no
       audit record;
     - the fence enclosure memberships: Shelemar's 8 records, and nothing else inside Pivot 2 or
       Shamrock Gardens;
     - the 100 m merge rule.
   - **Fences:**
     - lengths, gates (is `n.gates` complete?) and `erad.units`;
     - **"Shamrock Stn pivots Perimeter fence"** (19.5 km, 3 gates, 7 erad-units, $189k per
       response). It has a `Site.ID` in the fencing workbook since 2026-12-15, but that ID isn't in
       the audit export yet, so it's still left out (`load-data.R` warns). It's expected in the
       next data iteration, with its enclosed records and a cost;
     - the square-fence assumption behind the fence area and `r.eff`.
   - **Costs:**
     - which workbook version is in use;
     - the eradication days calculation: **confirmed 2026-12-08** with final figures, N₀ = 660 and
       detection probability 0.45, giving 10.86 days and $19,547 per erad-unit (was N₀ = 700, 0.27,
       20.8 days and $37,469). **Revised 2026-12-15** to 15 nights (99% chance of eradication)
       and $27,000 per erad-unit.
   - **Control parameters:** tank failure 1% and fence breach 5% per km and gate are **confirmed
     2026-12-08**. Eradication failure is **now derived** (0.33% since 2026-12-15, 26.4% before; see the standing
     decisions). Still
     open: none. The annual audit timing is **confirmed 2026-12-08, revised 2026-12-15**: one audit a year
     in September, after the wet-season arrivals, with eradication responses in October–November
     (the late dry season, when toads gather at water and the November detection estimate
     applies; it was early in the dry season, when detection is lower).
   - **Natural points:**
     - the drying classes: **confirmed 2026-12-08** (Always Wet never dries; Sometimes Dry and
       Don't Know can);
     - blank Living Waters records outside the TCZ: **decided 2026-12-08**, they never dry;
     - the LaGrange points, all "Perennial" and never drying: **confirmed 2026-12-08** (141 points,
       all outside the TCZ);
     - p = 0.25 in an average year: **decided 2026-12-08**, stated in the methods as expert
       judgement and varied in the Phase 4 sensitivity analysis (for example 0.1 to 0.5).
   - **Setup:**
     - the invasion-front parameters: **confirmed 2026-12-08**. There are no surveys since
       September, so the July (current front) and September (multi-year) fits stand;
     - the 80 km buffer and the target points: **confirmed 2026-12-08**. The buffer stays 80 km,
       everything north of the TCZ starts colonised (the worst case), a breach is any of the 70
       target points colonised, and the 75 points beside the TCZ are open, uncontrolled water;
     - SILO cache freshness and the reference years: **checked 2026-12-08**. The cache is
       complete, and 2002–2026 runs to the last complete season.
4. **Remaining optimisation updates and final runs** (`src/tcz-sims/`).
   - **Maintenance costs.** **Done 2026-12-08.** Rates (the `maintenance` sheet): tanks 2% a year
     with a 30-year life (1 replacement in 50 years), fences 3% a year with a 20-year life (2
     replacements). That makes 50-year maintenance $45.8M in the full design, against $16.5M of
     capital. Decisions (the lead,
     2026-12-08):
     - A unit's 50-year maintenance = its installation value × (annual % × 50 + replacements).
       The annual % and the asset life are set per control type (tank, fence). Each life that ends
       inside the 50 years adds a replacement at the installation value. Costs are undiscounted,
       like eradication.
     - "Nothing" units (no works now, but they will need repairs and replacement) are costed
       too. They take the median installation cost of costed units of their type as their value
       (64 units at $60,225 today), until the register review says which sites need what (Q8).
     - Every unit with a cost over the horizon is a candidate, "Nothing" units included (261,
       against 197 before). Dropping one stops its upkeep, and the model treats it as open water
       straight away, which is the cautious choice.
     - `add_maintenance()` (`build-tcz-units.R`) adds `install.value`, `maint.cost` and
       `rank.cost` (installation + maintenance). `design_cost()` now sums capital, maintenance
       and eradication; the flat `maintenance.per.year` hook is gone.
     - **Rates:** a `maintenance` sheet in the fencing workbook, with columns `control.type`
       (tank, fence), `annual-maintenance-pct` and `life-years`. Until it exists, maintenance is
       $0, and `tcz-optimise.R` runs only as a smoke test.
   - **Rank on whole-life cost.** Rank on capital + maintenance + expected eradication cost, not
     capital alone. **Done 2026-12-08.** `rank.cost` = installation + maintenance + expected
     eradication, and it sets the screening order and best-value restoration. The expected
     eradication cost is each fence's mean responses per run in the full design's evaluation
     (`attr(ev, "erad.events.row")` from `eval_design()`) × its $ per response. A design's own
     eradication cost still comes from its own runs. At the old $37,469 rate, eradication was most of the fences' cost ($18.3M
     against $16.5M of capital in the full design). At $19,547 it scales to about $9.5M, still a
     large share (the response counts are from the old calibration and get rerun in Phase 4). At
     $27,000 and 0.33% failure, both the cost per response and the number of repeat responses
     change, so this needs the rerun too (2026-12-15).
   - Add Shamrock Stn Pivots. **Done 2026-12-18**: it is SHAMS-061, a $1.29M fence (19.5 km, 3
     gates, 7 erad-units) and a candidate like any other unit.
   - Final runs with the Phase 1 posteriors and the Phase 3 corrections, at 100 / 1,000 / 1,000.
     **Done 2026-12-18**, with the sensitivity batch; see "Phase 4: final runs" below.
   - **Sensitivity analysis.** **Set agreed and built 2026-12-08** (the lead). Each case re-runs the
     whole optimisation with one assumption at a low or high value, on the base run's seeds:

     | Case | Low | High | Base |
     |---|---|---|---|
     | Drying p in an average year | 0.10 | 0.50 | 0.25 |
     | Tank failure a year | 0.5% | 5% | 1% |
     | Fence breach per km and gate | 2.5% | 10% | 5% |
     | Annual maintenance % | halved | doubled | tanks 2%, fences 3% |
     | Asset lives, both together | −10 years | +10 years | tanks 30, fences 20 |

     - Not varied (the lead's choice): λ, eradication failure, eradication cost, installation cost.
     - `sensitivity-cases.R` defines the cases. `tcz-sensitivity.R` runs each in a fresh session
       (`CASE` set for `tcz-optimise.R`) into `out/optimisation/sensitivity/<case>/`, skips cases
       already done, and writes `summary.csv` comparing each optimised design with the base.
     - That's 10 cases plus the base, each as long as the final run (tens of minutes on 8 cores).
       The smoke batch passes, and every setting moves the full design's results the expected way.
5. **Methods, results and reporting.** **Paper drafted 2026-12-20.**
   - **Paper** (`ms/tcz-optimisation.qmd`) and **supplement** (`ms/tcz-optimisation-supplement.qmd`,
     references in `ms/references.bib`); they replace `ms/tcz-optimisation-methods.qmd`. Full
     methods and results in paper style, in the notation of Tingley et al. (2013) for spread
     ($\hat C$ for λ) and Southwell et al. (2017) for costs (undiscounted). Every number is read
     from `out/` at render time. The supplement holds the site decisions, cost model, seed
     blocks, the history of the breach rule (S4) and the sensitivity analysis.
   - **Figures** (`src/tcz-sims/ms-figures.R` → `out/ms/`): study area, arrival forecast,
     full-vs-optimised design map (colour = control, area = whole-life cost), how the optimiser
     works (screen and two-block confirmation), and the cost-benefit curve; supplement:
     sensitivity and units removed per case.
   - **Cost-benefit curve** (`src/tcz-sims/tcz-cost-curve.R` → `out/optimisation/cost-curve/`):
     48 nested designs on the evaluation's 1,000 runs (the screen's removals in order, then the
     kept candidates in 20 batches by whole-life cost). Among designs meeting the 0.5%
     constraint, the optimised design has the highest CE (310 against 181 for the full design);
     cheaper designs only score higher by breaching.
   - The forecast was rerun on 2026-12-20 for the arrival figure: median 2031, earliest 2030,
     2031–2032 in 94% of runs. Its own `make_plots()` maps failed on a tile download after the
     results were saved; `out/forecast.*` are current.
   - **Still for the authors:** Introduction, Discussion, abstract revision, author list, the
     forecast dataset details, the Phillips, Dempster et al. reference, and checking the Krause
     2021, Brown 2011 and Yu 1999 references. The Dunlop et al. (2025) supplement couldn't be
     fetched; align the notation with it once it is to hand.
   - **Program summary report:** **drafted 2026-12-20** (`ms/tcz-summary-report.qmd`, PDF and
     Word; numbers read from `out/`). Five pages, plain language: what to build, what it costs,
     how safe it is, the two large fences as a decision for the program, stations and
     Traditional Owners, what it depends on, and what isn't costed. For the lead to review.
   - **Forecast site:** **regenerated on the branch 2026-12-08**, not live yet; it goes live when
     the branch merges into `main`.
     - `forecast.R` was rerun with blank Living Waters points never drying. First arrival is
       still 2031 (median; 2031–2032 in 93% of 1,000 runs), unchanged from 28 Nov, whose run is
       kept in `out/forecast-phase2-2026-11-28/`.
     - `shiny/web/data/` was exported from it (December 2026, 1,000 runs, years 2026–2033).
     - The About text now gives 25 years of November–May rain days from SILO, wetter years,
       radio-tracked toads, and the Kimberley refit with the observed front speed.
     - Run `prep_app_data.R` standalone as `start_year <- 2026; source("shiny/prep_app_data.R")`.
       It needs `start_year` from a `forecast.R` session.
     - **Re-exported 2026-12-20** from the 20 Dec forecast rerun (the one in the paper): 1,463
       points on the public map (62 inside the TCZ dropped), 1,000 runs, years 2026–2033.
   - **Merge:** a PR from `tcz-optimisation` into `main`.

## Open questions

- **Summary report:** its audience and format (Phase 5).

## Detailed phase plans

(Filled in as each phase starts.)

### Phase 1: Kimberley refit (done 2026-11-27)

**What was decided along the way** (all now standing decisions above):
- **Movement days:** `rain_to_days()` levels off at a 212-day Nov–May season, and counts only
  Nov–May rainy days. The 4-days-per-rain mapping is a rough, saturating guess that isn't worth
  refining without movement data.
- **Kernel table:** refitted for 1–365 movement days (`src/convolutions/gregs-convolutions.R`,
  seeded).
  - u and v agree with the old 250-day table within 1%.
  - max.dist (1.1 × the longest resampled walk) is noisy, varying by up to 15%.
  - With the 212-day ceiling, no lookup comes near the end of the table.
- **c ≥ 2** (`COLONISE_MIN`).
- **r = 300 m** (`R_DETECT`). Fences use `max(r, r.eff)`.
- **Thinning to non-overlapping detection discs** (`thin_overlapping()`), with TCZ units and TCZ
  natural water always kept.
- **One calibration pointer** (`POSTERIORS_FILE`). The legacy applications moved to
  `src/archive/`.
- **The Kimberley fit has no drying.** Its year sequence is fixed, not a random start
  (`run_sims(extreme.years=)`).

**Inputs:**
- `ndays_1`, the old calibration's rain, is the BoM `rdann-1` raster (r = 1.000).
- SILO, Nov–May only, gives 81.4 rainy days at the Kimberley points, against 52.7 for the raster
  over the whole year. That's a ratio of 1.54 (r = 0.87), the same excess as at the TCZ.
- SILO was fetched for 4,325 cells into `dat/silo-kimberley-rain-cache.RData`.
  - 239 cells failed under load and were fetched again.
  - 5 coastal or island cells (21 points) have no SILO data. They use the nearest cell with
    data, 0.05–0.25° away.
- Extreme reference years: 2004, 2006, 2009, 2011 and 2017. Of these, 2011 and 2017 fall in the
  fitted 2010–2023 run.
- Movement days have a median of 179 under the standard kernel and 198 under the extreme
  kernel.
- Thinning keeps 15,698 of 31,521 points, including 213 of the 311 seeds. Observed points kept:
  2022 1,690 of 2,879, 2023 497 of 901.

**ABC** (`src/ABC/`, about 1 s a run):
- **Pilot:** prior N(3.5, 1), 400 runs. It gave a single clear peak at about 4.46.
  - At the first prior, centred on 4.6, the whole Kimberley was colonised by 2023.
- **Main run:** prior N(4.45, 0.2), 3,000 runs, top 5% accepted.
  - log₁₀ λ = 4.472 (SD 0.019). The accepted range is 4.416–4.524, well inside the prior.
  - Agreement: 98.7% of 2022 observations and 85.9% of 2023's.
  - In 2023, 42.5 false presences against 42.7 missed presences per run, so the front isn't
    biased.
- **Old fit, scored the same way:** 0.997 for 2022 and 0.929 for 2023. Those figures aren't
  directly comparable, because thinning removed many easily matched points from areas
  colonised long ago.
- **Against the old λ:** 5.583 at r = 100 corresponds to about 4.63 at r = 300. The new λ is
  about 30% lower, the direction expected from c ≥ 2 and SILO's extra days.
- **Consequence:** fence pressure relative to open water falls about 13-fold. So does every
  calibration-dependent result, until the Phase 4 reruns.
- **Caveat:** the posterior SD reflects only the stochastic noise in the fit. Phase 4's
  sensitivity analysis should vary λ more widely than that.

### Phase 2: annual forecast and null model (done 2026-11-28)

**What was done:**
- **One shared input path.** `attach_silo_kernels()` (`rain-years.R`) adds each point's SILO mean
  and extreme Nov–May rainy days; `build_drying_spec()` (`drying-model.R`) fits the DEA response and
  builds the drying spec. `tcz-setup.R`, `forecast.R` and the null model all use them.
  `tcz-setup.R` on the helpers reproduces its `spread.table`, `pairs`, `pairs.extreme`,
  `drying.spec` and unit tables exactly.
- **Forecast** (`forecast.R`): SILO mean and extreme kernels, `season.days = 212`, a random
  reference-year start per run, and drying. The control step is on only for drying. 1,000 runs.
  It no longer writes the site data unless `UPDATE_SITE <- TRUE`, so the site changes once, in
  Phase 5.
- **Null model**: its own SILO fetch is replaced by `rain_years()` on the Kimberley cache
  (`dat/silo-actual-rain-days-cache.RData` is retired). The static scenario uses the mean and
  extreme kernels with real extreme years; the per-year scenario uses each season's Nov–May
  rainy days.
- Baselines: `out/forecast-baseline-2026-09/` and `out/null-model/baseline-2026-08/`.
  `src/tcz-sims/compare-forecast.R` writes `out/forecast-comparison/`.

**Inputs:**
- Forecast: 3,295 points after thinning, from 1,290 SILO cells (983 newly fetched into the TCZ
  cache). Extreme reference years 2004, 2011, 2017, 2018 and 2025. Only 16 points can dry, 6 of
  them outside the TCZ, so drying barely affects the forecast.
- Null model: 1,060 SILO cells (545 newly fetched). Its region's extreme years are 2011, 2017,
  2018, 2021 and 2023, so of the simulated seasons (2023–2026) only 2023 is extreme.

**Forecast, year toads first reach the TCZ:**

| | Runs | Median | 10–90% | By 2030 |
|---|---|---|---|---|
| September 2026 (old λ and structure) | 100 | 2033 | 2032–2034 | 0% |
| Phase 2 | 1,000 | 2031 | 2031–2032 | 3.9% |

Away from the TCZ, arrival is 0.7–0.8 years earlier at the 1,708 points matched within 100 m. We
didn't split the change between its causes (the lead's decision, 2026-11-28). c ≥ 2 (was c ≥ 3),
SILO's extra rainy days and r = 300 m all speed spread up, against a λ about 30% lower; the
null model says the combination matches the observed average speed.

**Null model, median front movement per year (km):**

| Start year (season) | Observed | Static | Per-year rain | Old static | Old per-year |
|---|---|---|---|---|---|
| 2022 (2023, extreme) | 57.3 | 32.7 | 30.0 | 28.1 | 36.6 |
| 2023 (2024) | 18.7 | 26.3 | 22.2 | 25.9 | 25.7 |
| 2024 (2025) | 16.9 | 28.6 | 31.9 | 31.4 | 44.3 |
| 2025 (2026) | 24.4 | 24.2 | 24.5 | 24.2 | 36.0 |
| Mean | 29.3 | 28.0 | 27.2 | 27.4 | 35.6 |

- The average speed is right. The old calibration's per-year version was about 20% fast.
- The model doesn't reproduce the swings between years (17–57 km observed, about 22–33 simulated),
  and rainfall doesn't explain them: 2024–25 had the most rainy days (81) and the slowest movement.
- The observed displacements have 90% intervals of only about ±0.3 km, which looks too narrow;
  a question for the front fit in `invasion-front-monitoring`, not for λ.

### Phase 3: input-data review (started 2026-12-01)

**The asset register.** The 2026 audit is now being cleaned in
`toad-containment-zone/asset-register`, led by Sarah, for the capital works and maintenance. On
30 Nov it applied Rio Tinto's corrections: 4 site merges, 6 duplicate fence and gate assets, and
2 sites marked outside the TCZ works. A final review of the audit is planned for the week of
2026-12-01, to give a canonical dataset of the TCZ's artificial sites.

**Decisions (the lead, 2026-12-01):**
- TCZ-sims doesn't switch to the register yet. The canonical dataset will be stored in the data
  warehouse, and TCZ-sims will read it from a research export there (the `DATA_PATH` convention).
- The two sites outside the works are decided one at a time: SHAMS-060, Rio Tinto's test fence on
  Myroodah, and APS-141, Main Roads WA's Stanley rest area.
- The register's focus differs from the optimisation's. So the first step is a set of questions
  for the review, asked from the optimisation's side.

**Questions sent to the review** (a Claude Doc, "Audit review: what the TCZ optimisation needs").
They are grouped in three:
1. **Are any sites missing?**
   - known sites not in the audit, such as dams that couldn't be reached;
   - "Shamrock Stn Pivots", which needs an audit site. The lead wants it in the model even though
     it isn't budgeted, since it will be a source of dispersing toads;
   - the costed rows with no audit site ("Two tree well" and "Sea Ranger base").
2. **Should any sites be merged?**
   - sites inside perimeter fences (only Shelamar's are recorded);
   - sites within 100 m of each other. 7 groups are combined by `build_tcz_units()`, which comes
     down to how the register defines a site;
   - 8 sites with works but no cost of their own, most beside a costed site.
3. **Can each site be given a final state?**
   - tank, fence or decommissioned, so the type is no longer inferred from the fence-lengths sheet;
   - what "Nothing" means (69 sites, none costed), and which of them will need maintenance;
   - fence lengths and gates.

The figures in the questions come from the export TCZ-sims reads now (`089e7bef…`, 27 Oct, 277
sites). The register's 2026-11-13 export has sites this one lacks, for example FDS-048, SHAMS-060
and APS-141.

**Settled before the review (2026-12-08):** with the lead, everything on the checklist that doesn't
depend on the register:
- **Costs:** the final eradication figures (N₀ = 660, detection probability 0.45) give $19,547
  per erad-unit (revised 2026-12-15 to 15 nights and $27,000).
- **Control parameters:** eradication failure is now derived (26.4%; 0.33% since 2026-12-15);
  tank failure, fence breach and the audit timing are confirmed (audit in September and
  eradication in October–November since 2026-12-15).
- **Natural points:** blank Living Waters points never dry. The drying classes and the LaGrange
  rule are confirmed, and p = 0.25 becomes a stated assumption tested in the sensitivity analysis.
- **Setup:** the front fits, the 80 km buffer, the worst-case start, the breach test and the SILO
  cache are all confirmed.

A copy of the register as at 8 Dec is in `DATA_PATH/Toads/TCZ/infrastructure/optimisation-data/
asset-register/`. It is for checks only: `load-data.R` still waits for the warehouse export. The
review doc now notes what that copy answers. Q3, Q5 and Q6 are partly answered. Two tree well is a
new site (APS-142) and its cost joins. Sea Ranger base is FDS-044, which was already in the
October export, but its cost row's ParentID matches no site, so the cost needs re-keying.

**Next:**
- Record the review's answers here (the review finalises the register on 2026-12-09).
- Run `src/tcz-sims/check-register.R` on the final register (written 2026-12-08; read-only, writes
  `out/register-check/`), then switch `load-data.R` once the warehouse export exists. On the
  8 Dec copy:
  - 274 sites are in both the register and the export, 3 were merged, and 13 are new (1 of them
    since merged).
  - 201 of 202 cost rows reach an active site; Sea Ranger base's doesn't.
  - Every fence row with a Site.ID, and every enclosure record, is fine.
  - 13 active sites have works but no cost reaching them.
  - 6 groups of active sites sit within 100 m of each other, against 7 before: the Telstra
    regen pair is merged, and Refuse tip and Borrow pit 3 now form a new group.
- Still open on the checklist: the items that depend on the register (uncosted works, orphan
  costs, fence enclosures, Shamrock Stn Pivots, the 100 m merge rule, fence lengths and gates).
  Everything else on the checklist is settled, including the buffer, targets and SILO check.

**Review outcome (2026-12-18).** The review produced one workbook,
`optimisation-data/TCZ sites - all sites for the optimisation (18 Dec).xlsx`: 293 audit records
(272 current), each current site's role, cultural audit colour and fence membership, and a Fences
tab. Costs are on the "Cost-sheet" tab of `Activity Steps Toad project - 4 crew - 16Dec26.xlsx`
(the 9 Jul workbook is in `z-old/`). Decisions (the lead, 2026-12-18), all now in `load-data.R`
and `build-tcz-units.R`:
- **Input:** the workbook replaces the 27 Oct audit export. It is interim: TCZ-sims reads the
  warehouse research export once that exists.
- **Roles:**
  - *Inactive* (24 sites; no water, or not managed): left out of the model entirely, the forecast
    included.
  - *Monitoring* (12, with APS-114): controlled like a tank (same failure rate), at no cost, and never removed.
    FDS-035's $20,075 is dropped.
  - *Maintenance* (35): costed and removable. 19 pipeline items (valves, PRVs, breathers,
    mainlines) are a new cost type, **plumbing**: $1,000 installation value, 20% a year, a 20-year
    life ($12,000 over 50 years), failing like a tank. The rest are tanks valued at the median
    tank cost ($60,225), as before. Dams are tanks.
  - *Active* (202): as before.
- **Control:** a site that is or is inside a fence on the Fences tab is part of that fence's unit;
  every other site is a toad-proof tank. Nothing is decommissioned.
- **Sites:** the register's sites are final, so the 100 m merge is gone (no two sites are within
  100 m now). The one extra merge is Cardingy (APS-001, APS-002, APS-015), which the register
  leaves for the station to confirm.
- **Costs:** the Cost-sheet adds Shamrock Stn Pivots ($1.29M), Baker's Dam and Emu Dam ($100,375
  each), and the lead's values for five uncosted sites (Hoile, the borrow pit north of the Anna
  Plains homestead, Bidyadanga water treatment, and two outstations). APS-114 (Telstra regen) moves
  from Active to Monitoring, at no cost (`role.overrides` in `load-data.R`). Costs on merged records move to the site they
  went into. FDS-044's row is keyed on its register ID.
- **Cultural audit colour:** Pause (Yellow) doubles the installation cost, and so the
  maintenance (7 sites). Red sites would stay open, uncontrolled water, like natural points; there
  are none. Other colours change nothing.
- **Fences:** lengths and gates on the Fences tab match the fence-lengths sheet, and `load-data.R`
  stops if they ever disagree. The only site inside a fence other than Shelamar's is SHAMG-001
  (Shamrock Gardens), and it is Inactive.
- **Result:** 240 units from 248 sites: 9 fences, 201 tanks (12 of them Monitoring) and 19
  plumbing, with 228 candidates. Installation is $18.90M and 50-year maintenance $46.31M, against
  $16.52M and $45.78M from 261 units before. The smoke run passes. `check-register.R` is retired,
  pinned to the inputs it checked.

### Phase 4: final runs (run 2026-12-18)

Base run and the 10 sensitivity cases, at 100 / 1,000 / 1,000, on commit `89e298c` inputs (240
units, 228 candidates). Outputs are in `out/optimisation/` and `out/optimisation/sensitivity/`
(`summary.csv` compares every case with the base). Costs are 50-year and undiscounted; breaches
are out of 1,000 evaluation runs.

- **Full design:** 240 units, $86.41M ($18.90M installation, $46.31M maintenance, $21.20M
  eradication), 0 breaches, CE 181.
- **Base optimised design:** drops 11 tanks (U024 Wales, U028 Ooks, U029 James, U047 Fays, U077
  Paudi, U103 Judith, U104 Friday, U129 Wotans tank, U130 Kalgoorlie, U163 Nadine, U165 Wotens
  bore), keeps 229 units for $83.82M, 0 breaches, CE 187. Almost every unit is needed.

| Case | Units kept | Optimised cost | Breaches | Removed not in base |
|---|---|---|---|---|
| Base | 229 | $83.82M | 0 | – |
| Drying p 0.10 | 231 | $84.03M | 1 | 0 |
| Drying p 0.50 | 218 | $48.68M | 5 | 12 (U001 and U002 among them) |
| Tank failure 0.5% | 217 | $47.79M | 2 | 13 (U001 and U002 among them) |
| Tank failure 5% | 240 | $87.21M | 30 | none removed |
| Fence breach 2.5% | 218 | $80.34M | 7 | 13 |
| Fence breach 10% | 225 | $84.31M | 2 | 6 |
| Maintenance halved | 229 | $73.21M | 0 | 0 |
| Maintenance doubled | 229 | $105.03M | 0 | 0 |
| Lives −10 years | 229 | $107.19M | 0 | 0 |
| Lives +10 years | 225 | $78.85M | 0 | 5 |

- **Cost assumptions move the price, not the design:** maintenance halved or doubled and shorter
  lives keep the base's 229 units exactly; longer lives drop 4 more tanks.
- **The two big fences, U001 (Shelamar, 7 sites) and U002 (Shamrock Station perimeter).** They
  have the highest `rank.cost` ($17.4M and $15.3M, about $9.2–9.5M of it expected eradication),
  so in every case the greedy removes them first (0/100 screen breaches each) and goes on to drop
  more units. The confirmation then restores units by breaches fixed per dollar, so the fences come
  back only when nothing cheaper fixes the runs still breaching.
  - In the base case they are the last two restored: U002 fixes the last 2 of 1,000 confirmation
    breaches and U001 the last 1. So the base keeps $32.7M of whole-life cost to clear 3 runs in
    1,000, a gap 1,000 runs can't resolve (0.1% against 0.3%).
  - With drying p 0.50 or tank failure 0.5%, cheaper restorations reach 0/1000 first, so the
    fences stay out. Eradication falls from $21.2M to $2.7M, installation by about $4.5M, and TCZ
    point-years rise (py.tcz 130–187 against 29). Their 2–5 evaluation breaches are a fresh 1,000
    runs, about what the "0 in 1,000" target allows, not a separate effect of the fences.
  - The optimiser has therefore already tested removing them. What it doesn't measure, because the
    target is pass/fail, is how much risk they buy: `tcz-fence-check.R` evaluates the base design
    with and without both fences on 10,000 paired runs (seed block `seed + 3e6`).
  - **Fence check result (10,000 runs each, 2026-12-18):**

    | Design | Cost | Breaches | Breach risk (95% CI) | TCZ point-years |
    |---|---|---|---|---|
    | Base optimised (229 units) | $83.83M | 12 | 0.12% (0.06–0.21%) | 28.8 |
    | Without U001, U002 (227) | $51.29M | 17 | 0.17% (0.10–0.27%) | 131.0 |

    16 runs breach only without the fences and 11 only with them (the random streams diverge
    once a fence acts), so the difference, 5 in 10,000, is indistinguishable from zero (sign
    test p = 0.44). Both designs sit inside the ~0.3% the "0 in 1,000" target allows. On the
    breach objective the two fences buy no measurable risk reduction for $32.5M; the greedy
    restored them for 3 confirmation runs that were noise. What they do change is toad
    presence inside the TCZ (4.5× higher without them) and eradication spending ($21.2M against
    $2.7M). That comparison flatters the no-fence design: an unfenced site with toads costs
    nothing in the model, because eradication is costed only at fences.
- **Tank failure 5%:** the full design itself breaches in 30/1000 runs, so nothing can be dropped
  (the greedy warns that confirmation still breaches with every unit restored). At that failure
  rate the current design is not enough.
- **Fence breach 2.5%** has the most breaches of any case that dropped units (7; upper 95% bound
  1.4%); with more reliable fences the greedy drops 13 units the base keeps.
- **Decisions (the lead, 2026-12-19):**
  - **Confirmation tolerance: 5 breaches in 1,000.** The confirmation now stops restoring once it
    finds at most 5 breaches in 1,000 (`max.breach` in `greedy_backward()`, set in
    `tcz-optimise.R`): 0.5% observed, 95% upper bound about 1.2%, against about 0.3% for "0 in
    1,000". The 100-run screen still keeps a unit on any breach. The 0-tolerance outputs are in
    `out/archive/optimisation-tol0-2026-12-18/`. The methods text (`ms/tcz-optimisation-methods.qmd`,
    "zero breaches") changes in Phase 5.
  - **The two big fences** go to the optimiser under the new rule, with the caveats above (TCZ
    presence isn't in the objective, eradication is costed only at fences).
  - **Base rerun at 5 in 1,000 (2026-12-19, 7.8 min):** the confirmation stopped at 4/1000 with
    14 units removed: the 11 tanks before plus U001 (Shelamar fence), U002 (Shamrock Station
    perimeter fence) and U006 (Rocky yard tank). 226 units, **$50.14M** ($14.53M installation,
    $32.91M maintenance, $2.69M eradication) against $83.82M at 0 tolerance; 1/1000 breaches in
    the evaluation (95% upper bound 0.56%); TCZ point-years 130.6 against 28.6; CE 308 against
    187. Of the $33.7M saved, $18.5M is eradication not spent at the two fences. 
  - **Sensitivity rerun at 5 in 1,000 (2026-12-19).** Outputs in `out/optimisation/sensitivity/`;
    the 0-tolerance set is in the archive. Breaches are in the 1,000-run evaluation.

    | Case | Units kept | Cost | Breaches (upper 95%) | TCZ point-years | Big fences out | Cost, breaches at 0 tolerance |
    |---|---|---|---|---|---|---|
    | Base | 226 | $50.14M | 1 (0.56%) | 130.6 | both | $83.82M, 0 |
    | Drying p 0.10 | 228 | $51.23M | 4 (1.02%) | 132.4 | both | $84.03M, 1 |
    | Drying p 0.50 | 210 | $42.52M | **13** (2.21%) | 189.6 | both | $48.68M, 5 |
    | Tank failure 0.5% | 209 | $44.27M | **11** (1.96%) | 331.5 | both | $47.79M, 2 |
    | Tank failure 5% | 240 | $87.21M | 30 (4.26%) | 187.1 | none removed | $87.21M, 30 |
    | Fence breach 2.5% | 207 | $57.77M | **16** (2.59%) | 142.5 | U001 only | $80.34M, 7 |
    | Fence breach 10% | 213 | $43.81M | 5 (1.16%) | 186.0 | both | $84.31M, 2 |
    | Maintenance halved | 226 | $42.06M | 1 (0.56%) | 130.6 | both | $73.21M, 0 |
    | Maintenance doubled | 226 | $66.29M | 1 (0.56%) | 130.6 | both | $105.03M, 0 |
    | Lives −10 years | 226 | $66.90M | 1 (0.56%) | 130.6 | both | $107.19M, 0 |
    | Lives +10 years | 217 | $46.17M | 3 (0.87%) | 182.6 | both | $78.85M, 0 |

    - The two big fences are out wherever anything can be dropped, except that low fence breach
      keeps U002 (more reliable fences make the Shamrock Station fence worth its cost there).
    - Cost cases still keep the base's units exactly (maintenance, shorter lives).
    - **Three cases overshoot the tolerance in the evaluation** (13, 11 and 16 against 5), and
      high fence breach sits on it. The greedy removes units until the confirmation block only
      just passes, so the design it stops at is chosen partly for luck on those 1,000 runs
      (winner's curse); fresh runs show the true risk, about 1–1.6% in those cases. At 0
      tolerance the same bias gave 0 → 2–7. A tolerance lets the search go to the edge, so the gap
      widens. Options for the lead: a tighter tolerance (e.g. 2 in 1,000), or a second
      confirmation on a fresh seed block that must also pass.
  - **Two confirmation blocks (the lead, 2026-12-19; run 2026-12-19–20).** The confirmation now
    runs two 1,000-run blocks (seeds + 1e6 and + 1.5e6), and restores while either finds more
    than 5 breaches, replaying the failing blocks' breaching runs (`conf.blocks` in
    `greedy_backward()`, 2 in `tcz-optimise.R`). The one-block outputs are in
    `out/archive/optimisation-tol5-1block-2026-12-19/`. Base and all 10 cases rerun (about 5 h).

    | Case | Units kept | Cost | Breaches (upper 95%) | TCZ point-years | One block: cost, breaches |
    |---|---|---|---|---|---|
    | **Base** | **221** | **$49.72M** | **4 (1.02%)** | 131.9 | $50.14M, 1 |
    | Drying p 0.10 | 227 | $51.17M | 4 (1.02%) | 132.5 | $51.23M, 4 |
    | Drying p 0.50 | 212 | $43.30M | 7 (1.44%) | 186.6 | $42.52M, 13 |
    | Tank failure 0.5% | 215 | $47.31M | 1 (0.56%) | 187.1 | $44.27M, 11 |
    | Tank failure 5% | 240 | $87.21M | 30 (4.26%) | 187.1 | $87.21M, 30 |
    | Fence breach 2.5% | 210 | $58.26M | **11** (1.96%) | 138.9 | $57.77M, 16 |
    | Fence breach 10% | 214 | $43.87M | 5 (1.16%) | 186.0 | $43.81M, 5 |
    | Maintenance halved | 221 | $41.71M | 4 (1.02%) | 131.9 | $42.06M, 1 |
    | Maintenance doubled | 221 | $65.73M | 4 (1.02%) | 131.9 | $66.29M, 1 |
    | Lives −10 years | 221 | $66.34M | 4 (1.02%) | 131.9 | $66.90M, 1 |
    | Lives +10 years | 218 | $46.41M | 2 (0.72%) | 182.1 | $46.17M, 3 |

    - **The base drops 19 units, not 14,** yet still evaluates at 4 in 1,000. With one block the
      best-per-dollar rule restored five $60–120k tanks (U131, U133, U160, U166, U167) that each
      fixed 1 run of that block's luck; with two blocks the units fixing many runs in both win,
      and those five aren't needed. Both big fences stay out, and the Rocky yard tank (U006).
    - **The overshoot is smaller but not gone:** low fence breach evaluates at 11 (it passed the
      blocks at 4 + 5) and high drying at 7. 11 is unlikely at a true 0.5% (P ≈ 0.01); 7 isn't
      (P ≈ 0.24). Every other case is at or under 5.
    - Cost cases still keep the base's units exactly. Low fence breach is still the only case
      that keeps the Shamrock Station fence.
  - **Final check, 10,000 runs (2026-12-20, `tcz-final-check.R`, seed block + 3e6, the same
    block as the fence check, so the designs are directly comparable):**

    | Design | Units | Cost | Breaches | Breach risk (95% CI) | TCZ point-years |
    |---|---|---|---|---|---|
    | Full | 240 | $86.41M | 7 | 0.07% (0.03–0.14%) | 28.6 |
    | 0-tolerance base (fence check) | 229 | $83.83M | 12 | 0.12% (0.06–0.21%) | 28.8 |
    | That base without the two fences | 227 | $51.29M | 17 | 0.17% (0.10–0.27%) | 131.0 |
    | **Final base** | **221** | **$49.72M** | **39** | **0.39% (0.28–0.53%)** | 132.0 |

    - The final base meets the 0.5% target on its point estimate; the upper bound just reaches
      it. It costs $36.7M less than the full design for about 0.3 points more breach risk.
    - Most of that risk comes from the six cheap units the tolerance let go (U006 Rocky yard and
      five $60–120k tanks: U131, U133, U160, U166, U167), not the fences: $1.57M saved for +0.22
      points, against $32.5M for +0.05 points for the two fences. If the risk budget is to be
      tightened, those tanks are where it is cheapest to buy back.
  - **Tank failure 5% stays in the set as a warning case:** the TCZ will aim for much lower
    failure, but if failure gets that high the zone fails even with every unit kept.


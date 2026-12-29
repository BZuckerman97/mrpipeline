# mrpipeline -- Package Developer Guide for Claude Code

## Package Overview

`mrpipeline` is an R package for Mendelian randomisation (MR) and colocalization analysis, currently focused on proteomic GWAS data.
However, the plan is to integrate eQTL, scQTL and other GWAS data.

**Core exported functions:**

- `run_mr()` -- Cis-MR, genome-wide MR, or manual-instrument MR with sensitivity methods.
- `run_coloc()` -- Colocalization (coloc.abf, SuSiE, coloc.signals, colocPropTest)
- `format_pqtl_decode()` -- Format deCODE proteomics GWAS to TwoSampleMR exposure format
- `format_pqtl_ukbppp()` -- Format UKB-PPP pQTL data to TwoSampleMR exposure format
- `format_single_cell_onek1k()` -- Format OneK1K single-cell eQTL data
- `last_allele_check()` -- Record of the most recent harmonisation allele orientation check (detects A1/A2 = REF/ALT files, issue #18)
- `mr_methods()` -- Table of every method `run_mr()` accepts: estimator (fixed/random), LD-correctability, minimum instruments, output field. Rendered from the internal registry that drives dispatch, so it cannot drift (issue #27)

**Internal helpers** (not exported, in `R/helpers.R`):
`harmonise_and_filter()`, `check_allele_orientation()`, `check_allele_orientation_gwas()`, `compute_ld_matrix()`, `exposure_lead()` (lowest `pval.exposure`, ties to the largest |beta/se|, because floored p-values can tie many SNPs), `dedup_multiallelic()` (one row per rsID in the deCODE/UKB-PPP formatters: drops identical-allele rows, keeps the most significant allele pair, rather than `format_data()`'s first-row rule), `clump_instruments()`, `align_to_ld_matrix()`, `eaf_to_maf()`, `resolve_sample_size()`, `warn_no_ld_correction()`, `gls_weight_matrix()`, `collinear_pairs()` (names the r ~ 1 pairs behind a singular GLS matrix, issue #36), `shared_rsids()` / `same_backend()` (the allele check's shared-rsID set, intersected in the database when both inputs are lazy tables on one connection, issue #42), `diag_ids()`, `heterogeneity_correlated()`, `pleiotropy_correlated()`, `loo_correlated()` (the last three compute the diagnostics from the correlated fits under `ld_correct = TRUE`; `loo_correlated()` is a block-inverse GLS refit, O(n^3) -- do not replace it with a per-SNP `mr_ivw()` loop, issue #31)

**Method registry** (in `R/mr_methods.R`): `mr_method_registry()` is the single source of truth for what `run_mr()` can run -- shortcut, label, fixed/random model, `ld_correctable`, `min_instruments`, output field, engine per LD path. `run_mr()` validates, dispatches, computes skip reasons and emits the "no LD-corrected form" warnings from it; `mr_methods()` exports it; `rd_method_table()` renders it into `?run_mr` via roxygen `@eval`; `mr_method_entry()` / `mr_result_row()` build every `$results` row from it. **Adding a method means adding a registry row** -- never a new hard-coded name list. `empty_mr_results()` (in `R/mr_result.R`) is the zero-row `$results` schema.

**S3 classes:** `mr_result` (from `run_mr()`), `coloc_result` (from `run_coloc()`)

**Lazy inputs (issue #42):** `exposure`/`outcome` in `run_mr()`, `run_coloc()` and `check_allele_orientation_gwas()` may be lazy dplyr tables (DuckDB via dbplyr, Arrow), not only data frames. Select rows from them only with `dplyr::filter(...) |> dplyr::collect()` (one code path; `collect()` is a no-op on a data frame), check columns with `colnames()` (never `names()`), and refer to locals as `.env$x` computed beforehand. Never `$`, `[` or `nrow()` on the raw inputs. `tests/testthat/test-lazy-input.R` requires DuckDB-backed runs to be identical to data-frame runs. DBI/dbplyr/duckdb stay in Suggests; connection and DuckDB-file helpers are project code, not package code.

## `run_mr()` has no `flip_beta` argument -- do not reintroduce one

`run_mr()` previously had a `flip_beta` argument that negated `beta.exposure`
on the harmonised data before any method/sensitivity computation, so a
downstream project could redefine "increase in exposure" (e.g. modelling a
drug's inhibition mechanism rather than a GWAS trait's raw increasing
direction). It has been **removed** (2026-08-01) and must not be
reintroduced in any form -- as an argument to `run_mr()`, a wrapper around
it, or an option threaded through from a caller.

The design was judged unsafe: it only ever touched `beta.exposure`, and nothing
about the function signature made that scope visible at the call site, which
invites misuse by anyone who reaches for `flip_beta` expecting it to behave
like a general allele/effect-direction reorientation (it never flipped
`effect_allele.exposure`, `other_allele.exposure`, or `eaf.exposure`, nor
`beta.outcome`). A shared library function is the wrong place for a
transformation whose correctness depends entirely on the caller
understanding exactly which columns it does and doesn't touch.

**If a project needs to redefine exposure direction, write a small
`flipped_beta()`-style helper in that project's own script** (not in
`mrpipeline`) that makes explicit, at the call site, exactly what is being
transformed -- typically negating `beta.exposure` on the harmonised/exposure
data before it reaches `run_mr()`, with a comment stating which columns are
deliberately left untouched and why (`effect_allele`/`other_allele`/`eaf`
should almost never change for a phenotype-direction flip; see the
distinction between a phenotype transformation and a genuine
allele-reorientation, which also requires negating `beta` and replacing
`eaf` with `1 - eaf`). Keeping this in project-level code, next to the
specific analysis that needs it, keeps the transformation visible and
auditable instead of hidden behind a generic library flag.

This must be documented consistently across every project's `CLAUDE.md` in
`MR_projects/` -- see the root `CLAUDE.md`'s cross-project recipe for the
canonical wording, and each project's own `CLAUDE.md` for how (or whether)
that project is affected.

## Build and Check Commands

There is deliberately no project `.Rprofile`: R reads only one, so a project file would silently replace every developer's `~/.Rprofile` (and on CI it hid the one `r-lib/actions/setup-r` writes, which made every Ubuntu job compile all dependencies from source, PR #46). TwoSampleMR is on the MRC IEU r-universe, not CRAN, and pak ignores DESCRIPTION's `Additional_repositories`, so put the repo in your own `~/.Rprofile` once:

```r
options(repos = c(getOption("repos"), mrcieu = "https://mrcieu.r-universe.dev"))
```

CI gets it from the `extra-repositories` input of `setup-r` in each workflow.

```r
devtools::load_all()      # load package for interactive development
devtools::document()      # regenerate NAMESPACE and man/ from roxygen2
devtools::check()         # R CMD Check (must pass: 0 errors, 0 warnings)
devtools::test()          # run testthat tests
pkgdown::build_site()     # build documentation site (must succeed)
```

```bash
air format .              # auto-format R code (run before every commit)
```

```r
lintr::lint_package()     # style/lint checks (run before every commit)
```

## Code Conventions

**ASCII only:** Never use non-ASCII characters anywhere in `.R` or `.Rd` files -- R CMD check warns on them and CI will fail. Common offenders:
- Em dash (Unicode U+2014) -- write `--` instead
- Box-drawing horizontal (Unicode U+2500, used in RStudio section headers) -- write `-` instead
- Right arrow (Unicode U+2192) -- write `->` instead
- Any other Unicode punctuation or symbols

Section dividers in code comments must use plain hyphens: `# -- Section name --`.

**Messages / warnings / errors:** Use `cli` package exclusively.
```r
cli::cli_inform("Loading {protein} data...")   # informational
cli::cli_warn("Only {n} SNPs retained.")       # warning
cli::cli_abort("bfile is required for LD-corrected MR.")  # error
```

**Pipe:** Native `|>` only. Never `%>%`.

**String operations:** Use `stringr` functions.
```r
stringr::str_remove(x, "_.*")      # not gsub("_.*", "", x)
stringr::str_detect(x, "^chr")     # not grepl("^chr", x)
stringr::str_starts(x, "rs")       # not startsWith(x, "rs")
```

**Namespace:** Prefer `pkg::fn()` over `@importFrom`.

**Internal helpers:** Tag with `@keywords internal`; do NOT use `@export`.

**Documentation:** Use roxygen2 for all functions. Vignettes (`mrpipeline-user-guide.Rmd`, `mrpipeline-developer-guide.Rmd`) are **living documents** -- update them in the same commit as any API change:
- When adding/changing/removing a function parameter: update roxygen, user guide (usage examples), developer guide (architecture/internals)
- When adding/removing internal helpers: update the developer guide's helpers section
- When modifying S3 class structure: update the developer guide's S3 classes section

**`verbose` argument:** Planned future feature. When added, gate all `cli::cli_inform()` calls behind it.

## Documentation Rule -- ALWAYS regenerate man/ after changing function signatures

Any time you add, remove, or rename a parameter in ANY function (exported or
internal), you MUST regenerate the man/ files before committing. Failure to do
this causes R CMD check to error on all CI platforms.

**After every function signature change, remind the user to run:**
```bash
air format .           # must be run before devtools::document()
```
```r
devtools::document()   # must be run in an R session, not via Rscript
```
Then stage and commit the updated `man/*.Rd` files in the same commit as the
code change. Never let a signature change and its .Rd update go in separate
commits.

If `devtools::document()` fails (e.g. missing dependency), patch the `.Rd`
file manually: update the `\usage{}` block and add a `\item{}` in `\arguments{}`.

## PR Checklist

Before opening any pull request:

1. `air format .` -- auto-format R files (run before devtools::document())
2. `devtools::document()` -- regenerate man/ files (run in R, not terminal)
3. `lintr::lint_package()` -- fix any lint warnings
4. `pkgdown::build_site()` -- confirm site builds without errors
5. `devtools::check()` -- must produce 0 errors, 0 warnings
6. `devtools::test()` -- all tests must pass

## Workflow

Feature branches are created off `main` and merged back to `main` via PR (the former `dev` branch was retired once it fell behind `main`). Each feature should have a corresponding GitHub issue.

Branch naming: `phase-N/short-description` (e.g. `phase-1/shared-helpers`).

## Session Logging (Obsidian)

At the end of each session, when the user requests it, write a session log for
their Obsidian vault. Output it as markdown text in the chat for the user to copy --
do not attempt to write to a file path.

**Format -- use these four headings every time:**

```
## YYYY-MM-DD -- mrpipeline session

### What we did
- Bullet list of concrete actions taken (code written, targets run, results reviewed)

### Why this matters
- How the session's work connects to the broader analysis goals

### What we noticed / questions
- Interesting findings, unexpected results, open questions, things to investigate

### Next steps
- Specific actionable tasks for the next session, in priority order
```

## Architecture Pointers

- Full architectural context: `vignettes/mrpipeline-developer-guide.Rmd`
- End-to-end usage examples: `vignettes/mrpipeline-user-guide.Rmd`
- Test data: `R/data.R` (lazy-loaded datasets), `inst/extdata/` (LD reference panel: real 1000 Genomes EUR genotypes for the 50 CD40 SNPs, generated by `data-raw/ld_ref.R`)
- Tests requiring plink/LD reference: use `testthat::skip_if_not(file.exists(bfile))` for CI safety

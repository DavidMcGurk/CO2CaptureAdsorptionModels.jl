# Plan: shorter fast-tier runs

Approved 2026-12-16, in three PRs. The fast tier took 1210 s on CI and 918 s locally (CI log of 4996c61), above the Stop hook's 840 s, with CI's 4-core runners running one single-threaded Julia process per tier. No assertion is removed or weakened in any PR; each moved or changed test is run once against wrong code.

## 1. PRs

| PR | Change | Status |
|---|---|---|
| A (#81) | NR6 to the validation tier (a Newton solve to cyclic steady state; `.claude/rules/tests.md`, Tiers), its duplicate probe removed (5 solves instead of 7); the report-script sandboxes included once per process (`shared_sandbox`). | Merged 2026-12-16. |
| B | Helpers moved out of test files that hold test sets, into helper-only files; the fast-tier files in groups (`test/groups.jl`), run in group order in one process; a fast check of the groups (`test/groups_check.jl`); IR8 reuses smoke.jl's runs (moved here from A, which found it unsafe to do quickly). | This PR. No timing change intended apart from IR8 (about 17 s). |
| C | The group runner: `runtests.jl` runs one group per process when asked (`group=<name>`); CI runs one job per group, with a gate job keeping the required check "Julia fast tier"; the Stop hook runs the groups at a set concurrency (`FAST_CHECKS_CONCURRENCY`, 3); `tools/fast_tier_counts.jl` adds the groups' counts. | This PR. Measured at its head (Sec. 5). |
| D | The validation tier on CI one job per file of `test/validation/` (`runtests.jl validation=<file>`), with a gate job keeping the required check "Julia validation tier"; `groups_check.jl` checks that the matrix lists every file. Asked 2026-12-17: after C, the validation job (one process, about 14 min on CI) was the longest; its time was almost all NR6, PF19 and PF18, which share no state. | This PR. |

## 2. Why helpers had to move (B)

Test files loaded other test files to get their helpers, behind `@isdefined(x) || include(…)`. In the one-process tier the guard skipped the include, because the file had run earlier. A file run on its own, or in a group process without the file it loads, re-ran that file's test sets: eight files loaded `smoke.jl` this way, which would have re-run its 15 test sets in each. After B, every included file under `test/` holds no test sets (`*_helpers.jl`, `sandbox.jl`, the two `fixtures.jl`), and `groups_check.jl` fails if that stops being true.

## 3. Groups

Three groups, sized from the per-file times of the fast tier at fdbd745 (sums of test-set times, without each process's package load and fixture compilation):

| Group | Contents | About |
|---|---|---|
| core | quality (first), style, provenance and launcher, the configs and reports without a Mocca fixture | 250 s |
| haghpanah2013 | the haghpanah2013 case on its N = 10 fixtures, smoke.jl and the files that reuse its runs, the plant interface | 290 s |
| experiments | the experiment files whose smoke runs reuse none of smoke.jl's | 170 s |

The orders that tests rely on, recorded in `FAST_GROUP_ORDER` and checked:
- smoke.jl before x1_report.jl (EB25), chunks.jl (PF9) and convergence_log.jl (IR8): they read the runs smoke.jl's test sets keep in `SMOKE_RUNS`, which cannot cross processes;
- mpc_training.jl before mpc_training_report.jl: TD15 reuses its runs when they exist;
- quality.jl first in its group (`FAST_GROUP_FIRST`): JET analyses the package with the process's method table, and plant/driver.jl and the experiment sandboxes add methods.

C measures the groups' wall times, including each process's start-up, and rebalances them if one is much longer than the others.

## 4. Risks for C (from the audit and the PR B review)

- Repository snapshots: several tests record the mtime and size of every file in the checkout around a smoke run. Concurrent groups must write nothing inside the checkout (logs go to `.claude/.cache/`, which the snapshot skips).
- BLAS threads: every smoke run sets one BLAS thread for the rest of its process. No assertion depends on the count, but groups started at once should start at one thread (`OPENBLAS_NUM_THREADS=1`) to avoid oversubscribing the CPU.
- The Stop hook's scenario test (`.claude/hooks/test-fast-checks.sh`) assumes one Julia call per gate and one process group to kill on timeout.
- `runtests.jl` accepts only no argument, `"validation"` or `"all"`; `.claude/rules/tests.md` documents that dispatch. A group argument needs the rule's wording changed by the user.
- Before the hook switches to groups, C runs the whole tier both ways, one process and in groups; the check counts must match exactly.

## 5. Measured (PR C, 2026-12-17, on the Mac)

The same tree in one process and in three group processes started at once, each with one BLAS thread. The check and test-set counts are the same both ways, as the switch to groups requires.

| Run | Checks | Top-level test sets | Wall time |
|---|---|---|---|
| One process (`Pkg.test()`) | 38628 | 539 | 780 s |
| Group core | 22377 | 270 | 340 s |
| Group haghpanah2013 | 12651 | 225 | 351 s |
| Group experiments | 3600 | 44 | 300 s |
| Three groups at once | 38628 | 539 | 351 s |

In the grouped run one check failed (Runic's formatting of a new test file); it was fixed before the one-process run, which passed every check.


# A1 test list: run directories, provenance and the reference loader

Status: approved by DM on 2026-12-01, with the amendments to F4 and F5 that follow from the answers to questions 1 and 3. Step A1 of `docs/plans/haghpanah2013-reproduction.md`. No code is written until DM approves this list and answers the questions in Sec. 4.

A1 is infrastructure, not a published method, so the expected values come from the project's rules and from closed-form cases, not from a spec:
- `.claude/rules/experiments.md` (run directories, provenance, results root, write-once);
- `test/reference/README.md` (reference-file format, `bound`, `excluded`);
- `.claude/rules/tests.md` (no writes inside the repository; `mktempdir()`; `RESULTS_ROOT`).

Every test runs under `mktempdir()`. Tests that need git create a throwaway repository there. Each test is first run against a deliberately wrong expected value to show that it can fail, and the report says so.

## 1. What A1 adds

- `src/runs.jl`:
  - `results_root()`: `RESULTS_ROOT` if set, otherwise `results/` in the repository.
  - `start_run(name, config_path; root)`: reads the config (TOML), creates `<root>/<name>_<UTC timestamp>_<short commit>/`, refuses an existing directory, copies the config into it, and writes the provenance record with the start time.
  - `finish_run(run)`: adds the end time to the provenance record.
  - `write_output(run, filename, data)`: writes one output file into the run directory and refuses to overwrite a file that exists.
  - `run_rng(config)`: the run's random number generator, created from the config's `seed` (Sec. 4, question 2).
- `src/reference.jl`:
  - `load_reference(path)`: reads `test/reference/<bibkey>.toml`, checks every entry's fields against the README format, and returns the entries.
  - `reference_check(entry, result)`: returns pass, fail or excluded, following the README rules for two-sided, `bound = "lower"` and `excluded` entries.
- New dependencies in the main `Project.toml`: the standard libraries TOML, SHA, Dates and Random, plus StableRNGs if question 2 is answered that way. This changes `Project.toml` and `Manifest.toml`; `Pkg.precompile(; workspace=true)` follows.

## 2. Tests: `src/runs.jl` (fast tier, `test/runs.jl`)

| # | Test | Expected | Source |
|---|---|---|---|
| R1 | `results_root()` with `RESULTS_ROOT` set to a temporary directory; `RESULTS_ROOT` set but empty; `start_run` with `root = ""` | that directory; throws; throws, and nothing is created in the working directory (an empty root would put the run there; DM, 2026-12-01) | experiments rule: "The results root is `results/`, unless the `RESULTS_ROOT` environment variable names another directory" |
| R2 | `results_root()` with `RESULTS_ROOT` unset | `<repository>/results` (only the path is checked; nothing is created) | experiments rule, as R1 |
| R3 | `start_run` in a temporary git repository with a known commit, at a fixed injected UTC time | directory name equals `<name>_<timestamp>_<short commit>`, built from the injected time and the commit read with `git rev-parse` in the test | experiments rule: "Each run creates `<results root>/<name>_<UTC timestamp>_<short commit>/`" |
| R4 | `start_run` twice with the same name, time and commit | the second call throws, and the first directory's files are unchanged (byte-compared) | experiments rule: "refuses to write into an existing directory"; `results/` is write-once |
| R5 | `write_output` to a file name that already exists in the run directory | throws; the file is unchanged | experiments rule: "nothing edits or deletes existing ones" |
| R6 | The config copy in the run directory | byte-identical to the input config | experiments rule: "It stores a copy of the config" |
| R7 | Provenance record fields after `start_run` and `finish_run` | all present and non-empty: git commit, dirty flag, whether the commit is on `origin/main` (R18), SHA-256 of `Manifest.toml`, Julia version, thread count, hostname, seed, start time, end time | experiments rule: the provenance list, field by field |
| R8 | Manifest hash in the record | equals SHA-256 of the test repository's `Manifest.toml`, computed in the test with `SHA.sha256` | closed form |
| R9 | Dirty flag in a clean temporary repository; after modifying a tracked file; with the tracked file restored and a new file that is neither committed nor ignored; with only an ignored new file | `false`; `true`; `true`; `false` | experiments rule: "whether the tree was dirty"; an uncommitted new file counts as dirty (DM, 2026-12-01), because a run can load it |
| R10 | Commit in the record | equals `git rev-parse HEAD` of the test repository | closed form |
| R11 | Julia version and thread count in the record | equal `string(VERSION)` and `Threads.nthreads()` of the test process | closed form |
| R12 | Start and end times | valid UTC ISO 8601 timestamps, end ≥ start | experiments rule: "start and end time" |
| R13 | Seed in the record | equals the config's `seed` | experiments rule: the seed is in the config and in the provenance |
| R14 | A config without `seed` | `start_run` throws an error that names the missing key | experiments rule: everything that can change a result is in the config, including the seed |
| R15 | `run_rng(config)` called twice with the same seed | the first 10 draws are identical; a different seed gives different draws | experiments rule: "All randomness comes from an `rng` created from the config seed" |
| R16 | A run outside a git repository, or with `git` unavailable | `start_run` throws an error saying the commit cannot be recorded; it never writes a record without one | experiments rule: every run records its commit |
| R17 | Type stability: `results_root()` and `reference_check` | `@inferred` passes | julia-code rule: "test type stability with `@inferred`" |
| R18 | `on_origin_main` in a temporary repository with a local bare repository as `origin`: HEAD pushed to `origin/main`; a new commit not pushed; a repository with no `origin` | `true`; `false`; `false` | DM, 2026-12-01: only runs from commits on `origin/main` are kept, because squashing a branch orphans the commits its runs recorded. The flag reflects the last fetch, so it can only err towards `false` |

## 3. Tests: `src/reference.jl` (fast tier, `test/reference_loader.jl`)

Synthetic reference files are written under `mktempdir()`; the real `test/reference/` files are only read.

| # | Test | Expected | Source |
|---|---|---|---|
| F1 | A well-formed synthetic file | all entries loaded, every field with the README's name and type | README "Format" |
| F2 | An entry missing a required field (each of `id`, `quantity`, `conditions`, `value`, `unit`, `rtol`, `atol`, `source`, `obtained`, `tolerance_basis` in turn); an entry with a field the README does not define (a misspelt `excluded` would otherwise be ignored and the entry asserted); a field of the wrong type (a string `value`, a negative `atol`) | throws, naming the entry's `id` and the field | README "Format" |
| F3 | Two entries with the same `id` | throws, naming the `id` | README: `id` is what "tests look the value up by" |
| F4 | `obtained` other than `printed`, `digitised` or `derived`; `bound` other than `lower`; `bound = "lower"` with `rtol` ≠ 0; the same, and a negative `atol`, for a `ReferenceEntry` built directly rather than read from a file | throws, naming the entry's `id` and the offending value | README "Format"; README: "an entry with `bound = "lower"` must have `rtol = 0`" |
| F5 | Two-sided entry, criterion $\lvert r - v \rvert \le \mathrm{atol} + \mathrm{rtol}\,\lvert v \rvert$: (i) `rtol = 0`, `atol` > 0; (ii) `atol = 0`, `rtol` > 0; (iii) both > 0. In each case results just inside and just outside the bound, on both sides of $v$; (ii) and (iii) use a negative $v$ as well, so the $\lvert v \rvert$ is exercised | pass inside, fail outside | README: "Two-sided entries: a result passes if …" |
| F6 | `bound = "lower"`: result = value − atol; result slightly below that | pass; fail | README: "The test asserts `result >= value - atol`" |
| F7 | `bound = "lower"`: result far above value | pass | README, as F6 |
| F8 | Entry with `excluded`: any result, including `NaN` | excluded, never pass or fail; the reason string is returned for listing | README: "The tests do not assert it, and they list it with its reason" |
| F9 | The real `test/reference/haghpanah2013.toml` | loads without error; exactly the three `v7-*-pl0.005bar` entries are excluded, each with its reason | the file itself (read only) |
| F10 | `reference_check` with a result of the wrong kind (a string, a vector) | throws, naming the entry | julia-code rule: validate inputs at the public boundary |

## 4. Questions for DM before coding

**Answered (DM, 2026-11-30): all four as recommended.** Questions 1 and 3 change what the reference files mean, so the rules also belong in `test/reference/README.md`, which only DM edits: the two-sided criterion of (a), and that an entry with `bound = "lower"` must have `rtol = 0`.

1. **Two-sided criterion.** `test/reference/README.md` gives `rtol` and `atol` but not how they combine. Options: (a) $|r - v| \le \mathrm{atol} + \mathrm{rtol}\,|v|$, relative to the published value only; (b) Julia's `isapprox` rule, $|r - v| \le \max(\mathrm{atol}, \mathrm{rtol}\max(|r|, |v|))$, which also scales with the model's result. Recommendation: (a), since the tolerance describes how well the published value is known. Every entry so far has `rtol = 0`, so both give the same result today. The README is DM's to amend.
2. **Random number generator.** `StableRNGs.StableRNG(seed)` gives the same stream on every Julia version, which keeps runs reproducible across upgrades; it would move from a test-only to a main dependency. The alternative, `Random.Xoshiro(seed)`, needs no dependency but its stream may change between Julia versions. Recommendation: StableRNG.
3. **`bound = "lower"` with a non-zero `rtol`.** The README rule uses `atol` only. Options: reject such entries in the loader (F4), or ignore `rtol` for them. Recommendation: reject, so that an entry cannot silently carry a tolerance the test does not apply.
4. **Timestamp format in directory names.** Recommendation: `yyyymmddTHHMMSSZ` (UTC, no separators that are awkward on file systems), for example `x1_breakthrough_20261201T093000Z_8e932be`.

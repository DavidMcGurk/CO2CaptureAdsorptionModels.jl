#!/bin/bash
# Fast-check gate for Claude Code, registered in .claude/settings.json.
# Written for the bash 3.2 and BSD tools that macOS ships.
#
#   mark   UserPromptSubmit: record the state of the code and of the protected
#          folders at the start of the turn.
#   gate   Stop: (1) report files in test/reference/, docs/papers/ or results/ that
#          changed during the turn; (2) if src/, test/, ext/, experiments/,
#          Project.toml or Manifest.toml changed, run the fast test tier before
#          Claude may finish.
#
# Exit codes from `gate`:
#   0  nothing to report, or the tests pass
#   2  Claude must keep working: the tests fail or ran out of time, or protected
#      files changed. The reason goes to Claude on stderr.
#   1  the turn ends and you see a one-line warning: tests still failing after
#      MAX_BLOCKS forced retries or with no further change, tests out of time twice,
#      julia not found, or protected files left changed
#
# Environment: SKIP_FAST_CHECKS=1 switches the gate off. FAST_CHECKS_JULIA overrides
# the julia binary. FAST_CHECKS_TIMEOUT is the time allowed for the tests in seconds;
# keep it below the Stop hook timeout in settings.json, because Claude Code cancels a
# hook that reaches that timeout and discards its result. FAST_CHECKS_CONCURRENCY is the
# number of fast-tier groups (test/groups.jl) run at once, 3 by default; each group runs
# in its own Julia process, with one BLAS thread. Without test/groups.jl, the tier runs
# in one process.
#
# Scenario tests: bash .claude/hooks/test-fast-checks.sh

MAX_BLOCKS=3
TAIL_LINES=80
TAIL_BYTES=6000
TIMEOUT="${FAST_CHECKS_TIMEOUT:-840}"
case "$TIMEOUT" in '' | *[!0-9]*) TIMEOUT=840 ;; esac
CONCURRENCY="${FAST_CHECKS_CONCURRENCY:-3}"
case "$CONCURRENCY" in '' | *[!0-9]* | 0) CONCURRENCY=3 ;; esac

[ -t 0 ] || cat >/dev/null
[ -n "${SKIP_FAST_CHECKS:-}" ] && exit 0

ROOT="${CLAUDE_PROJECT_DIR:-$(cd "$(dirname "$0")/../.." && pwd)}"
CACHE="$ROOT/.claude/.cache"
LOG="$CACHE/fast-checks.log"
cd "$ROOT" || exit 0

fingerprint() {
  {
    find src test ext experiments -type f -exec cksum {} + 2>/dev/null
    cksum Project.toml Manifest.toml 2>/dev/null
  } | LC_ALL=C sort | cksum | cut -d' ' -f1
}

# test/reference/ is small, so every file is checksummed. docs/papers/ and results/
# can be large, so only their file lists are kept and changes are found by mtime.
reference_state() {
  find test/reference -type f ! -name .DS_Store -exec cksum {} + 2>/dev/null | LC_ALL=C sort
}

kept_files() {
  find docs/papers results -type f ! -name .DS_Store 2>/dev/null | LC_ALL=C sort
}

protected_changes() {
  [ -f "$CACHE/ref-start" ] && [ -f "$CACHE/kept-start" ] && [ -f "$CACHE/turn-stamp" ] || return 0
  reference_state > "$CACHE/ref-now"
  kept_files > "$CACHE/kept-now"
  LC_ALL=C comm -3 "$CACHE/ref-start" "$CACHE/ref-now" | tr -d '\t' | cut -d' ' -f3- | LC_ALL=C sort -u |
    while IFS= read -r path; do
      if [ ! -e "$path" ]; then
        echo "  deleted:  $path"
      elif cut -d' ' -f3- "$CACHE/ref-start" | grep -qFx -- "$path"; then
        echo "  modified: $path"
      else
        echo "  added:    $path"
      fi
    done
  LC_ALL=C comm -23 "$CACHE/kept-start" "$CACHE/kept-now" | sed 's/^/  deleted:  /'
  find docs/papers results -type f ! -name .DS_Store -newer "$CACHE/turn-stamp" 2>/dev/null | LC_ALL=C sort |
    LC_ALL=C comm -12 - "$CACHE/kept-start" | sed 's/^/  modified: /'
}

saved() {
  cat "$CACHE/$1" 2>/dev/null
}

find_julia() {
  if [ -n "${FAST_CHECKS_JULIA:-}" ]; then
    echo "$FAST_CHECKS_JULIA"
    return
  fi
  command -v julia 2>/dev/null && return
  for candidate in "$HOME/.juliaup/bin/julia" /opt/homebrew/bin/julia /usr/local/bin/julia; do
    if [ -x "$candidate" ]; then
      echo "$candidate"
      return
    fi
  done
}

# The groups of the fast tier in test/groups.jl, separated by spaces; empty if the file is
# absent or lists none.
fast_groups() {
  sed -n 's/^    "\([A-Za-z0-9_]*\)" => \[$/\1/p' test/groups.jl 2>/dev/null | tr '\n' ' '
}

# Starts the tests of group $1 (empty: the whole tier in one process) with output to $2,
# in its own process group, so that a run past the deadline can be stopped together with
# the test process that Pkg.test() starts. Sets `started` to its pid.
start_tests() {
  set -m
  if [ -n "$1" ]; then
    OPENBLAS_NUM_THREADS=1 "$julia_bin" --startup-file=no --project="$ROOT" \
      -e "using Pkg; Pkg.test(; test_args = [\"group=$1\"])" >"$2" 2>&1 </dev/null &
  else
    "$julia_bin" --startup-file=no --project="$ROOT" -e 'using Pkg; Pkg.test()' >"$2" 2>&1 </dev/null &
  fi
  started=$!
  set +m
}

# Signals every running process group; `running` holds pid:group entries.
signal_running() {
  for entry in $running; do kill "-$1" -- "-${entry%%:*}" 2>/dev/null; done
}

# Runs the groups, at most CONCURRENCY at once, until all have ended or TIMEOUT has passed.
# Sets `failed` to the groups that failed, `timed_out` to 1 and `stopped` to the groups
# still running if the deadline passed, and `tail_log` to the log whose end is shown.
# Returns 0 only if every group passed.
run_fast_tests() {
  timed_out=0
  failed=""
  stopped=""
  running=""
  SECONDS=0
  rm -f "$CACHE"/fast-checks-*.log
  groups=$(fast_groups)
  queue=${groups:--}
  trap 'signal_running TERM; exit 1' TERM INT HUP
  while :; do
    set -- $running
    count=$#
    while [ -n "$queue" ] && [ "$count" -lt "$CONCURRENCY" ]; do
      set -- $queue
      name=$1
      shift
      queue="$*"
      if [ "$name" = - ]; then
        start_tests "" "$LOG"
      else
        start_tests "$name" "$CACHE/fast-checks-$name.log"
      fi
      running="$running $started:$name"
      count=$((count + 1))
    done
    still=""
    for entry in $running; do
      if kill -0 "${entry%%:*}" 2>/dev/null; then
        still="$still $entry"
      else
        wait "${entry%%:*}" 2>/dev/null || failed="$failed ${entry#*:}"
      fi
    done
    running=$still
    [ -z "$running" ] && [ -z "$queue" ] && break
    if [ "$SECONDS" -ge "$TIMEOUT" ]; then
      timed_out=1
      for entry in $running; do stopped="$stopped ${entry#*:}"; done
      signal_running TERM
      sleep 2
      signal_running KILL
      for entry in $running; do wait "${entry%%:*}" 2>/dev/null; done
      break
    fi
    sleep 1
  done
  tail_log="$LOG"
  if [ -n "$groups" ]; then
    # One log of every group in order, and one of the groups to show the end of.
    tail_log="$CACHE/fast-checks-shown.log"
    : >"$LOG"
    : >"$tail_log"
    for name in $groups; do
      [ -f "$CACHE/fast-checks-$name.log" ] || continue
      { echo "=== fast-tier group $name"; cat "$CACHE/fast-checks-$name.log"; } >>"$LOG"
      case " $failed $stopped " in
        *" $name "*) { echo "=== fast-tier group $name"; cat "$CACHE/fast-checks-$name.log"; } >>"$tail_log" ;;
      esac
    done
  fi
  failed=$(echo $failed)
  stopped=$(echo $stopped)
  [ -z "$failed" ] && [ "$timed_out" = 0 ]
}

log_tail() {
  if [ "$(($(wc -c <"$tail_log")))" -gt "$TAIL_BYTES" ]; then
    tail -c "$TAIL_BYTES" "$tail_log" | LC_ALL=C sed 1d
  else
    cat "$tail_log"
  fi | tail -n "$TAIL_LINES" | LC_ALL=C tr -d '\000-\010\013-\037\177'
}

# The command whose output ends the failure report: the failing groups' (test/groups.jl)
# or the whole tier's.
failed_command() {
  if [ -n "$groups" ]; then
    echo "julia --project -e 'using Pkg; Pkg.test(; test_args = [\"group=<name>\"])' for the failing groups: $failed"
  else
    echo "julia --project -e 'using Pkg; Pkg.test()'"
  fi
}

# Claude Code treats a Stop hook that exits 2 with nothing on stdout and a
# missing-file message on stderr ("No such file or directory") as a non-blocking
# error, and test output often contains such messages. The line on stdout keeps
# the block.
block() {
  echo "fast-checks: stop blocked, reason on stderr"
  printf '%s\n' "$1" >&2
  exit 2
}

# Claude Code shows you only the first line of stderr, so warnings are one line.
warn() {
  echo "fast-checks: $1${pending:+ Also: $pending}" >&2
  exit 1
}

finish() {
  [ -z "$pending" ] && exit 0
  echo "fast-checks: $pending" >&2
  exit 1
}

case "${1:-}" in
  mark)
    mkdir -p "$CACHE"
    fingerprint > "$CACHE/turn-start"
    reference_state > "$CACHE/ref-start"
    kept_files > "$CACHE/kept-start"
    touch "$CACHE/turn-stamp"
    echo 0 > "$CACHE/blocks"
    echo 0 > "$CACHE/timeouts"
    : > "$CACHE/last-fail"
    : > "$CACHE/protected-reported"
    ;;

  gate)
    pending=""
    changes=$(protected_changes)
    if [ -n "$changes" ]; then
      signature=$(echo "$changes" | cksum | cut -d' ' -f1)
      if [ "$signature" != "$(saved protected-reported)" ]; then
        echo "$signature" > "$CACHE/protected-reported"
        block "Files in folders you must not change (test/reference/, docs/papers/, results/) changed during this turn:
$changes
If a command or script you ran did this, undo it now: restore tracked files with 'git checkout -- <path>', remove files you added, and tell the user what happened. Files under docs/papers/ and results/ are not in git: if you cannot restore one exactly, say which. If you did not cause these changes (the user may have edited the files, or an earlier run may still be writing), say so in your reply and carry on."
      fi
      pending="protected files changed during this turn and are still changed: $(echo "$changes" | sed 's/^ *//; s/:  */: /' | tr '\n' ';' | sed 's/;$//; s/;/; /g')"
    fi

    [ -f Project.toml ] && [ -f test/runtests.jl ] || finish
    now=$(fingerprint)
    [ "$now" = "$(saved turn-start)" ] && finish
    [ "$now" = "$(saved last-pass)" ] && finish
    if [ "$now" = "$(saved last-fail)" ]; then
      warn "fast tests are FAILING and Claude stopped without changing the code again. This turn's changes are not verified."
    fi

    julia_bin=$(find_julia)
    [ -n "$julia_bin" ] || warn "julia not found, so the fast tests were NOT run. Set FAST_CHECKS_JULIA to its path."

    mkdir -p "$CACHE"
    if run_fast_tests; then
      echo "$now" > "$CACHE/last-pass"
      finish
    fi

    if [ "$timed_out" = 1 ]; then
      timeouts=$(($(saved timeouts) + 1))
      echo "$timeouts" > "$CACHE/timeouts"
      if [ "$timeouts" -gt 1 ]; then
        warn "fast tests did NOT finish within $TIMEOUT s twice in this turn. This turn's changes are not verified."
      fi
      block "The fast tests did not finish within $TIMEOUT s and were stopped, so this turn's changes are not verified yet. The usual cause is package precompilation after a dependency change. Run julia --project -e 'using Pkg; Pkg.instantiate(; workspace=true); Pkg.precompile(; workspace=true)' until it completes, then finish again so that the tests rerun. If the tests themselves are slow, report which ones; do not remove, skip or shrink a test to get under the limit. Full log: .claude/.cache/fast-checks.log
--- end of the log${stopped:+ of the groups still running ($stopped)}
$(log_tail)"
    fi

    echo "$now" > "$CACHE/last-fail"
    blocks=$(($(saved blocks) + 1))
    echo "$blocks" > "$CACHE/blocks"
    if [ "$blocks" -gt "$MAX_BLOCKS" ]; then
      warn "fast tests still FAILING after $MAX_BLOCKS forced retries. This turn's changes are not verified."
    fi
    block "Fast tests failed (forced retry $blocks of $MAX_BLOCKS). Fix the code. If you cannot do that without weakening a test, stop and report the failure and your diagnosis. Full log: .claude/.cache/fast-checks.log
--- end of: $(failed_command)
$(log_tail)"
    ;;
esac
exit 0

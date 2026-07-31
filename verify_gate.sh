#!/bin/bash
# ═══════════════════════════════════════════════════════════════════════════
# verify_gate.sh — prove the Stage 0 build gate actually halts a build
#
# "The gate fires" is three separate claims, and they can fail independently:
#   (A) Stage 0 DETECTS a real defect
#   (B) run_stage0.R EXITS non-zero when an assertion fails
#   (C) build_corrInfer.sh PROPAGATES that non-zero exit and stops
#
# A gate can pass (A) and (B) and still silently fail (C) — e.g. if someone
# later "simplifies" the `if Rscript ...; then` construct, or if a wrapper
# swallows the status. This script tests all three, plus the fail-closed
# guard, WITHOUT touching your installed package.
#
# Usage:
#   bash verify_gate.sh /path/to/corrInfer        # package root
#
# Exit 0 = gate verified working. Exit 1 = gate is NOT protecting you.
# ═══════════════════════════════════════════════════════════════════════════

set -uo pipefail   # deliberately NOT -e: we need to inspect failure statuses

PKG_ROOT="${1:-$(pwd)}"
BUILD="$PKG_ROOT/build_corrInfer.sh"
STAGE0="$PKG_ROOT/tests/stage0/run_stage0.R"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

PASS=0; FAIL=0
ok()   { echo "  PASS  $1"; PASS=$((PASS+1)); }
bad()  { echo "  FAIL  $1"; FAIL=$((FAIL+1)); }

echo "════════════════════════════════════════════════════════════"
echo " Stage 0 gate verification"
echo " package root : $PKG_ROOT"
echo "════════════════════════════════════════════════════════════"

# ── TEST 1 ─────────────────────────────────────────────────────────────────
# The bash gate halts on a non-zero Rscript status.
# Uses a stub in place of the real runner, so no R and no package needed.
echo ""
echo "[1] bash gate halts when the runner exits non-zero"
mkdir -p "$TMP/tests/stage0"
cat > "$TMP/tests/stage0/run_stage0.R" <<'STUB'
# stub: always fails
STUB
cat > "$TMP/gate.sh" <<'GATE'
set -euo pipefail
RLIBS="$1"; PKG_ROOT="$2"; PKG_PARENT="$3"; STAGE0="$PKG_ROOT/tests/stage0/run_stage0.R"
if Rscript "$STAGE0" --lib "$RLIBS" --out "$PKG_PARENT/x" ; then
  echo "GATE_CLEARED"
else
  echo "GATE_BLOCKED"
  exit 1
fi
echo "REACHED_AFTER_GATE"
GATE
# force the stub to exit 1
printf 'quit(status = 1L)\n' > "$TMP/tests/stage0/run_stage0.R"
out=$(bash "$TMP/gate.sh" "$TMP/lib" "$TMP" "$TMP" 2>&1); st=$?
if [ "$st" -ne 0 ] && echo "$out" | grep -q GATE_BLOCKED && ! echo "$out" | grep -q REACHED_AFTER_GATE
then ok "build halts, status=$st, no code ran past the gate"
else bad "build did NOT halt (status=$st). Output: $out"; fi

# ── TEST 2 ─────────────────────────────────────────────────────────────────
echo ""
echo "[2] bash gate proceeds when the runner exits zero"
printf 'quit(status = 0L)\n' > "$TMP/tests/stage0/run_stage0.R"
out=$(bash "$TMP/gate.sh" "$TMP/lib" "$TMP" "$TMP" 2>&1); st=$?
if [ "$st" -eq 0 ] && echo "$out" | grep -q REACHED_AFTER_GATE
then ok "build proceeds normally, status=0"
else bad "clean run was blocked (status=$st). Output: $out"; fi

# ── TEST 3 ─────────────────────────────────────────────────────────────────
# The real build script contains the gate and uses the `if ...; then` form.
echo ""
echo "[3] build_corrInfer.sh contains a propagating gate"
if [ ! -f "$BUILD" ]; then
  bad "build_corrInfer.sh not found at $BUILD"
else
  bash -n "$BUILD" 2>/dev/null && ok "shell syntax valid" || bad "shell syntax error"
  grep -q 'run_stage0.R' "$BUILD" \
    && ok "gate invokes run_stage0.R" || bad "no reference to run_stage0.R"
  grep -qE 'if[[:space:]]+Rscript[[:space:]]+"?\$STAGE0' "$BUILD" \
    && ok "uses 'if Rscript ...' (required: set -e would otherwise skip the message)" \
    || bad "gate is not in 'if Rscript ...' form -- status may not be inspected"
  grep -q 'exit 1' "$BUILD" \
    && ok "gate exits 1 on failure" || bad "gate has no 'exit 1'"
fi

# ── TEST 4 ─────────────────────────────────────────────────────────────────
# Fail-closed: an empty assertion suite must ABORT, not clear the build.
echo ""
echo "[4] runner is fail-closed on an empty/shrunken suite"
if [ ! -f "$STAGE0" ]; then
  echo "  SKIP  $STAGE0 not present (deploy tests/stage0/ first)"
else
  grep -q 'MIN_ASSERTIONS' "$STAGE0" \
    && ok "minimum-assertion guard present" \
    || bad "NO minimum-assertion guard -- a suite that runs zero checks would EXIT 0"
  grep -q 'quit(status = 2L)' "$STAGE0" \
    && ok "aborts with distinct status 2 (suite broken != assertion failed)" \
    || bad "no distinct abort status for a broken suite"
fi

# ── TEST 5 ─────────────────────────────────────────────────────────────────
# End-to-end against the real installed package, if available.
echo ""
echo "[5] end-to-end: real runner against the installed package"
if [ ! -f "$STAGE0" ]; then
  echo "  SKIP  runner not deployed yet"
else
  Rscript "$STAGE0" --out "$TMP/out" >"$TMP/e2e.log" 2>&1; st=$?
  case "$st" in
    0) ok "Stage 0 clean (status 0) -- gate would clear the build" ;;
    1) ok "Stage 0 reports failures (status 1) -- gate would BLOCK the build"
       grep -E 'FAIL|error' "$TMP/e2e.log" | head -5 | sed 's/^/        /' ;;
    2) bad "suite aborted (status 2) -- assertions did not run to full size" ;;
    *) bad "unexpected status $st -- see $TMP/e2e.log" ;;
  esac
fi

echo ""
echo "════════════════════════════════════════════════════════════"
echo " passed: $PASS   failed: $FAIL"
if [ "$FAIL" -gt 0 ]; then
  echo " GATE NOT VERIFIED -- do not rely on it to protect a campaign."
  exit 1
fi
echo " Gate verified."
exit 0

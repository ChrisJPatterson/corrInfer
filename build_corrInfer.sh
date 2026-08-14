#!/bin/bash
# build_corrInfer.sh
#
# Rebuilds and reinstalls the corrInfer package on LONI after copying updated
# source files into corrInfer/R/. Run this from the corrInfer package root
# (i.e. /ifs/loni/faculty/thompson/four_d/cpatterson/corrInfer).
#
# Usage:
#   cd /ifs/loni/faculty/thompson/four_d/cpatterson/corrInfer
#   bash build_corrInfer.sh [version] [date]
#
# If [version] is omitted, defaults to 0.31.14 (the version this script was
# generated alongside). Pass an explicit version to override, e.g.:
#   bash build_corrInfer.sh 0.31.15
#
# [date] sets DESCRIPTION's Date: field (YYYY-MM-DD). Defaults to today in the
# machine's LOCAL timezone -- deliberately not UTC, which is +7/+8h ahead of
# Pacific and would stamp tomorrow's date on any build run after 5pm.
# Pass it explicitly only to reproduce a historical build.

set -euo pipefail

SKIP_STAGE0=0
ARGS=()
for a in "$@"; do
  case "$a" in
    --skip-stage0) SKIP_STAGE0=1 ;;
    *)             ARGS+=("$a")  ;;
  esac
done
set -- "${ARGS[@]:-}"

# The default is READ FROM DESCRIPTION, not hardcoded.
#   A literal default is a constant that must be hand-edited every release, and
#   the one that was here (0.31.14) went 28 versions stale before anyone tried
#   to run the script without an argument. The downgrade guard below caught it
#   -- fail-closed, as designed -- but a guard firing on every no-argument
#   invocation is a guard that will eventually be worked around rather than
#   heeded. Reading DESCRIPTION removes the staleness at its source.
#   Explicitly passing a version still overrides, and the guard still applies to
#   it, so the protection against a genuine downgrade is unchanged.
PKG_ROOT="$(pwd)"
DESC_VERSION="$(awk '/^Version:/{print $2; exit}' "$PKG_ROOT/DESCRIPTION" 2>/dev/null || true)"
VERSION="${1:-${DESC_VERSION:-}}"
if [ -z "$VERSION" ]; then
  echo "ERROR: no version given and DESCRIPTION has no Version: field." >&2
  echo "       Pass one explicitly:  bash build_corrInfer.sh <version>" >&2
  exit 1
fi
BUILD_DATE="${2:-$(date +%F)}"
PKG_PARENT="$(dirname "$PKG_ROOT")"
RLIBS="/ifs/loni/faculty/thompson/four_d/cpatterson/Rlibs"

echo "──────────────────────────────────────────────────────"
echo " corrInfer build/install"
echo "──────────────────────────────────────────────────────"
echo " Package root : $PKG_ROOT"
echo " Version      : $VERSION"
echo " Date         : $BUILD_DATE"
echo " Install to   : $RLIBS"
echo "──────────────────────────────────────────────────────"

# 1. Bump DESCRIPTION's Version field
if [ ! -f "$PKG_ROOT/DESCRIPTION" ]; then
  echo "ERROR: DESCRIPTION not found in $PKG_ROOT -- are you in the package root?"
  exit 1
fi

#    GUARD: refuse to move the version backwards.
#    The sed below is unconditional, so invoking this script with no argument
#    once the built-in default has gone stale would SILENTLY downgrade
#    DESCRIPTION -- installing one version's number alongside another
#    version's code. Stage 0 reports stamp corrInfer_version onto every row,
#    so that would corrupt provenance on every downstream artifact.
#    Uses `sort -V` (version sort), not lexical: 0.31.9 < 0.31.10.
#    NB: awk, not `grep | awk`. grep exits 1 when it matches nothing, and
#    under `set -euo pipefail` a failing command substitution aborts the
#    script instantly -- which made the "no Version: field" warning below
#    unreachable. awk exits 0 on no match, so the branch can actually run.
CURRENT_VERSION="$(awk '/^Version:/{print $2; exit}' "$PKG_ROOT/DESCRIPTION")"
if [ -z "$CURRENT_VERSION" ]; then
  echo "WARNING: DESCRIPTION has no Version: field -- cannot check for downgrade."
elif [ "$CURRENT_VERSION" != "$VERSION" ]; then
  NEWEST="$(printf '%s\n%s\n' "$CURRENT_VERSION" "$VERSION" | sort -V | tail -1)"
  if [ "$NEWEST" != "$VERSION" ]; then
    echo ""
    echo "══════════════════════════════════════════════════════"
    echo " REFUSING TO DOWNGRADE"
    echo "══════════════════════════════════════════════════════"
    echo " DESCRIPTION currently : $CURRENT_VERSION"
    echo " This build would set  : $VERSION"
    echo ""
    echo " Since 0.31.42 the default is read from DESCRIPTION, so reaching"
    echo " this message means a version was passed explicitly and it is OLDER"
    echo " than DESCRIPTION. That is a real downgrade, not a stale default."
    echo " Re-run with no argument to build what DESCRIPTION says:"
    echo "     bash build_corrInfer.sh"
    echo ""
    echo " Nothing has been modified."
    exit 1
  fi
fi

#    Update Version AND Date together.
#
#    Why Date needs to be here: R CMD build regenerates Packaged:, Author: and
#    NeedsCompilation: when it makes the tarball, but it does NOT touch Date:.
#    So a stale Date: passes straight through into the installed package.
#    Verified 2026-07-31: Rlibs/corrInfer/DESCRIPTION carried
#    "Date: 2026-06-10" alongside "Packaged: 2026-07-31 ... ; cpatterson"
#    -- i.e. a six-week-old date stamped on a same-day build. Having some
#    provenance fields self-update and others silently not is worse than
#    having none of them do, because the wrong one still looks authoritative.
#
#    Explicit .prev copy (not the sed .bak) is the restore point: the second
#    sed -i.bak would otherwise overwrite .bak with the half-edited file.
cp "$PKG_ROOT/DESCRIPTION" "$PKG_ROOT/.DESCRIPTION.prev"

sed -i.bak "s/^Version:.*/Version: $VERSION/" "$PKG_ROOT/DESCRIPTION"
if grep -q '^Date:' "$PKG_ROOT/DESCRIPTION"; then
  sed -i.bak "s/^Date:.*/Date: $BUILD_DATE/" "$PKG_ROOT/DESCRIPTION"
else
  sed -i.bak "/^Version:/a Date: $BUILD_DATE" "$PKG_ROOT/DESCRIPTION"
fi

#    VERIFY before discarding the restore point. sed exits 0 when its pattern
#    matches nothing, so "the command succeeded" does not mean "the field
#    changed" -- the same failure mode as a file copied but never rebuilt.
NEW_VERSION="$(awk '/^Version:/{print $2; exit}' "$PKG_ROOT/DESCRIPTION")"
NEW_DATE="$(awk '/^Date:/{print $2; exit}'    "$PKG_ROOT/DESCRIPTION")"
if [ "$NEW_VERSION" != "$VERSION" ] || [ "$NEW_DATE" != "$BUILD_DATE" ]; then
  echo ""
  echo "ERROR: DESCRIPTION edit did not apply as expected -- restoring original."
  echo "  Version : wanted '$VERSION',    got '${NEW_VERSION:-<absent>}'"
  echo "  Date    : wanted '$BUILD_DATE', got '${NEW_DATE:-<absent>}'"
  mv "$PKG_ROOT/.DESCRIPTION.prev" "$PKG_ROOT/DESCRIPTION"
  rm -f "$PKG_ROOT/DESCRIPTION.bak"
  exit 1
fi

#    Clean up. sed -i.bak used to leave DESCRIPTION.bak in the package root on
#    every build; it showed up untracked in git status and was one `git add .`
#    away from being committed as a second, stale DESCRIPTION.
rm -f "$PKG_ROOT/.DESCRIPTION.prev" "$PKG_ROOT/DESCRIPTION.bak"

echo "Updated DESCRIPTION:"
grep -E '^(Version|Date):' "$PKG_ROOT/DESCRIPTION"

# 2. Build the source tarball from the parent directory
cd "$PKG_PARENT"
echo ""
echo "Building tarball..."
R CMD build "$(basename "$PKG_ROOT")" --no-build-vignettes --no-manual

TARBALL="corrInfer_${VERSION}.tar.gz"
if [ ! -f "$TARBALL" ]; then
  echo "ERROR: expected $TARBALL not found after build -- check R CMD build output above."
  exit 1
fi
echo "Built: $PKG_PARENT/$TARBALL"

# 3. Install into the personal library (avoids needing IT/admin access to
#    the site-library -- see corrInfer/R/../.. notes from the LONI install
#    workaround established earlier in this project)
echo ""
echo "Installing to $RLIBS ..."
R CMD INSTALL --library="$RLIBS" "$TARBALL"

# 4. Verify
echo ""
echo "Verifying install..."
Rscript -e "
library(corrInfer)
cat('version:', as.character(packageVersion(\"corrInfer\")), '\n')
cat('path   :', find.package('corrInfer'), '\n')
"

# 5. Stage 0 reference check -- GATES the build
#    Runs against the just-installed package (never sourced R/ files) and
#    exits non-zero on any failed assertion. A package that fails Stage 0 is
#    installed but must not be used for a simulation campaign.
STAGE0="$PKG_ROOT/tests/stage0/run_stage0.R"
if [ "$SKIP_STAGE0" -eq 1 ]; then
  echo ""
  echo "Stage 0 SKIPPED (--skip-stage0). Do not launch a campaign from this build."
elif [ ! -f "$STAGE0" ]; then
  echo ""
  echo "WARNING: $STAGE0 not found -- Stage 0 gate did not run."
  echo "         Install tests/stage0/ before relying on this build."
else
  echo ""
  echo "──────────────────────────────────────────────────────"
  echo " Stage 0 reference check"
  echo "──────────────────────────────────────────────────────"
  cd "$PKG_ROOT"
  if Rscript "$STAGE0" --lib "$RLIBS" \
       --out "$PKG_PARENT/corrInferMC/results/stage0"; then
    echo ""
    echo "Stage 0 clean -- build cleared for campaign use."
  else
    echo ""
    echo "══════════════════════════════════════════════════════"
    echo " BUILD GATE FAILED: Stage 0 assertions did not pass."
    echo "══════════════════════════════════════════════════════"
    echo " corrInfer $VERSION IS installed at $RLIBS, but at least one"
    echo " estimator disagrees with its reference value. Do NOT submit a"
    echo " Phase P array from this build."
    echo ""
    echo " See: $PKG_PARENT/corrInferMC/results/stage0/stage0_report_latest.tsv"
    exit 1
  fi
fi

echo ""
echo "Done. If the version/path above don't match what you expect, check:"
echo "  1. run_cell.R's .libPaths() call -- personal Rlibs must come BEFORE"
echo "     the site-library, or an old install there will shadow this one."
echo "  2. Whether R_LIBS_USER in your .bashrc points somewhere different"
echo "     than $RLIBS."

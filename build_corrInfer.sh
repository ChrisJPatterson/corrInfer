#!/bin/bash
# build_corrInfer.sh
#
# Rebuilds and reinstalls the corrInfer package on LONI after copying updated
# source files into corrInfer/R/. Run this from the corrInfer package root
# (i.e. /ifs/loni/faculty/thompson/four_d/cpatterson/corrInfer).
#
# Usage:
#   cd /ifs/loni/faculty/thompson/four_d/cpatterson/corrInfer
#   bash build_corrInfer.sh [version]
#
# If [version] is omitted, defaults to 0.31.14 (the version this script was
# generated alongside). Pass an explicit version to override, e.g.:
#   bash build_corrInfer.sh 0.31.14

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

VERSION="${1:-0.31.14}"
PKG_ROOT="$(pwd)"
PKG_PARENT="$(dirname "$PKG_ROOT")"
RLIBS="/ifs/loni/faculty/thompson/four_d/cpatterson/Rlibs"

echo "──────────────────────────────────────────────────────"
echo " corrInfer build/install"
echo "──────────────────────────────────────────────────────"
echo " Package root : $PKG_ROOT"
echo " Version      : $VERSION"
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
CURRENT_VERSION="$(grep -m1 '^Version:' "$PKG_ROOT/DESCRIPTION" | awk '{print $2}')"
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
    echo " The script's built-in default has gone stale. Either pass the"
    echo " version explicitly:"
    echo "     bash build_corrInfer.sh <version>"
    echo " or update the default on the VERSION= line of this script."
    echo ""
    echo " Nothing has been modified."
    exit 1
  fi
fi

sed -i.bak "s/^Version:.*/Version: $VERSION/" "$PKG_ROOT/DESCRIPTION"
echo "Updated DESCRIPTION:"
grep "^Version:" "$PKG_ROOT/DESCRIPTION"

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

#!/bin/bash
# test_all.sh -- issue #22: compile every OREM test suite with Intel
# ifx (Linux) and run them all. Manual/local fallback only as of the
# fpm packaging migration (CLAUDE.md architecture section 5) --
# .github/workflows/ci.yml now uses `fpm build`/`fpm test` instead,
# since this script's ../KSROP/src/*.F references assume a sibling
# KSROP checkout that a CI runner doesn't have (fpm resolves it as a
# real git dependency instead). Prefer `fpm test --compiler ifx
# --flag "-heap-arrays"` unless you specifically need this script
# (e.g. no fpm installed locally). Exits nonzero on the first compile
# or test failure (set -e).
#
# ifx, not gfortran: this script hardcodes the ifx invocation and the
# ../KSROP/src/*.F sibling-checkout paths above -- it was never
# updated to take a compiler/source-layout argument. gfortran itself
# is NOT a portability blocker: #28 fixed the real gfortran issues
# (implicit-typed array dimensions, an implicit-typing mismatch in
# ga.F) and CI now runs a full green gfortran matrix job via
# `fpm build/test --compiler gfortran` alongside ifx. Use that if you
# want a gfortran run -- this script would need the same source-path
# rework fpm already did, not a compiler swap, to follow suit.
#
# input/example_multi.tle.txt (94597-entry catalog, 13 MB) is
# deliberately gitignored -- test_tle_evolution.F's T42-T50 skip
# gracefully when it's absent (e.g. in CI); run this script with the
# full catalog present locally for that additional coverage.
set -e

ulimit -s unlimited 2>/dev/null || true

echo "=== Compiling ==="
ifx -heap-arrays test/test_propagate_ks.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F -o test_propagate_ks.exe
ifx -heap-arrays test/test_tle_evolution.F src/tle_evolution.F ../KSROP/src/TLEread.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F -o test_tle_evolution.exe
ifx -heap-arrays test/test_zone_select.F src/zone_select.F src/tle_evolution.F ../KSROP/src/TLEread.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F -o test_zone_select.exe
ifx -heap-arrays src/orem_opts.F test/test_ga.F src/ga.F src/rsm.F src/tle_evolution.F src/zone_select.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F ../KSROP/src/TLEread.F -o test_ga.exe
ifx -heap-arrays src/orem_opts.F test/test_rsm.F src/rsm.F src/tle_evolution.F src/zone_select.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F ../KSROP/src/TLEread.F src/ga.F -o test_rsm.exe
ifx -heap-arrays src/orem_opts.F test/test_orem.F src/orem.F src/report.F src/rsm.F src/ga.F src/tle_evolution.F src/tle_filter.F src/zone_select.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F ../KSROP/src/TLEread.F -o test_orem.exe
ifx -heap-arrays src/orem_opts.F test/test_reentry.F src/orem.F src/rsm.F src/ga.F src/tle_evolution.F src/tle_filter.F src/zone_select.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F ../KSROP/src/TLEread.F -o test_reentry.exe
ifx -heap-arrays src/orem_opts.F test/test_e2e.F src/orem.F src/rsm.F src/ga.F src/tle_evolution.F src/tle_filter.F src/zone_select.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F ../KSROP/src/TLEread.F -o test_e2e.exe
ifx -heap-arrays src/orem_opts.F test/test_gmat.F src/rsm.F src/tle_evolution.F src/zone_select.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F ../KSROP/src/TLEread.F src/ga.F -o test_gmat.exe
ifx -heap-arrays src/orem_opts.F test/test_sw.F src/swx.F src/orem.F src/report.F src/rsm.F src/ga.F src/tle_evolution.F src/tle_filter.F src/zone_select.F src/propagate_ks.F ../KSROP/src/Subrouts.F ../KSROP/src/TLEread.F ../KSROP/src/Legendre.F -o test_sw.exe
ifx -heap-arrays test/test_tle_filter.F src/tle_filter.F src/zone_select.F src/tle_evolution.F ../KSROP/src/TLEread.F ../KSROP/src/Subrouts.F ../KSROP/src/Legendre.F -o test_tle_filter.exe

echo "=== Running ==="
fail=0
for exe in test_propagate_ks test_tle_evolution test_zone_select test_ga \
           test_rsm test_orem test_reentry test_e2e test_gmat test_sw \
           test_tle_filter; do
   echo "--- $exe ---"
   if ! "./${exe}.exe"; then
      echo "*** $exe FAILED ***"
      fail=1
   fi
done

if [ "$fail" -ne 0 ]; then
   echo "=== SOME SUITES FAILED ==="
   exit 1
fi

echo "=== ALL SUITES PASSED ==="

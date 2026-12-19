#!/bin/bash
# Verification bundle for "The Taylor-Hendrickx-Glineur final-gradient conjecture for gradient descent" (mu = 0).
#
#   ./verify.sh quick   everything except the 36 small-N band certificates (~8 min on one core)
#   ./verify.sh full    the complete proof: adds kz_cert for every odd N <= 71 (~30 min on 6 cores)
#
# Requires uv (https://docs.astral.sh/uv/); Python 3.11 and the packages below are pinned and fetched by uv.
# Rules: a CHECK passes only if it exits 0, prints no traceback and its log contains the stated verdict; a GEN step
# (writes a symbolic input) passes if it exits 0 and its output's SHA-256 equals the value recorded with the certified
# runs (EXPECTED_generated.sha256), where one is recorded; a CONTROL must fail.  Sources are checked first against
# MANIFEST_sources.sha256.
set -u
MODE=${1:-quick}; JOBS=${JOBS:-6}
case "$MODE" in quick|full) ;; *) echo "usage: $0 quick|full"; exit 2;; esac
ROOT=$(cd "$(dirname "$0")" && pwd)
# Safety: every file this script deletes lies under ROOT, so ROOT must be this bundle's own directory.
if [ -z "$ROOT" ] || [ "$ROOT" = / ] || [ ! -f "$ROOT/verify.sh" ] || [ ! -f "$ROOT/MANIFEST_sources.sha256" ]; then
  echo "refusing to run: bundle root not recognised"; exit 2; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset TSUF NEGCTRL RMIN SIGRANGE SIG2 EMAX CTRL CTRLSUF
PY="uv run -q --python 3.11 --with sympy==1.14.0 --with python-flint==0.9.0 --with mpmath==1.3.0 python -I"
LOG="$ROOT/logs"; mkdir -p "$LOG"
export ROOT LOG PY   # the parallel kz_cert jobs run in child shells (xargs sh -c)
find "$LOG" -maxdepth 1 -type f \( -name '*.log' -o -name '*.rc' \) -delete      # stale results never count
FAILS=0
bad() { printf '  FAIL  %-24s %s\n' "$1" "$2"; FAILS=$((FAILS+1)); }
run() { ( cd "$ROOT/$2" && eval "$3" ) > "$LOG/$1.log" 2>&1; }
check() {  # check NAME DIR VERDICT_REGEX CMD
  local t0=$SECONDS; run "$1" "$2" "$4"; local rc=$?
  if [ $rc -ne 0 ]; then bad "$1" "exit $rc: $(tail -1 "$LOG/$1.log" | cut -c1-120)"
  elif grep -q Traceback "$LOG/$1.log"; then bad "$1" "traceback in log"
  elif ! grep -Eq -- "$3" "$LOG/$1.log"; then bad "$1" "verdict /$3/ not found"
  else printf '  ok    %-24s %5ss  %s\n' "$1" $((SECONDS-t0)) "$(grep -E -- "$3" "$LOG/$1.log" | tail -1 | cut -c1-100)"; fi
}
gen() {  # gen NAME DIR OUTPUT CMD
  local t0=$SECONDS out="$ROOT/$2/$3"
  [ -f "$out" ] && find "$ROOT/$2" -maxdepth 1 -type f -name "$3" -delete
  run "$1" "$2" "$4"; local rc=$?
  if [ $rc -ne 0 ] || [ ! -s "$out" ] || grep -q Traceback "$LOG/$1.log"; then bad "$1" "exit $rc, traceback, or no $3"; return; fi
  local got want; got=$(shasum -a 256 "$out" | cut -d' ' -f1)
  want=$(grep " $2/$3\$" "$ROOT/EXPECTED_generated.sha256" | cut -d' ' -f1)
  if [ -z "$want" ]; then printf '  gen   %-24s %5ss  %s (no recorded hash; validated downstream)\n' "$1" $((SECONDS-t0)) "$3"
  elif [ "$got" = "$want" ]; then printf '  gen   %-24s %5ss  %s = certified %s\n' "$1" $((SECONDS-t0)) "$3" "${want:0:12}"
  else bad "$1" "$3 sha256 ${got:0:12} != certified ${want:0:12}"; fi
}
control() {  # control NAME DIR CMD : must exit nonzero, end with a FAIL line, no traceback
  run "$1" "$2" "$3"; local rc=$?
  if [ $rc -ne 0 ] && tail -1 "$LOG/$1.log" | grep -q '^FAIL' && ! grep -q Traceback "$LOG/$1.log"; then
    printf '  ok    %-24s fails as required: %s\n' "$1" "$(tail -1 "$LOG/$1.log" | cut -c1-80)"
  else bad "$1" "control did not fail cleanly (exit $rc)"; fi
}
echo "THG Conjecture 3 (mu = 0) verification bundle, mode=$MODE, $(date)"
echo "== source manifest"
if ( cd "$ROOT" && shasum -a 256 -c MANIFEST_sources.sha256 > "$LOG/manifest.log" 2>&1 ); then
  echo "  ok    all $(wc -l < "$ROOT/MANIFEST_sources.sha256" | tr -d ' ') source files match MANIFEST_sources.sha256"
else bad manifest "source files differ from MANIFEST_sources.sha256 (see logs/manifest.log)"; fi
echo "== 0. Analytic glue (Sections 2-5)"
check A0_glue          glue        'GLUE: all identities PASS'               "$PY glue_check.py"
echo "== A. Closed forms (Section 8.2; exact sympy)"
check A1_modes_K2      kzhao/allN  'closed-form F,G match kz.outputs'        "$PY stepA.py"
check A2_kernel        kzhao/allN  'KERNEL: all identities PASS'             "$PY kernel_check.py"
check A3_forcing       kzhao/allN  'STEPA3: all identities PASS'             "$PY stepA3.py"
gen   A4_tau           kzhao/allN  tau.pkl                                   "$PY tau.py"
gen   A5_beta          kzhao/allN  beta.pkl                                  "$PY pclosed.py"
gen   A6_sigma         kzhao/allN  sigma.pkl                                 "$PY sigma_gen.py"
gen   A7_wloc          kzhao/allN  wloc.pkl                                  "$PY wloc.py"
gen   A8_incr          kzhao/tail  incr.pkl                                  "cd ../allN && $PY ../tail/incr.py"
gen   A9_dens          kzhao/tail  dens.pkl                                  "$PY dens.py"
gen   A10_mellin       kzhao/tail  mellin.pkl                                "$PY mellin_sym.py"
check A11_sincr4_gen   kzhao/tail  'asserted for all t'                      "$PY sincr4.py general"
check A15_induct       kzhao/allN  '^INDUCT: .*ALL ASSERTED'                 "$PY induct.py"
check A16_tlbound      kzhao/analytic '^TLBOUND: .* PROVED'                  "$PY tlbound.py"
check A12_wlast        kzhao/tail  '^PROVED: W_\{N-2\} > 0'                  "$PY wlast.py"
check A13_w0           kzhao/tail  'w_0 > 0 PROVED'                          "$PY w0.py"
check A14_pN1          kzhao/tail  'p_\{N-1\} > 2N/F1_0 > 0: PROVED'          "$PY pN1.py"
echo "== B. Positivity of the p_i for every odd N >= 73 (Section 8.3; exact polynomial certificates + Arb constants)"
check B1_lemmaR        kzhao/tail      '^Lemma R: PROVED'                    "$PY region_proof.py"
gen   B2_sym           kzhao/tail      sym.pkl                               "$PY sym.py"
gen   B3_kconst        kzhao/tail      K.pkl                                 "$PY kconst.py"
gen   B4_pn2poly       kzhao/analytic  pn2poly.pkl                           "$PY pn2poly.py"
check B5_tie_pN2       kzhao/analytic  '^PN2 \+ TIE BOUND CERTIFIED'         "$PY pn2cert.py"
gen   B6_s1sym         kzhao/tail      s1_J14.pkl                            "$PY s1sym.py 14"
check B7_s1            kzhao/analytic  '^S_1 > 0 CERTIFIED'                  "$PY s1bern.py ../tail/s1_J14.pkl"
gen   B8_s1sym_ctrl    kzhao/tail      s1_J14_ctrl.pkl                       "CTRL=21/20 CTRLSUF=_ctrl $PY s1sym.py 14"
control B9_ctrl_s1     kzhao/analytic                                        "$PY s1bern.py ../tail/s1_J14_ctrl.pkl"
check B10_unimodal     kzhao/tail      'two-point bound: all conditions CERTIFIED' "$PY mellin_bounds.py"
echo "== W. Positivity of the w_i for every odd N >= 73 (Section 8.4; exact rational arithmetic)"
gen   W1_wform         kzhao/analytic  wblocks_fix.pkl                       "$PY wform.py"
check W2_wblocks       kzhao/analytic  '^ALL BLOCK BOUNDS CERTIFIED'         "$PY wcert.py"
control W3_ctrl_wblocks kzhao/analytic                                       "$PY wcert.py \"{'e1':(0,0)}\""
check W4_wassemble     kzhao/analytic  '^W-STEP ASSEMBLY CERTIFIED'          "$PY wassemble.py"
control W5_ctrl_wassemble kzhao/analytic                                     "$PY wassemble.py 7/2"
if [ "$MODE" = full ]; then
  echo "== C. Band certificates for every odd N <= 71 (Section 7; Arb ball arithmetic)"
  mkdir -p "$ROOT/kzhao/runs_v2"
  find "$ROOT/kzhao/runs_v2" -maxdepth 1 -type f -name 'kz_N*.json' -delete   # only this run's results count
  seq 1 2 71 | xargs -P "$JOBS" -I{} sh -c 'cd "$ROOT/kzhao/runs_v2" && $PY ../kz_cert.py {} > "$LOG/C_kz_N{}.log" 2>&1; echo $? > "$LOG/C_kz_N{}.rc"'
  nok=0
  for N in $(seq 1 2 71); do
    j="$ROOT/kzhao/runs_v2/kz_N$N.json"
    if [ "$(cat "$LOG/C_kz_N$N.rc" 2>/dev/null)" = 0 ] && grep -q "^N=$N: CERTIFIED band" "$LOG/C_kz_N$N.log" \
       && grep -q "^N=$N: endpoint (hbar_N, 0) certified" "$LOG/C_kz_N$N.log" && grep -q "\"N\": $N, \"ok\": true" "$j" 2>/dev/null; then nok=$((nok+1))
    else bad "C_kz_N$N" "exit $(cat "$LOG/C_kz_N$N.rc" 2>/dev/null) / no fresh CERTIFIED band + endpoint"; fi
  done
  echo "  kz_cert: $nok of 36 odd N in [1,71] certified in this run (band and endpoint)"
  check C2_identity_xchk kzhao     'N=21: full-identity relative error'      "$PY kz_identity_check.py 1,3,5,7,9,11,13,15,17,19,21"
fi
echo "== D. Numerical cross-checks (not used in the proof)"
check D1_zhao          huber       'n=51 h='                                 "$PY zhao_check.py 1,3,5,9,21,51"
check D2_rescaling     huber       'identity residual'                       "$PY scaling_check.py"
# D3/D4: the Bernstein certificates of B5 and B7 re-proved by a different method (Arb balls + bisection, no bern.py).
check D3_xcheck_arb    kzhao/analytic  '^ARB CROSS-CHECK CONFIRMED'          "find . -maxdepth 1 -name 'x_*.pkl' -delete && XDUMP=x_pn2.pkl $PY pn2cert.py > /dev/null && XDUMP=x_s1.pkl $PY s1bern.py ../tail/s1_J14.pkl > /dev/null && $PY xcheck_arb.py x_pn2.pkl x_s1.pkl"
control D4_ctrl_xcheck kzhao/analytic                                        "XDUMP=x_s1ctrl.pkl $PY s1bern.py ../tail/s1_J14_ctrl.pkl > /dev/null; $PY xcheck_arb.py x_s1ctrl.pkl"
# D5: every check relies on assert statements, so each script refuses python -O (assertions stripped) instead of passing vacuously.
control D5_ctrl_optimised kzhao/analytic                                     "${PY/python -I/python -I -O} wassemble.py"
echo
if [ $FAILS -ne 0 ]; then echo "$FAILS CHECK(S) FAILED (mode=$MODE); see logs/"; exit 1; fi
if [ "$MODE" = full ]; then echo "ALL PROOF CHECKS PASSED (full)"
else echo "QUICK CHECKS PASSED. The small-N band certificates were not run; run './verify.sh full' for the complete proof."; fi

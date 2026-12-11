#!/usr/bin/env bash
set -uo pipefail

cd "$(dirname "$0")/.." || exit 1
mkdir -p results
exec > >(tee results/execution.log) 2>&1

failures=0
run() {
    printf '\n$'
    printf ' %q' "$@"
    printf '\n'
    local status=0
    "$@" || status=$?
    printf '[exit %s]\n' "$status"
    if (( status != 0 )); then failures=$((failures + 1)); fi
}

cat <<'HISTORY'
Initial environment: cargo, rustc, and typst were absent from PATH.
Initial curl against arXiv reported proxy connection error (exit 7) in sandbox
and HTTP 403 (exit 22) through managed networking. The user updated the policy.
The subsequent public PDF, abstract and arXiv source retrievals succeeded.
Rustup installed Rust 1.100.1 with rustfmt and Clippy in /tmp/aaa-tools.
A pinned Linux Typst CLI was downloaded and extracted to /tmp/aaa-tools.
An initial SVG source parse failed on raw-string delimiters. The delimiters were
corrected. Initial Typst compiles failed on q^*/q and adjacent math identifiers.
These syntax errors were corrected before the final validation below.
An initial radius-3 trial used overly small isolation circles for its diagnostic
uncertainty and did not reconcile with winding. Revised disjoint circles gave
agreement, subsequently checked with independent precision and algebraic tests.
HISTORY

run date -u
run uname -a
run rustc --version
run cargo --version
run cargo fmt --version
run cargo clippy --version
run dpkg-query -W liblapack3 libblas3
run python3 --version
run python3 -c 'import mpmath; print("mpmath", mpmath.__version__)'
run python3 -c 'import flint; print("python-flint", flint.__version__)'
run typst --version
run cargo fmt --check
run cargo clippy --all-targets --all-features -- -D warnings
run cargo test --release
run cargo run --release -- reproduce
run cargo run --release -- sweep
run cargo run --release -- precision-baseline
run python3 scripts/high_precision.py
run python3 scripts/crosscheck_stored.py
run python3 scripts/certify_arb.py
run cargo run --release -- figures
run typst compile --root . report/report.typ report/report.pdf
run pdfinfo report/report.pdf
printf '\nFinal failures: %s\n' "$failures"
exit "$((failures != 0))"

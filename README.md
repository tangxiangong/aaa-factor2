# Extra interpolation points in AAA

An independent Rust implementation and numerical study of Figure 5 of Lloyd N. Trefethen’s *The Factor of 2 in Rational Approximation*. Start with [the research report](report/report.pdf), [the source audit](report/source-audit.md), or [the four degree-6 results](results/figure5.csv).

## Build and reproduce

Use Linux x86-64 with Rust, rustfmt, Clippy and the LP64 shared library `liblapack.so.3`. The implementation was tested on Debian 13 with LAPACK and BLAS 3.12.1-6 and Rust 1.100.1. Cargo pins `num-complex` 0.4.6, `num-traits` 0.2.19, and `autocfg` 1.5.1. Direct LAPACK calls use `ZGESVD` and `ZGGEV`. The source uses the system runtime soname so a LAPACK development symlink is unnecessary.

```sh
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --release
cargo run --release -- reproduce
cargo run --release -- sweep
cargo run --release -- precision-baseline
python3 -m pip install mpmath==1.3.0 python-flint==0.8.0
python3 scripts/high_precision.py
python3 scripts/crosscheck_stored.py
python3 scripts/certify_arb.py
cargo run --release -- figures
typst compile --root . report/report.typ report/report.pdf
```

The Python scripts are independent cross-validation only. The main fit, SVD calls, diagnostics, sweeps and plots are Rust. Typst CLI 0.14.2 compiled the report. `scripts/validate.sh` runs the commands and records version and exit information. Reproducing the published nonconvex reconstruction does not require downloading the paper at build time because the digitized coefficients are included.

An individual fit accepts the target/domain key, degree, boundary density, sampling strategy, optional relative tolerance, and optional decimal seed. Each custom invocation rewrites `results/custom_*.csv`.

```sh
cargo run --release -- fit sqrt_disk4 6 2048 uniform
cargo run --release -- fit near_log_disk 10 1024 random 1e-13 1592654338
```

Case keys appear in the summary CSVs. Sampling strategies are `uniform`, `arclength`, `random`, `clustered`, and `interior`. The last adds one interior sample per four boundary samples. Relative tolerance zero forces the requested cap unless the fit has zero error on the sample set. The fit detects likely Froissart doublets and retains them.

## Results and diagnostics

- `figure5.csv`, `degree_sweep.csv` and `sampling_sweep.csv` record 4, 231 and 360 runs respectively. Degree and sampling detail files carry corresponding prefixes.
- `interpolation_points.csv` includes analytic residual, factorized error, denominator, relative denominator clearance, estimated uncertainty, isolation radius, nearest support and pole, and numerical multiplicity for accepted local roots. Candidate rows with blank multiplicity remain unresolved.
- `poles.csv`, `numerator_zeros.csv`, `contours.csv` and `supports.csv` provide pole details, roots of the numerator polynomial, each oriented contour’s phase and integral diagnostics, and the exact binary64 values and weight components needed to reconstruct a fit. Effective polynomial degrees use a relative coefficient threshold and a separate QZ consistency check.
- `sqrt_algebraic_crosscheck.csv` verifies the square-root cases in the variable `t = sqrt(a - z)` using `g = -sum_j w_j/(t + t_j)`.
- `arb_certificates.csv` records independent directed-rounding Rouché certificates for all four denominator polynomials and both square-root cases, including the stored fits on the 0.98 inset.
- `precision.csv`, `precision_roots.csv`, and `stored_precision.csv` separate higher-precision refits, analytic-node lifts of the binary64 results, and reevaluations with the original rounded support values.
- `figures/` contains standalone SVG plots. The degree plot omits unresolved counts. The CSVs preserve the missing values and reasons.

A blank verified count is not zero. Locally isolated exterior roots are lower bounds within the stated search box. A boundary-candidate count is not an exhaustive count of boundary roots. The error columns are sampled maxima. The numerical uncertainty estimates address evaluation of a fixed model. Clustered poles have multiplicity hints and their individual residues are unresolved. The per-run analytic flag is numerical. The Arb certificates independently establish analyticity of the four degree-6 reproductions. The report gives rigorous conditional zero-count statements and analytic counterexamples.

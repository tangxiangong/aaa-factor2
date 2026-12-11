#set page(paper: "a4", margin: (x: 22mm, y: 20mm), numbering: "1")
#set text(font: "Libertinus Serif", size: 11pt)
#set par(justify: true, leading: 0.66em)
#set heading(numbering: "1.1")
#set figure(gap: 7pt)
#let tag(t) = text(fill: rgb("#20617a"), weight: "bold")[#t.]
#let small = 9pt

#align(center)[
  #text(size: 26pt, weight: "bold")[Extra interpolation points in AAA rational approximation]   #v(6pt)
  #text(size: 13pt)[Figure 5 of Trefethen’s _The Factor of 2 in Rational Approximation_]   #v(6pt)
  #text(size: 10pt, fill: rgb("#53677a"))[Independent Rust experiments · 10 December 2026]
]

#tag("Numerically verified")
The degree-6 Rust approximants have seven boundary supports and six additional simple interior interpolation points in all four reconstructions. Both disk radii give six points. The published artwork and error agree much more closely with radius 4. The degree and sampling sweeps contain resolved violations of the equality and many unresolved cases near the numerical precision limit.

#tag("Theorem")
The additional points are zeros of an analytic weighted divided difference after excluding support and denominator zeros. Singular-vector minimization controls the residual at the sample points. A zero count requires information about the residual throughout a contour or an applicable analytic structure. There are analytic counterexamples to universal AAA and minimax counts.

= Source audit and reconstruction

The primary source is arXiv:2612.10706v1, dated 7 December 2026. We inspected the abstract, PDF, TeX and original figure raster. Section 5 gives degree 6, display box $[-10,10]^2$, the square $[-2,2]^2$ for $exp(z)$, a disk of stated radius 3 for $sqrt(3.5+3.5i-z)$, and an unspecified nonconvex region for $log(5-z)$. The caption says seven boundary supports and six interior dots in each lower panel. Figure 1 supplies contour levels from $10^0$ through $10^(-7)$. The Appendix identifies MATLAB, IEEE 16-digit arithmetic and Chebfun AAA. It estimates the green dots by applying AAA again to the error. The first row uses AAA–Lawson minimax fits and is outside the three plain AAA reproductions in this study. @factor @lawson

#tag("Numerical observation")
In `aaafig.png`, the upper center panel spans approximately 560 pixels horizontally and its boundary circle spans approximately 224 pixels. On axes of width 20 this gives radius $20 dot 224/560 = 4.00$, with about 0.04 units uncertainty per pixel. The lower panel has the same circle. The source archive includes TeX and figures, without experiment code or numerical data. Neither the exact boundary parametrization nor the sample counts, point order, tolerance and cleanup calls for Figure 5 are specified. Chebfun currently documents relative tolerance $10^(-13)$, automatic residue-based cleanup, and different Lawson defaults for `degree` and `mmax`. These are software defaults and the paper’s actual arguments remain unverified. The cited applications survey uses second-pass AAA in other experiments and specifies different test functions and tolerances, so those settings cannot be assigned to Figure 5. @factor @applications @chebfun

The reconstruction uses 2048 endpoint-free boundary samples, parameter $t in [0,1)$, counterclockwise circles $R exp(2 pi i t)$, and four equal linear segments for the square starting at $2-2i$. The log domain is a smooth radial reconstruction from the upper-right panel where the seven support markers do not cover its boundary. The script scans 1024 rays for dark boundary pixels, excludes the red pole marker neighborhood from the near-horizontal scan, symmetrizes and retains cosine modes 0–24. Radial coordinates use the published axes and are recorded as coefficients. Pixel selection, calibration, reflection and smoothing affect the shape and sample locations. The Rust fit stops at degree 6 with tolerance zero, uses principal branches and leaves detected doublets in the data. The plotting box matches the paper. Our two color panels show log magnitude and phase. Figure 5 uses magnitude contours alone.

= Residual factorization and zero counts

#tag("Theorem")
Suppose $s_0, dots, s_n$ are distinct and $f$ is holomorphic near each support and on the domain under consideration. Write
$
  omega(z) = product_(j=0)^n (z-s_j), quad ell_j(z) = product_(k != j) (z-s_k),
$
$
  p(z) = sum_j w_j f(s_j) ell_j(z), quad
  q(z) = sum_j w_j ell_j(z).
$
Off the supports and denominator zeros, multiply the barycentric quotient by $omega/omega$. Subtracting then gives
$
  f(z)-r(z) = (f(z)q(z)-p(z))/q(z)
  = omega(z)/q(z) sum_j w_j (f(z)-f(s_j))/(z-s_j)
  = omega(z)g(z)/q(z).
$
The identity extends meromorphically, with each divided difference holomorphic and equal to $f'(s_j)$ at its support. Because $q(s_j)=w_j ell_j(s_j)$, nonzero weights imply support interpolation. If $g$ has order $m$ at a support with nonzero weight, the error has order $m+1$. Off the supports the error order is $"ord"_z(g)-"ord"_z(q)$, with negative values indicating poles. At zero weights or common factors one must use the reduced quotient or the order formula. If $g$ is identically zero, the target agrees with the rational function everywhere on the connected analytic domain and the discrete zero count is undefined.

#tag("Theorem")
For fixed supports, the Loewner matrix $L_(k j)=(f(z_k)-f(s_j))/(z_k-s_j)$ maps $w$ to sampled values of $g$. Direct complex SVD gives a unit right singular vector minimizing $norm(L w)_2$. If the smallest singular value is zero, interpolation at a remaining sample follows when the point is regular for $r$. A positive minimum supplies only a bound on the discrete residual. The usual rational error further includes the varying multiplier $omega/q$. Thus the least-squares step changes the positions of the zeros through the coefficients of an analytic function, with no pointwise zero constraint in the interior.

For a fixed support set and perturbation of the Loewner matrix with spectral norm at most $delta$, the new unit minimizer has old residual norm at most $sigma_1+2delta$, where $sigma_1$ is the smallest old singular value. This follows by two triangle inequalities and minimization with the old vector as a competitor. If $sigma_2>sigma_1$, expansion in the old right singular basis bounds its squared sine angle to the old vector by $((sigma_1+2delta)^2-sigma_1^2)/(sigma_2^2-sigma_1^2)$. For fixed divided differences the resulting pointwise perturbation bound is the weight-vector difference times the Euclidean norm of the divided-difference vector, after aligning phases. Greedy support changes need separate control.

#tag("Conditional result")
Let $Omega$ have finitely many oriented Jordan boundary components. Suppose $g$ is holomorphic on a neighborhood of its closure, nonzero on its boundary and not identically zero. The argument principle counts its interior zeros with multiplicity by
$
  N_g = 1/(2 pi i) integral_(partial Omega) g'(z)/g(z) dif z.
$
For boundary supports, no denominator zeros on the closure, and winding $n$, this gives exactly $n$ additional interior zeros counted with multiplicity. Distinctness follows from isolation in $n$ disjoint subdomains with count one each. With interior supports, add their support multiplicities for the full error count. With poles of $g$, the integral gives zeros minus poles. Clockwise hole contours are necessary.

A sufficient quantitative hypothesis is a comparison function $h$ holomorphic on the same neighborhood with known $n$ zeros and $abs(g-h)<abs(h)$ on every boundary component. The homotopy on the boundary avoids zero. In a disk centered at $c$ with radius $R$, an explicit sufficient coefficient test for $g(c+u)=sum_(k>=0) a_k u^k$ is
$
 abs(a_n) R^n > sum_(k != n) abs(a_k) R^k.
$
It follows by comparison to $a_n u^n$. A certified bound for the tail could use Cauchy’s estimate on a larger circle of holomorphy. A numerical residual or a small sampled minimax ratio does not establish this inequality. Boundary supports make direct comparison of the full error with a nonvanishing reference error delicate, which is a reason to factor before counting.

#tag("Theorem")
For $f(z)=sqrt(a-z)$ on its principal sheet, put $t=sqrt(a-z)$ and $t_j=sqrt(a-s_j)$. Then $g(z)=-sum_j w_j/(t+t_j)$. Clearing the factors $t+t_j$ gives a polynomial of degree at most $n$. The coordinate $t$ is injective on the slit plane and the factors are nonzero where $op("Re") t>0$ and $op("Re") t_j>0$. Thus a nonzero $g$ has at most $n$ zeros on this sheet. Exactly $n$ follows if that polynomial has $n$ roots in $t(Omega)$ with multiplicity and $q$ is nonvanishing there. The extra QZ cross-check solves this polynomial in barycentric form. The structural degree bound is rigorous. The region-membership assessment in the experiment is numerical.

= Approximation theory and counterexamples

#tag("Theorem")
For $f(z)=z^2$ and three samples $1,i,(3+4i)/5$ on the unit circle, force AAA to degree 1. The sampled values are distinct. The remaining Loewner row has both entries nonzero, so the null vector has both weights nonzero and interpolates the third sample. In fact if $r=p/q$ the error numerator is $A(z-1)(z-i)(z-(3+4i)/5)$ with $A!=0$. A constant $q$ would give a polynomial of degree at most two vanishing at three distinct points, which is impossible here. Comparing the coefficients of $z^3$ and $z^2$ places the only denominator zero at $1+i+(3+4i)/5$, strictly outside the unit disk. There is one additional *boundary* point and no additional interior point, despite full type and exact arithmetic. The unit-circle counterexample is stable under sufficiently small changes of these sample positions that preserve distinct values and keep the pole outside. The dense sweeps also contain nonsingular, resolved violations.

#tag("Theorem")
Minimax optimality alone does not force exactly $2n+1$ interpolation points. Choose any reduced type-$(n,n)$ rational $r_0$ analytic on the closed disk and put $f=r_0+B$, with $B$ a finite Blaschke product of degree $m>2n+1$. The boundary error for $r_0$ is 1. If some admissible $r$ achieved a strict improvement, Rouché applied to $B$ and $r-r_0$ would force $r-r_0$ to have $m$ interior zeros, since $abs(B-(r-r_0))<abs(B)$ on the circle. This difference has numerator degree at most $2n$, a contradiction. Rational functions with a pole on the disk cannot have finite uniform error for this target. The same argument with $r_0=0$ and $f=z^(n+1)$ gives a degree-defective minimax fit with only $n+1$ zeros counted with multiplicity. Polynomial and exact-rational recovery further give identically zero errors. Full-type minimax rational functions may have no contact with the target at the boundary, as the Blaschke example shows. Near-best norm ratios alone therefore cannot prescribe the AAA zero count.

#tag("Conditional result")
For a full-degree stationarity problem in boundary $L^2$ on the unit disk, the classical reflected-pole condition has a different mechanism. Let $r=p/q$ be coprime, $deg(q)=n$, $deg(p)<=n$, and all zeros of $q$ outside the closed disk. The tangent directions are $h/q^2$ with $deg(h)<=2n$. Indeed variations yield $h=u q-v p$, and the kernel in the $(u,v)$ parametrization consists only of scalings of $(p,q)$, so the tangent map is onto. Stationarity for real and imaginary variations is orthogonality to these tangents. Write $q^star(z)=z^n overline(q(1/overline(z)))$ and $B=z(q^star/q)^2$. The tangent space is the orthogonal complement of $B H^2$. To see inclusion, on the circle the inner product with $B z^k$ is the average of $h/(z^(k+1)(q^star)^2)$. This exterior-analytic function decays at infinity, so the average vanishes. Equality follows because divisibility by $B$ imposes $2n+1$ independent Hermite conditions on $H^2$. It follows that the stationary error vanishes at 0 and twice at each reflected pole, with multiplicities accumulated. Other zeros can occur. This proof uses the disk Hardy inner product and stationarity in the full rational family. It does not apply to the sampled Loewner least-squares objective. @levin @factor

#tag("Theorem")
Multipoint Padé imposes the vanishing of $q f-p$ at prescribed nodes, including multiplicities. Distinct interpolants of type $(n,n)$ satisfying the same $2n+1$ regular conditions are impossible because their cross-difference polynomial has degree at most $2n$. Existence with denominator nonzero at every prescribed node must be checked. A diagonal Padé approximant uses one repeated node and, in the normal case, attains contact order at least $2n+1$. When the $n$ extra AAA points are found and regular, the AAA rational function is a multipoint Padé interpolant at the combined nodes in this retrospective sense. AAA prescribes only the supports and selects its denominator by discrete least squares.

#tag("Conjecture")
For suitable analytic targets and domains, AAA’s adaptive supports and least-squares weights may yield a residual with a boundary phase profile in the same homotopy class as a reference residual having $n$ interior zeros. A theorem of this kind requires a comparison estimate strong enough for Rouché, or a direct winding estimate, that is uniform on the contour. In some classes, tuned poles and interpolation zeros lead to similar exterior logarithmic potentials, a numerical balayage interpretation discussed in the paper. The Gonchar–Stahl $rho^2$ result is an asymptotic *best-error rate* under analytic-continuation assumptions. It is evidence for why twice as many effective interpolation conditions matter in some regimes, and it supplies no pointwise AAA zero count. In complex minimax, first-order optimality constrains weighted directional changes at maximum-error contacts, whereas real-interval alternation can force sign changes between those contacts. Neither mechanism gives a universal finite-degree count for complex AAA. The demonstrated relation is conditional and empirically common in resolved examples of the paper’s classes. A general genericity statement remains unverified. @factor @applications @rakhmanov

= Numerical methods

Rust uses binary64 complex arithmetic and LAPACK `ZGESVD` directly on the rectangular Loewner matrix. `ZGGEV` solves the barycentric arrowhead pencil for numerator and denominator roots without a monomial companion matrix. The pencil has infinite eigenvalues associated with the degree bound. Very small generalized-beta ratios are treated as numerically infinite. Effective polynomial degrees are estimated from scaled coefficients using a relative cutoff of $128 epsilon$. These are floating-point diagnostics. The code logs the final Loewner spectrum, least and next singular value ratios, all support values and weights, and the sample stopping error.

Exact nonzero-weight supports return their stored values. Zero weights are omitted when evaluating. A simultaneous exact zero of the two sums triggers a polynomial derivative limit. Near-cancellations are flagged and retained. Pole locations are checked against the domain, with a backward residual and nearest numerator zero distance for each. Simple residues use $N(pi)/D'(pi)$ for the barycentric sums $N,D$. QZ clusters carry an unresolved multiplicity hint; Laurent coefficients of individual clustered poles were not extracted. The doublet flag uses pole–zero proximity within $10^(-5)$ times domain scale plus pole modulus. Pole–zero proximity alone does not certify cancellation.

Method A uses analytic divided differences, compensated sums and damped complex Newton iteration from a grid refined when the global count indicates a deficit. It checks separate isolating circles, with radius limited by neighbor distances, boundary clearance, and branch cut or pole clearance. The derivative uses an exponential series, a logarithmic series or a square-root sum identity as appropriate. Each point row includes $abs(g)$, error via the factorization, complex $q$, relative denominator clearance, estimated uncertainty, support/pole distance and local multiplicity where resolved. The scale $16 epsilon sum_j abs(w_j Delta_j f)/abs(g')$ plus final Newton displacement is a floating-point indicator for fixed weights. It does not bound the effect of recomputing weights or supports.

Method B computes midpoint quadrature of $g'/g$ with the analytic contour tangent and unwrapped phase increments on endpoints and midpoints. Both are repeated under mesh doubling. A result requires three successive matching accepted counts, phase increments below 0.65 radians, integral agreement within 0.002, and sample-wise residual above a 32-fold noise margin. Near-boundary candidates, winding/position disagreement and inconsistent denominator diagnostics suppress the verified count. Local winding uses the same contour machinery around Newton candidates while global winding uses no Newton roots. Agreement is numerical evidence with finite mesh and floating-point thresholds. The Rust winding runs use no between-sample interval enclosures. The separate Arb Rouché certificates below use outward-rounded bounds.

Boundary error is the maximum on 2048 midpoint samples per component; interior error is the maximum on a $31 times 31$ grid restricted to the interior. They are sampled error maxima for the stored rational, computed by direct subtraction. An interior pole can make the true supremum unbounded. Exterior interpolation counts are search-window lower bounds, and boundary candidates describe proximity rather than a full boundary count. Outside the approximation region, branch and pole geometry can limit verification.

= Results

#tag("Numerically verified")
All four Figure 5 runs had effective degrees $(6,6)$, seven boundary supports, no interior or boundary denominator roots, six simple additional interior roots and no detected doublets. Global winding and local isolation agreed. No additional exterior root was isolated in the plotting box. The square-root algebraic test accounts for all six roots of its residual polynomial on the principal sheet for both radii.

#table(
 columns: (2.3fr, 1.15fr, 1.15fr, 1.2fr, 1.15fr),
 inset: 5pt,
 table.header([Target and domain],[Interior zeros],[Exterior poles],[Boundary error],[Paper AAA error]),
 [Exponential, square], [6], [6], [6.292e−8], [4.9e−8],
 [Square root, radius 3], [6], [6], [2.319e−9], [—],
 [Square root, radius 4], [6], [6], [3.619e−7], [3.7e−7],
 [Logarithm, nonconvex], [6], [6], [1.948e−7], [1.4e−7],
)

The figure’s error labels are taken from the lower row. The four sampled interior maxima in the same order are $4.46 times 10^(-8)$, $2.18 times 10^(-9)$, $3.31 times 10^(-7)$ and $1.65 times 10^(-7)$. The strong radius effect is in the error scale, while both counts are six. The independent implementation did not tune the sampling phase, mesh, or domain to minimize discrepancies with the labels.

#figure(image("../figures/exp_square2.svg", width: 94%), caption: [Exponential on the specified square. The right panel masks the exterior. The left panel clips denominator roots to the published view.])
#figure(image("../figures/sqrt_disk3.svg", width: 94%), caption: [Square root on the radius stated in the text.])
#figure(image("../figures/sqrt_disk4.svg", width: 94%), caption: [Square root on the radius measured from the artwork.])
#figure(image("../figures/log_nonconvex.svg", width: 94%), caption: [Logarithm on the digitized region. Color in the exterior uses the principal branch.])

== Degree and sampling sweeps

#tag("Numerically verified")
The degree sweep has 220 forced fits over 11 cases and every degree from 1 to 20, plus 11 runs with tolerance $10^(-13)$. At 1024 samples, 58 forced fits had resolved counts and 51 equalled the requested degree. The near-pole disk at degree 1 has two extra zeros. The annulus at degree 6 has four, with six denominator roots outside the annulus including a root in its hole. The degree-2 and degree-3 fits of $z^9$ on the square have three and four extra zeros. These are pole-free in the approximation domains according to the pole checks. Among all 231 degree runs, 159 had unresolved contours, 13 had another winding/verification mismatch and one had an interior pole or doublet flagged. The exact-rational and degree-2 polynomial tolerance runs returned effective types $(1,1)$ and $(2,0)$. Their residual counts are unresolved in binary64, consistent with exact-recovery degeneracy. Higher forced degrees can insert numerical pole–zero pairs.

The sampling sweep crosses six densities (128 to 4096 in powers of two), five strategies and degrees 3, 6 and 10 on the four Figure 5 cases, for 360 runs. The strategies are uniform parameter, approximated uniform arc length, random uniform parameter, clustered $t=u^3$, and uniform boundary plus $m/4$ interior rejection samples. SplitMix64 seed 1592654338 is recorded. At degree 6, counts of six were verified in all 30 trials each for the square, radius 4 and log, and 27 of 30 for radius 3, with three unresolved. The boundary error ranges by case were approximately $[3.63,7.31] times 10^(-8)$, $[1.13,2.42] times 10^(-9)$, $[3.00,4.08] times 10^(-7)$, and $[1.31,2.53] times 10^(-7)$. None of these 120 degree-6 runs selected an interior support. At other sweeps the CSV explicitly records support locations. Of all 360 runs, 237 passed numerical verification, 66 had unresolved contours, and 57 had other winding/verification mismatches. The experiment is a factorial design for the four cases at degrees 3, 6 and 10. The all-degree study uses one density and strategy, so it cannot resolve interactions throughout the full factorial space.

#figure(image("../figures/degree_counts.svg", width: 96%), caption: [Additional interior zeros in the degree sweep. Missing marks preserve the unresolved cases.])
#figure(image("../figures/sampling_sensitivity.svg", width: 96%), caption: [Effect of the boundary discretization on sampled boundary accuracy.])

== Precision checks

#tag("Numerically verified")
Independent mpmath cross-validation used a second complex SVD implementation for complete higher-precision refits. A separate reevaluation retained the binary64 nodes and weights. In the analytic-node lift it recomputed $f(s_j)$ at high precision, as needed for the analytic identity. This lift confirmed six roots in all four reproductions at both 60 and 100 decimal digits. Reevaluation of the *stored* binary64 rational retained the original rounded $f(s_j)$ and counted zeros of $f q-p$ on a 0.98-scaled contour, away from the support neighborhoods. It also found six zeros in each case. The maximum shifts between the stored and lifted roots were about $9.67 times 10^(-8)$, $6.20 times 10^(-5)$, $1.01 times 10^(-7)$ and $1.46 times 10^(-8)$ in table order. The inset is for the stored-value comparison only.

#tag("Theorem")
A computer-assisted Rouché check at 192 bits certifies the rounded-data denominator polynomials for all four reconstructions. Decode each recorded binary64 coefficient input exactly and expand each polynomial at the suggested QZ root center. For radius $r=10^(-3)$, the Arb lower bound for $abs(a_1) r$ exceeds the upper bound for $sum_(k != 1) abs(a_k) r^k$. Each disk contains a single simple root. Disjointness and the degree bound then exhaust the roots. The denominator disks lie outside the domains. For the digitized radial domain, an enclosing radius is bounded by the maximum of 1024 interval-evaluated radii plus $pi/1024$ times a Fourier derivative bound. Applying the same local test to the square-root residual polynomial certifies all six roots for each analytic-node lift strictly inside the respective disk. For the stored square-root fits the polynomial $t q(a-t^2)-p(a-t^2)$ has degree at most 13. The check certifies six roots inside the 0.98-scaled inset and seven near-support roots outside the inset, all on the principal sheet. Full-disk membership of those seven near-support roots is not assigned. The CSV records the interval margins.

With 128 uniform boundary samples of $exp(z)$ on the unit disk, binary64 failed to resolve the forced degree-8 and degree-12 contours. The degree-12 model also had three interior denominator roots. The independent high-precision refits built the sample values, weights and greedy supports from scratch. At both 60 and 100 digits the independent winding agreed with 8 and 12 simple Newton roots respectively. Maximum root motion between those runs was about $1.8 times 10^(-41)$ and $1.1 times 10^(-29)$, respectively. The 100-digit discrete errors were $1.12 times 10^(-18)$ and $1.23 times 10^(-31)$. Full refits change the rational function, so these counts do not assign verified zeros to the unresolved binary64 fits.

#figure(image("../figures/precision_counts.svg", width: 90%), caption: [Higher-precision recomputations at two forced degrees. The missing binary64 counts remain unresolved.])

= Reproducibility and open problems

The project includes the pinned Cargo lockfile, an execution log, the original-source audit, integration tests and CSV files for every experiment. Its only Rust runtime crate dependency is `num-complex`. On Linux it links to the system LAPACK LP64 ABI. Use `cargo run --release -- reproduce` or `cargo run --release -- sweep`; these commands regenerate the corresponding tables. The independent cross-check scripts use mpmath 1.3.0 and python-flint 0.8.0 for Arb directed enclosures. The repository README lists exact build, precision, digitization and PDF commands.

#tag("Unverified")
Interval certification of the exponential and logarithm residual windings remains open here. The paper’s native sample order and nonconvex parametrization remain undocumented in the examined source. Higher precision was applied to the four reconstructions and two selected full-refit benchmarks. Unresolved sweep entries remain unresolved. Global exterior counts on the entire plane, all branch sheets and clustered-pole Laurent expansions were outside the achieved numerical verification. The main open analytical question is a quantitative, domain-dependent link from the AAA singular vector and greedy support placement to a contour homotopy that enforces exactly $n$ interior residual zeros.

#bibliography("references.bib", style: "ieee")

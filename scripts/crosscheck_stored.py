#!/usr/bin/env python3
"""Count roots of the actual stored f64 p/q in an inset at high precision."""
import csv
import mpmath as mp
from high_precision import RESULTS, binary_complex, load, geometry, winding, find_roots, fmt

with (RESULTS / "stored_precision.csv").open("w") as summary:
    out = csv.writer(summary, lineterminator="\n")
    out.writerow(["case", "digits", "inset_scale", "winding", "local_roots",
                  "max_shift_from_analytic_lift", "min_contour_abs_p_error", "status"])
    for case in ["exp_square2", "sqrt_disk3", "sqrt_disk4", "log_nonconvex"]:
        for digits in [60, 100]:
            with mp.workdps(digits):
                f, _, contour, inside = geometry(case)
                rows = [r for r in load("supports") if r["case"] == case]
                s = [binary_complex(r, "re", "im") for r in rows]
                w = [binary_complex(r, "weight_re", "weight_im") for r in rows]
                v = [binary_complex(r, "value_re", "value_im") for r in rows]
                original = [mp.mpc(r["re"], r["im"]) for r in load("precision_roots")
                            if r["case"] == case and int(r["digits"]) == digits]
                shrink = mp.mpf("0.98")

                def error_numerator(z):
                    return mp.fsum(a * (f(z) - b) *
                                   mp.fprod(z - t for j, t in enumerate(s) if j != k)
                                   for k, (a, b) in enumerate(zip(w, v)))

                count, _, minimum = winding(error_numerator, lambda t: shrink * contour(t))
                roots = find_roots(error_numerator, lambda z: inside(z / shrink), original, digits, s, w)
                shift = (max(min(abs(x-y) for y in original) for x in roots)
                         if roots and len(roots) == len(original) else None)
                status = "corroborated" if count == len(roots) else "unresolved"
                out.writerow([case, digits, shrink, count, len(roots), fmt(shift), fmt(minimum), status])
                print(case, digits, count, fmt(shift), status)

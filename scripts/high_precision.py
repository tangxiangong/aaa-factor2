#!/usr/bin/env python3
"""Independent mpmath cross-validation, with an independent direct complex SVD."""
import csv
from pathlib import Path
import mpmath as mp

RESULTS = Path("results")


def load(name):
    with (RESULTS / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


def binary_complex(row, re, im):
    return mp.mpc(float(row[re]), float(row[im]))


def aaa(points, values, degree):
    unused = list(range(len(points)))
    support = []
    approximation = [mp.fsum(values) / len(values)] * len(values)
    for _ in range(degree + 1):
        # Break ties at the working precision by retaining the earliest sample.
        errors = {i: abs(values[i] - approximation[i]) for i in unused}
        peak = max(errors.values())
        selected = next(i for i in unused if peak - errors[i] <= 32 * mp.eps * max(1, peak))
        support.append(selected)
        unused.remove(selected)
        L = mp.matrix([[(values[i] - values[j]) / (points[i] - points[j])
                        for j in support] for i in unused])
        _, sigmas, vh = mp.svd(L)
        weights = [mp.conj(vh[len(support) - 1, j]) for j in range(len(support))]
        for i in unused:
            terms = [w / (points[i] - points[j]) for w, j in zip(weights, support)]
            approximation[i] = mp.fsum(v * values[j] for v, j in zip(terms, support)) / mp.fsum(terms)
    return [points[i] for i in support], weights, support, max(
        abs(values[i] - approximation[i]) for i in unused), sigmas[len(support)-1]


def exp_dd(z, s):
    d = z - s
    return mp.exp(s) * mp.expm1(d) / d if d else mp.exp(s)


def geometry(case):
    if case == "exp_square2":
        def square(t):
            side = int(4 * t)
            u = 4 * t - side
            return mp.j ** side * mp.mpc(2, 4 * u - 2)
        return mp.exp, exp_dd, square, lambda z: max(abs(z.real), abs(z.imag)) < 2
    if case.startswith("sqrt_disk"):
        a = mp.mpc("3.5", "3.5")
        radius = int(case[-1])
        f = lambda z: mp.sqrt(a - z)
        return f, lambda z, s: -1 / (f(z) + f(s)), lambda t: radius * mp.expjpi(2*t), lambda z: abs(z) < radius
    if case == "log_nonconvex":
        cs = [mp.mpf(x) for x in (RESULTS / "nonconvex_radius_coefficients.txt").read_text().split()]
        def radius(t):
            return mp.fsum(c * mp.cospi(2 * k * t) for k, c in enumerate(cs))
        f = lambda z: mp.log(5 - z)
        def dd(z, s):
            d = z - s
            return mp.log1p(-d / (5 - s)) / d if d else -1 / (5 - s)
        return f, dd, lambda t: radius(t) * mp.expjpi(2*t), lambda z: abs(z) < radius(mp.arg(z)/(2*mp.pi))
    return mp.exp, exp_dd, lambda t: mp.expjpi(2*t), lambda z: abs(z) < 1


def winding(g, contour):
    previous = None
    for count in [128, 256, 512, 1024, 2048]:
        values = [g(contour(mp.mpf(j) / count)) for j in range(count)]
        if not all(values):
            previous = None
            continue
        steps = [mp.arg(v / u) for u, v in zip(values, values[1:] + values[:1])]
        turns = mp.fsum(steps) / (2 * mp.pi)
        integer = int(mp.nint(turns))
        if previous == integer and max(abs(d) for d in steps) < mp.mpf("0.55"):
            return integer, count, min(map(abs, values))
        previous = integer
    return None, count, None


def find_roots(g, inside, seeds, digits, nodes, weights):
    roots = []
    tolerance = mp.power(10, -digits // 2)
    for x in seeds:
        try:
            root = mp.findroot(g, x, solver="newton", tol=tolerance, maxsteps=36)
            slope = mp.diff(g, root)
            if (not inside(root) or abs(root-x) > 3
                    or any(abs(root-y) < 100*tolerance for y in roots)
                    or not slope or abs(g(root) / slope) > 100*tolerance):
                continue
            denominator = mp.fsum(w * mp.fprod(root - t for j, t in enumerate(nodes) if j != k)
                                  for k, w in enumerate(weights))
            if abs(denominator) <= tolerance or min(abs(root - s) for s in nodes) < 100*tolerance:
                continue
            roots.append(root)
        except (ValueError, ZeroDivisionError, OverflowError):
            pass
    return sorted(roots, key=lambda z: (z.real, z.imag))


def fmt(x, length=20):
    return "" if x is None else mp.nstr(x, length)


def match_shift(current, previous):
    if current and len(current) == len(previous):
        return max(min(abs(x-y) for y in previous) for x in current)
    return None


def main():
    with (RESULTS / "precision.csv").open("w") as summary, (RESULTS / "precision_roots.csv").open("w") as points:
        out = csv.writer(summary, lineterminator="\n")
        coords = csv.writer(points, lineterminator="\n")
        out.writerow(["case", "mode", "digits", "winding", "wind_panels", "local_roots",
                      "max_shift_from_previous", "min_contour_abs", "sample_error",
                      "sigma_min", "support_indices", "status"])
        coords.writerow(["case", "mode", "digits", "re", "im", "g_abs", "q_abs", "newton_step",
                         "multiplicity_hint"])
        for case in ["exp_square2", "sqrt_disk3", "sqrt_disk4", "log_nonconvex", "disk_n8", "disk_n12"]:
            has_binary = not case.startswith("disk")
            prefix = "" if has_binary else "precision_baseline_"
            selected_case = case if has_binary else "exp_disk1"
            n = 6 if has_binary else int(case.split("n")[-1])
            for mode in (["fixed_binary64_lift"] if has_binary else ["full_refit"]):
                previous = []
                if not has_binary:
                    baseline = next(row for row in load("precision_baseline") if row["degree"] == str(n))
                    out.writerow([case, "binary64_baseline", 16, baseline["verified_interior"], "",
                                  baseline["isolated_interior"], "", "", baseline["sample_error"],
                                  baseline["singular_values"].split(";")[-1], "", baseline["status"]])
                for digits in [60, 100]:
                    with mp.workdps(digits):
                        f, dd, contour, inside = geometry(case)
                        if has_binary:
                            support = [r for r in load(prefix+"supports") if r["case"] == selected_case]
                            nodes = [binary_complex(r, "re", "im") for r in support]
                            weights = [binary_complex(r, "weight_re", "weight_im") for r in support]
                            indices = [r["sample_index"] for r in support]
                            seeds = [binary_complex(r, "re", "im") for r in load("interpolation_points")
                                     if r["case"] == case and r["location"] == "interior"]
                            sample_error, least = None, None
                        else:
                            z = [contour(mp.mpf(j)/128) for j in range(128)]
                            nodes, weights, idx, sample_error, least = aaa(z, [f(x) for x in z], n)
                            indices = list(map(str, idx))
                            seeds = [mp.mpc(a,b)/8 for a in range(-7,8,2) for b in range(-7,8,2)]
                        g = lambda z: mp.fsum(w * dd(z, s) for s, w in zip(nodes, weights))
                        count, panels, minimum = winding(g, contour)
                        roots = find_roots(g, inside, seeds, digits, nodes, weights)
                        shift = match_shift(roots, previous)
                        status = "corroborated" if count == len(roots) else "unresolved"
                        out.writerow([case, mode, digits, count, panels, len(roots), fmt(shift),
                                      fmt(minimum), fmt(sample_error), fmt(least), ";".join(indices), status])
                        for root in roots:
                            q = mp.fsum(w * mp.fprod(root-t for j,t in enumerate(nodes) if j != k)
                                        for k,w in enumerate(weights))
                            val = abs(g(root))
                            coords.writerow([case, mode, digits, fmt(root.real, 42), fmt(root.imag, 42),
                                             fmt(val), fmt(abs(q)), fmt(val/abs(mp.diff(g, root))), 1])
                        previous = roots
                        summary.flush()
                        points.flush()
                        print(case, mode, digits, count, len(roots), status, flush=True)


if __name__ == "__main__":
    main()

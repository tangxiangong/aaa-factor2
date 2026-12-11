#!/usr/bin/env python3
"""Rigorous local Rouché tests with Arb directed enclosures.

The centers are suggestions from Rust QZ. Each successful test is independent
of the accuracy of that eigensolver, and the degree bound accounts for all roots.
"""
import csv
from math import comb

from flint import acb, arb, ctx

from high_precision import RESULTS, load

ctx.prec = 192


def binary(row, re, im):
    # CSV stores round-trippable decimal encodings of binary64 components.
    return acb(float(row[re]), float(row[im]))


def barycentric_polynomial(nodes, weights):
    coefficients = [acb(0) for _ in nodes]
    for j, weight in enumerate(weights):
        basis = [weight]
        for k, node in enumerate(nodes):
            if j == k:
                continue
            shifted = [acb(0)] + basis
            for i, value in enumerate(basis):
                shifted[i] -= node * value
            basis = shifted
        coefficients = [u + v for u, v in zip(coefficients, basis)]
    return coefficients


def compose_quadratic(poly, a):
    # Substitute z=a-t^2 with Horner arithmetic in the t variable.
    value = [poly[-1]]
    for coefficient in reversed(poly[:-1]):
        next_value = [a * v for v in value] + [acb(0), acb(0)]
        for i, v in enumerate(value):
            next_value[i + 2] -= v
        next_value[0] += coefficient
        value = next_value
    return value


def certify_discs(poly, centers, radii):
    """Compare each polynomial with its linear term in exact-centered discs."""
    assert len(centers) == len(poly) - 1
    margins = []
    for i, (center, radius) in enumerate(zip(centers, radii)):
        for j, (other, other_radius) in enumerate(zip(centers, radii)):
            if j < i:
                assert (center - other).abs_lower() > radius + other_radius
        expansion = [
            sum((poly[j] * comb(j, k) * center ** (j - k)
                 for j in range(k, len(poly))), acb(0))
            for k in range(len(poly))
        ]
        lead = expansion[1].abs_lower() * radius
        rest = sum((p.abs_upper() * radius ** k
                    for k, p in enumerate(expansion) if k != 1), arb(0))
        assert lead > rest, f"Rouché bound failed at {center}"
        margins.append((lead - rest).lower())
    return margins


def nonconvex_bound():
    cs = [arb(float(line)) for line in (RESULTS / "nonconvex_radius_coefficients.txt").read_text().split()]
    derivative = sum((k * c.abs_upper() for k, c in enumerate(cs)), arb(0))
    count = 1024
    peak = max(
        sum((c * (arb(2 * j * k) / count).cos_pi()
             for k, c in enumerate(cs)), arb(0)).upper()
        for j in range(count)
    )
    return (peak + derivative * arb.pi() / count).upper()


def main():
    with (RESULTS / "arb_certificates.csv").open("w") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["case", "polynomial", "degree_bound", "disjoint_discs",
                      "region", "min_rouche_margin_lower_bound", "working_bits"])
        for case, bound in [
            ("exp_square2", (arb(8)).sqrt()),
            ("sqrt_disk3", arb(3)),
            ("sqrt_disk4", arb(4)),
            ("log_nonconvex", nonconvex_bound()),
        ]:
            rows = [r for r in load("supports") if r["case"] == case]
            s = [binary(r, "re", "im") for r in rows]
            w = [binary(r, "weight_re", "weight_im") for r in rows]
            q = barycentric_polynomial(s, w)
            centers = [binary(r, "re", "im") for r in load("poles") if r["case"] == case]
            radii = [arb(1) / 1000 for _ in centers]
            margins = certify_discs(q, centers, radii)
            assert all(c.abs_lower() - r > bound for c, r in zip(centers, radii))
            out.writerow([case, "denominator", len(q) - 1, len(centers),
                          "strictly_outside_domain", min(margins), ctx.prec])
            print(f"{case}: all {len(centers)} denominator roots certified outside the domain")

            if not case.startswith("sqrt_disk"):
                continue
            a = acb(3.5, 3.5)
            t_nodes = [-(a - z).sqrt() for z in s]
            polynomial = barycentric_polynomial(t_nodes, [-v for v in w])
            centers = [binary(r, "t_re", "t_im") for r in load("sqrt_algebraic_crosscheck")
                       if r["case"] == case]
            margins = certify_discs(polynomial, centers, radii)
            for center, radius in zip(centers, radii):
                assert center.real > radius
                assert (a - center**2).abs_upper() + (2*center.abs_upper()+radius)*radius < bound
            out.writerow([case, "sqrt_analytic_lift_residual", len(polynomial) - 1, len(centers),
                          "principal_sheet_and_strictly_inside_disk", min(margins), ctx.prec])
            print(f"{case}: all {len(centers)} analytic-lift residual roots certified inside the disk")

            # The actual stored values break exact support interpolation of the
            # ideal target. Count their interior roots on the same inset as
            # crosscheck_stored.py, separating the seven near-support roots.
            stored_values = [binary(r, "value_re", "value_im") for r in rows]
            p = barycentric_polynomial(s, [v * weight for v, weight in zip(stored_values, w)])
            t_q = [acb(0)] + compose_quadratic(q, a)
            t_p = compose_quadratic(p, a) + [acb(0)]
            error_poly = [u - v for u, v in zip(t_q, t_p)]
            # Round Arb support centers to exact binary64 numbers. The accuracy
            # of this guess is subsequently checked by the interval inequality.
            boundary_centers = [acb(float(t.real.mid()), float(t.imag.mid())) for t in [-x for x in t_nodes]]
            all_centers = centers + boundary_centers
            margins = certify_discs(error_poly, all_centers, [radii[0]] * len(all_centers))
            inset = arb(98) / 100 * bound
            for j, center in enumerate(all_centers):
                radius = radii[0]
                variation = (2*center.abs_upper()+radius)*radius
                assert center.real > radius
                if j < len(centers):
                    assert (a - center**2).abs_upper() + variation < inset
                else:
                    assert (a - center**2).abs_lower() - variation > inset
            out.writerow([case, "stored_sqrt_error_numerator", len(error_poly) - 1, len(all_centers),
                          "6_inside_inset_and_7_outside_inset", min(margins), ctx.prec])
            print(f"{case}: six stored-value roots certified on the 0.98 inset, seven outside it")


if __name__ == "__main__":
    main()

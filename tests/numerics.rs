use aaa_factor2::{
    C,
    aaa::{Options, Rational, fit, polynomial, smallest_right_singular_vector},
    domains::{Domain, Sampling},
    poles,
    residual::{Evaluation, Residual, Target},
    roots, winding,
};

fn close(a: C, b: C, tolerance: f64) {
    assert!((a - b).norm() <= tolerance, "{a:?} vs {b:?}");
}

fn exp_fit() -> Rational {
    let z = Domain::Square(2.0).samples(192, Sampling::Uniform, 0);
    let f: Vec<_> = z.iter().map(|&x| x.exp()).collect();
    fit(
        &z,
        &f,
        Options {
            degree: 5,
            tolerance: 0.0,
        },
    )
    .unwrap()
    .rational
}

#[test]
fn interpolates_supports_exactly() {
    let r = exp_fit();
    for (z, value) in r.nodes.iter().zip(&r.values) {
        assert_eq!(*value, r.eval(*z));
        close(r.eval(*z + 1e-14), *value, 1e-12);
    }
}

#[test]
fn polynomial_and_barycentric_forms_agree() {
    let r = exp_fit();
    let (p, q) = r.polynomials(2.0);
    for x in [C::new(0.2, 0.9), C::new(1.2, -0.03)] {
        close(
            r.eval(x),
            polynomial(&p, x / 2.0) / polynomial(&q, x / 2.0),
            2e-13,
        );
        close(r.denominator(x).0 / 32.0, polynomial(&q, x / 2.0), 5e-14);
    }
}

#[test]
fn analytic_factorization_and_support_limits() {
    let r = exp_fit();
    let residual = Residual {
        fit: &r,
        target: Target::Exp,
    };
    for x in [C::new(-1.0, 0.7), C::new(1.2, -0.03)] {
        close(x.exp() - r.eval(x), residual.error(x), 1e-13);
    }
    let s = C::new(-0.3, 0.6);
    close(Target::Exp.divided(s, s).0, s.exp(), 1e-15);
    let a = C::new(2.0, 0.3);
    close(Target::Log(a).divided(s, s).0, -1.0 / (a - s), 1e-15);
    close(
        Target::Sqrt(a).divided(s, s).0,
        -0.5 / (a - s).sqrt(),
        1e-15,
    );
}

#[test]
fn direct_complex_svd_uses_the_conjugated_right_vector() {
    // The two columns are v and i*v. The smallest right vector is
    // proportional to (-i,1); the nonzero singular value is sqrt(2)*||v||.
    let v = [C::new(1.0, 2.0), C::new(-3.0, 1.0), C::new(0.0, 1.0)];
    let data = v.into_iter().chain(v.map(|x| C::i() * x)).collect();
    let (w, sigma) = smallest_right_singular_vector(data, 3, 2).unwrap();
    assert!((sigma[0] - 32.0_f64.sqrt()).abs() < 1e-13);
    assert!(sigma[1] < 1e-13);
    assert!((w.iter().map(|x| x.norm_sqr()).sum::<f64>() - 1.0).abs() < 1e-14);
    close(w[0] + C::i() * w[1], C::default(), 1e-14);
}

#[test]
fn exact_rational_recovery_and_pole_residue() {
    let a = C::new(1.5, 0.25);
    let target = Target::Rational(a);
    let z = Domain::Disk(1.0).samples(128, Sampling::Uniform, 0);
    let f: Vec<_> = z.iter().map(|&x| target.value(x)).collect();
    let result = fit(
        &z,
        &f,
        Options {
            degree: 10,
            tolerance: 1e-13,
        },
    )
    .unwrap();
    assert_eq!(result.stop, "tolerance");
    let r = result.rational;
    let spec = poles::spectrum(&r, 1.0).unwrap();
    assert_eq!(r.nodes.len(), 2);
    assert_eq!(spec.numerator_degree, Some(1));
    assert_eq!(spec.denominator_degree, Some(1));
    assert_eq!(spec.poles.len(), 1);
    close(spec.poles[0].position, a, 1e-13);
    close(spec.poles[0].residue, C::new(0.7, 0.0), 1e-13);
    close(spec.zeros[0], a - 0.7, 1e-13);
    close(r.eval(C::i() / 3.0), target.value(C::i() / 3.0), 1e-13);
}

#[test]
fn zero_weight_and_removable_singularity() {
    let r = Rational {
        nodes: vec![C::new(-1.0, 0.0), C::new(1.0, 0.0), C::new(0.0, 2.0)],
        values: vec![C::new(2.0, 0.0), C::new(2.0, 0.0), C::new(2.0, 0.0)],
        weights: vec![C::new(1.0, 0.0), C::new(1.0, 0.0), C::default()],
    };
    close(r.eval(r.nodes[2]), C::new(2.0, 0.0), 1e-15);
    close(r.eval(C::default()), C::new(2.0, 0.0), 1e-15);
    let spec = poles::spectrum(&r, 1.0).unwrap();
    assert!(spec.poles.iter().all(|p| p.doublet));
}

#[test]
fn finds_and_isolates_analytical_roots() {
    let g = |x: C| Evaluation {
        value: x * x - 0.25,
        derivative: 2.0 * x,
        noise: 1e-16,
    };
    let mut candidates = Vec::new();
    roots::search(&g, 1.0, 7, |x| x.norm() < 1.0, &mut candidates);
    roots::isolate(&g, 1.0, |x| 1.0 - x.norm(), &mut candidates);
    assert_eq!(candidates.len(), 2);
    assert!(candidates.iter().all(|r| r.multiplicity == Some(1)));
    for r in candidates {
        close(r.position, C::new(r.position.re.signum() * 0.5, 0.0), 1e-13);
    }
}

#[test]
fn oriented_argument_principle_counts_and_flags_unreliable_inputs() {
    let domain = Domain::Annulus {
        inner: 0.5,
        outer: 2.0,
    };
    let g = |z: C| Evaluation {
        value: z * (z - 1.0),
        derivative: 2.0 * z - 1.0,
        noise: 1e-15,
    };
    let outer = winding::count(|t| domain.contour(0, t), g, 32, 512);
    let inner = winding::count(|t| domain.contour(1, t), g, 32, 512);
    assert_eq!(outer.count, Some(2));
    assert_eq!(inner.count, Some(-1));
    let disk = Domain::Disk(1.0);
    let on_boundary = winding::count(|t| disk.contour(0, t), g, 16, 256);
    assert_eq!(on_boundary.count, None);
    let uncertain = winding::count(
        |t| disk.contour(0, t),
        |z| Evaluation {
            value: 1e-18 * z,
            derivative: C::new(1e-18, 0.0),
            noise: 1e-14,
        },
        16,
        256,
    );
    assert_eq!(uncertain.count, None);
    assert_eq!(uncertain.reason, "contour_cancellation");
}

#[test]
fn aaa_counterexample_with_no_extra_interior_zero() {
    // Three unit-circle points with distinct squared values. The third
    // interpolation condition follows from the one-row Loewner nullspace.
    let z = [C::new(1.0, 0.0), C::i(), C::new(0.6, 0.8)];
    let f = z.map(|x| x * x);
    let fitted = fit(
        &z,
        &f,
        Options {
            degree: 1,
            tolerance: 0.0,
        },
    )
    .unwrap();
    let r = fitted.rational;
    let spec = poles::spectrum(&r, 1.0).unwrap();
    assert_eq!(spec.denominator_degree, Some(1));
    close(spec.poles[0].position, z.iter().sum(), 1e-13);
    let residual = Residual {
        fit: &r,
        target: Target::Polynomial(2),
    };
    let unused = (0..3).find(|i| !fitted.indices.contains(i)).unwrap();
    close(residual.evaluate(z[unused]).value, C::default(), 1e-13);
    let contour = winding::count(
        |t| Domain::Disk(0.9).contour(0, t),
        |x| residual.evaluate(x),
        32,
        512,
    );
    assert_eq!(contour.count, Some(0));
}

#[test]
fn log_divided_difference_derivative_agrees_across_the_series_switch() {
    let a = C::new(2.0, 1.0);
    let s = C::new(0.0, 0.3);
    let f = Target::Log(a);
    for ratio in [0.15, 0.249, 0.251, 0.7] {
        let x = s + ratio * (a - s);
        let h = 1e-5;
        let slope = (f.divided(x + h, s).0 - f.divided(x - h, s).0) / (2.0 * h);
        close(slope, f.divided(x, s).1, 2e-10);
    }
}

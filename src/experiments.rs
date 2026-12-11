use crate::{
    C, aaa,
    domains::{Domain, Sampling},
    poles,
    residual::{Residual, Target},
    roots, winding,
};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
};

const SEED: u64 = 0x5eed_fa02;
const DENSITIES: [usize; 6] = [128, 256, 512, 1024, 2048, 4096];
const FIGURE5: [Case; 4] = [
    Case {
        name: "exp_square2",
        target: Target::Exp,
        domain: Domain::Square(2.0),
    },
    Case {
        name: "sqrt_disk3",
        target: Target::Sqrt(C::new(3.5, 3.5)),
        domain: Domain::Disk(3.0),
    },
    Case {
        name: "sqrt_disk4",
        target: Target::Sqrt(C::new(3.5, 3.5)),
        domain: Domain::Disk(4.0),
    },
    Case {
        name: "log_nonconvex",
        target: Target::Log(C::new(5.0, 0.0)),
        domain: Domain::Nonconvex,
    },
];
const EXTENDED: [Case; 7] = [
    Case {
        name: "exp_disk1",
        target: Target::Exp,
        domain: Domain::Disk(1.0),
    },
    Case {
        name: "near_pole_disk",
        target: Target::ExpPole(C::new(1.07, 0.3)),
        domain: Domain::Disk(1.0),
    },
    Case {
        name: "near_log_disk",
        target: Target::Log(C::new(1.08, -0.13)),
        domain: Domain::Disk(1.0),
    },
    Case {
        name: "pole_in_hole",
        target: Target::ExpPole(C::new(0.1, 0.16)),
        domain: Domain::Annulus {
            inner: 0.65,
            outer: 2.0,
        },
    },
    Case {
        name: "exact_rational",
        target: Target::Rational(C::new(1.5, 0.21)),
        domain: Domain::Disk(1.0),
    },
    Case {
        name: "polynomial2",
        target: Target::Polynomial(2),
        domain: Domain::Disk(1.0),
    },
    Case {
        name: "polynomial9",
        target: Target::Polynomial(9),
        domain: Domain::Square(1.0),
    },
];

#[derive(Clone, Copy)]
struct Case {
    name: &'static str,
    target: Target,
    domain: Domain,
}

pub fn run(mode: &str) -> io::Result<()> {
    std::fs::create_dir_all("results")?;
    match mode {
        "reproduce" => {
            let mut output = Output::new("figure5", "")?;
            for case in FIGURE5 {
                output.run(case, 6, 2048, Sampling::Uniform, 0.0, SEED)?;
            }
            output.flush()?;
            sqrt_transform()?;
        }
        "precision-baseline" => {
            let mut output = Output::new("precision_baseline", "precision_baseline_")?;
            for n in [8, 12] {
                output.run(EXTENDED[0], n, 128, Sampling::Uniform, 0.0, SEED)?;
            }
            output.flush()?;
        }
        "sweep" => {
            let mut degree = Output::new("degree_sweep", "degree_")?;
            for case in FIGURE5.into_iter().chain(EXTENDED) {
                for n in 1..=20 {
                    degree.run(case, n, 1024, Sampling::Uniform, 0.0, SEED)?;
                }
                degree.run(case, 20, 1024, Sampling::Uniform, 1e-13, SEED)?;
            }
            degree.flush()?;
            let mut sampling = Output::new("sampling_sweep", "sampling_")?;
            for case in FIGURE5 {
                for count in DENSITIES {
                    for strategy in Sampling::ALL {
                        for n in [3, 6, 10] {
                            sampling.run(case, n, count, strategy, 0.0, SEED)?;
                        }
                    }
                }
            }
            sampling.flush()?;
        }
        _ => return Err(io::Error::other("expected reproduce or sweep")),
    }
    Ok(())
}

pub fn custom(args: &[String]) -> io::Result<()> {
    let usage = || io::Error::other("fit CASE DEGREE BOUNDARY_SAMPLES STRATEGY [TOLERANCE [SEED]]");
    if !(4..=6).contains(&args.len()) {
        return Err(usage());
    }
    let case = FIGURE5
        .into_iter()
        .chain(EXTENDED)
        .find(|c| c.name == args[0])
        .ok_or_else(usage)?;
    let degree: usize = args[1].parse().map_err(io::Error::other)?;
    let samples: usize = args[2].parse().map_err(io::Error::other)?;
    let sampling = Sampling::ALL
        .into_iter()
        .find(|s| s.name() == args[3])
        .ok_or_else(usage)?;
    let tolerance = args
        .get(4)
        .map_or(Ok(0.0), |x| x.parse())
        .map_err(io::Error::other)?;
    let seed = args
        .get(5)
        .map_or(Ok(SEED), |x| x.parse())
        .map_err(io::Error::other)?;
    std::fs::create_dir_all("results")?;
    let mut output = Output::new("custom_fit", "custom_")?;
    output.run(case, degree, samples, sampling, tolerance, seed)?;
    output.flush()
}

/// Independent algebraic cross-check specific to the square-root target.
fn sqrt_transform() -> io::Result<()> {
    let mut out = file("sqrt_algebraic_crosscheck")?;
    writeln!(
        out,
        "case,t_re,t_im,z_re,z_im,principal_sheet,interior,g_abs"
    )?;
    for case in FIGURE5 {
        let Target::Sqrt(a) = case.target else {
            continue;
        };
        let samples = case.domain.samples(2048, Sampling::Uniform, SEED);
        let values: Vec<_> = samples.iter().map(|&x| case.target.value(x)).collect();
        let r = aaa::fit(
            &samples,
            &values,
            aaa::Options {
                degree: 6,
                tolerance: 0.0,
            },
        )
        .map_err(io::Error::other)?
        .rational;
        let nodes: Vec<_> = r.nodes.iter().map(|&s| -(a - s).sqrt()).collect();
        let roots = poles::finite_roots(&nodes, &r.weights, 3.0).map_err(io::Error::other)?;
        let residual = Residual {
            fit: &r,
            target: case.target,
        };
        for t in roots {
            let z = a - t * t;
            writeln!(
                out,
                "{},{:.17e},{:.17e},{:.17e},{:.17e},{},{},{:.9e}",
                case.name,
                t.re,
                t.im,
                z.re,
                z.im,
                t.re > 0.0,
                case.domain.clearance(z) > 0.0,
                residual.evaluate(z).value.norm()
            )?;
        }
    }
    out.flush()
}

fn file(name: &str) -> io::Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create(format!("results/{name}.csv"))?))
}

struct Output {
    summary: BufWriter<File>,
    points: BufWriter<File>,
    poles: BufWriter<File>,
    support: BufWriter<File>,
    zeros: BufWriter<File>,
    contours: BufWriter<File>,
    reproduction: bool,
}

fn display<T: ToString>(value: Option<T>) -> String {
    value.map(|v| v.to_string()).unwrap_or_default()
}

impl Output {
    fn new(summary_name: &str, prefix: &str) -> io::Result<Self> {
        let mut this = Self {
            summary: file(summary_name)?,
            points: file(&format!("{prefix}interpolation_points"))?,
            poles: file(&format!("{prefix}poles"))?,
            support: file(&format!("{prefix}supports"))?,
            zeros: file(&format!("{prefix}numerator_zeros"))?,
            contours: file(&format!("{prefix}contours"))?,
            reproduction: summary_name == "figure5",
        };
        writeln!(
            this.summary,
            "case,id,degree,tolerance,p_degree_eff,q_degree_eff,supports,interior_supports,boundary_samples,total_samples,strategy,seed,verified_interior,isolated_interior,boundary_candidates,isolated_exterior,exterior_search_box,poles_inside,poles_outside,poles_near_boundary,doublets,analytic_numerical,max_boundary_error,max_interior_error,sample_error,stop,sigma_rel_min,sigma_rel_next,min_contour_signal,status,precision_bits,singular_values"
        )?;
        writeln!(
            this.points,
            "case,id,location,status,re,im,g_abs,error_abs,q_re,q_im,q_relative,uncertainty,multiplicity,isolation_radius,pole_distance,support_distance"
        )?;
        writeln!(
            this.poles,
            "case,id,location,re,im,residue_re,residue_im,simple_residue,multiplicity_hint,nearest_numerator_zero,doublet,q_backward_error"
        )?;
        writeln!(
            this.support,
            "case,id,order,sample_index,re,im,value_re,value_im,weight_re,weight_im,location"
        )?;
        writeln!(this.zeros, "case,id,re,im")?;
        writeln!(
            this.contours,
            "case,id,component,count,phase_turns,integral_re,integral_im,min_abs,min_signal,max_phase_step,panels,reason"
        )?;
        Ok(this)
    }

    fn flush(&mut self) -> io::Result<()> {
        for out in [
            &mut self.summary,
            &mut self.points,
            &mut self.poles,
            &mut self.support,
            &mut self.zeros,
            &mut self.contours,
        ] {
            out.flush()?;
        }
        Ok(())
    }

    fn run(
        &mut self,
        case: Case,
        n: usize,
        count: usize,
        sampling: Sampling,
        tol: f64,
        seed: u64,
    ) -> io::Result<()> {
        let id = format!("{}-n{n}-m{count}-{}-t{tol:.0e}", case.name, sampling.name());
        let z = case.domain.samples(count, sampling, seed);
        let f: Vec<_> = z.iter().map(|&x| case.target.value(x)).collect();
        let aaa::Fit {
            rational,
            singular_values,
            indices,
            error,
            stop,
        } = aaa::fit(
            &z,
            &f,
            aaa::Options {
                degree: n,
                tolerance: tol,
            },
        )
        .map_err(io::Error::other)?;
        let domain = case.domain;
        let scale = domain.bound();
        let name = case.name;
        let spec = poles::spectrum(&rational, scale).map_err(io::Error::other)?;
        let residual = Residual {
            fit: &rational,
            target: case.target,
        };
        let evaluate = |x| residual.evaluate(x);
        let inside = |x| domain.clearance(x) > 0.0;
        let location = |x: C, uncertainty: f64| {
            let d = domain.clearance(x);
            if d.abs() < (uncertainty * 8.0).max(1e-8 * scale) {
                "near_boundary"
            } else if d > 0.0 {
                "interior"
            } else {
                "exterior"
            }
        };

        let mut winding_total = Some(0);
        let mut signal = f64::INFINITY;
        for k in 0..domain.components() {
            let w = winding::count(|t| domain.contour(k, t), evaluate, 64, 8192);
            signal = signal.min(w.min_signal);
            winding_total = winding_total.zip(w.count).map(|(a, b)| a + b);
            writeln!(
                self.contours,
                "{name},{id},{k},{},{:.16e},{:.16e},{:.16e},{:.16e},{:.16e},{:.16e},{},{}",
                display(w.count),
                w.phase_turns,
                w.integral.re,
                w.integral.im,
                w.min_abs,
                w.min_signal,
                w.max_step,
                w.panels,
                w.reason
            )?;
        }

        let mut candidates = Vec::new();
        // In roundoff-dominated runs Newton candidates convey no stable information.
        if signal >= 2.0 {
            roots::search(&evaluate, scale, 9, inside, &mut candidates);
            roots::isolate(
                &evaluate,
                scale,
                |x| {
                    domain
                        .clearance(x)
                        .abs()
                        .min(case.target.analytic_clearance(x))
                },
                &mut candidates,
            );
            let found: i32 = candidates.iter().filter_map(|r| r.multiplicity).sum();
            if winding_total.is_some_and(|expected| expected > found) || self.reproduction {
                roots::search(&evaluate, scale, 23, inside, &mut candidates);
            }
        }
        let exterior_box = if self.reproduction {
            10.0
        } else {
            1.35 * scale
        };
        if signal >= 32.0 && (self.reproduction || n <= 10) {
            roots::search(
                &evaluate,
                exterior_box,
                if self.reproduction { 27 } else { 7 },
                |x| !inside(x) && x.re.abs().max(x.im.abs()) < exterior_box,
                &mut candidates,
            );
        }
        roots::isolate(
            &evaluate,
            scale,
            |x| {
                domain
                    .clearance(x)
                    .abs()
                    .min(case.target.analytic_clearance(x))
            },
            &mut candidates,
        );
        candidates.sort_by(|a, b| {
            a.position
                .re
                .total_cmp(&b.position.re)
                .then_with(|| a.position.im.total_cmp(&b.position.im))
        });

        let mut isolated_interior = 0;
        let mut boundary_candidates = 0;
        let mut isolated_exterior = 0;
        for root in &candidates {
            let x = root.position;
            let loc = location(x, root.uncertainty);
            let (q, q_scale) = rational.denominator(x);
            let qrel = q.norm() / q_scale;
            let pole_distance = spec
                .poles
                .iter()
                .map(|p| (p.position - x).norm())
                .fold(f64::INFINITY, f64::min);
            let support_distance = rational
                .nodes
                .iter()
                .map(|&s| (s - x).norm())
                .fold(f64::INFINITY, f64::min);
            let isolated = root.multiplicity.filter(|_| {
                qrel > 128.0 * f64::EPSILON
                    && pole_distance > (64.0 * root.uncertainty).max(1e-8 * scale)
                    && support_distance > (64.0 * root.uncertainty).max(1e-8 * scale)
                    && loc != "near_boundary"
            });
            match loc {
                "interior" => isolated_interior += isolated.unwrap_or(0),
                "near_boundary" => boundary_candidates += 1,
                _ => isolated_exterior += isolated.unwrap_or(0),
            }
            let status = if isolated.is_some() {
                "locally_isolated"
            } else {
                "candidate_unresolved"
            };
            writeln!(
                self.points,
                "{name},{id},{loc},{status},{:.17e},{:.17e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{},{:.9e},{:.9e},{:.9e}",
                x.re,
                x.im,
                root.residual,
                residual.error(x).norm(),
                q.re,
                q.im,
                qrel,
                root.uncertainty,
                display(isolated),
                root.isolation_radius,
                pole_distance,
                support_distance
            )?;
        }
        let mut poles_inside = 0;
        let mut poles_outside = 0;
        let mut poles_near = 0;
        let mut doublets = 0;
        for p in &spec.poles {
            let loc = location(p.position, 0.0);
            match loc {
                "interior" => poles_inside += 1,
                "exterior" => poles_outside += 1,
                _ => poles_near += 1,
            }
            doublets += usize::from(p.doublet);
            writeln!(
                self.poles,
                "{name},{id},{loc},{:.17e},{:.17e},{:.9e},{:.9e},{},{},{:.9e},{},{:.9e}",
                p.position.re,
                p.position.im,
                p.residue.re,
                p.residue.im,
                p.simple_residue,
                p.multiplicity_hint,
                p.nearest_zero,
                p.doublet,
                p.backward_error
            )?;
        }
        for x in &spec.zeros {
            writeln!(self.zeros, "{name},{id},{:.17e},{:.17e}", x.re, x.im)?;
        }
        let mut interior_supports = 0;
        for (order, ((&x, &v), &w)) in rational
            .nodes
            .iter()
            .zip(&rational.values)
            .zip(&rational.weights)
            .enumerate()
        {
            let loc = location(x, 0.0);
            interior_supports += usize::from(loc == "interior");
            writeln!(
                self.support,
                "{name},{id},{order},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{loc}",
                indices[order], x.re, x.im, v.re, v.im, w.re, w.im
            )?;
        }

        let q_reliable = spec.denominator_degree == Some(spec.poles.len())
            && spec.poles.iter().all(|p| p.backward_error < 1e-8);
        let analytic = q_reliable && poles_inside + poles_near == 0;
        let sigma = singular_values[0];
        let sigma_rel_min = singular_values.last().copied().unwrap_or(0.0) / sigma;
        let sigma_rel_next = singular_values
            .iter()
            .rev()
            .nth(1)
            .copied()
            .unwrap_or(sigma)
            / sigma;
        let resolved = winding_total == Some(isolated_interior)
            && analytic
            && boundary_candidates == 0
            && signal >= 32.0;
        let status = if resolved {
            "verified_numerically"
        } else if winding_total.is_none() {
            "unresolved_contour"
        } else if poles_inside + poles_near > 0 {
            "pole_or_doublet_in_domain"
        } else if !q_reliable {
            "unresolved_denominator_degree"
        } else {
            "winding_newton_mismatch"
        };
        let (boundary, interior) = errors(&residual, domain);
        let singular_values = singular_values
            .iter()
            .map(|v| format!("{v:.16e}"))
            .collect::<Vec<_>>()
            .join(";");
        let exterior_count = if signal >= 32.0 && (self.reproduction || n <= 10) {
            isolated_exterior.to_string()
        } else {
            String::new()
        };
        writeln!(
            self.summary,
            "{name},{id},{n},{tol:.1e},{},{},{},{interior_supports},{count},{},{},{seed},{},{isolated_interior},{boundary_candidates},{exterior_count},{exterior_box},{poles_inside},{poles_outside},{poles_near},{doublets},{analytic},{boundary:.10e},{interior:.10e},{error:.10e},{stop},{sigma_rel_min:.9e},{sigma_rel_next:.9e},{signal:.9e},{status},53,{singular_values}",
            display(spec.numerator_degree),
            display(spec.denominator_degree),
            rational.nodes.len(),
            z.len(),
            sampling.name(),
            display(resolved.then_some(isolated_interior))
        )?;
        if self.reproduction {
            println!(
                "{name}: supports={} extra={} exterior poles={} boundary_error={boundary:.3e} [{status}]",
                rational.nodes.len(),
                display(resolved.then_some(isolated_interior)),
                poles_outside
            );
            crate::figures::fit_plot(name, domain, &residual, &candidates, &spec.poles)?;
        }
        Ok(())
    }
}

fn errors(residual: &Residual<'_>, domain: Domain) -> (f64, f64) {
    // Direct f-r here measures the stored approximant and avoids conflating it
    // with the tiny difference from exactly reconstructing f(s).
    let evaluate = |x| (residual.target.value(x) - residual.fit.eval(x)).norm();
    let mut boundary: f64 = 0.0;
    for k in 0..domain.components() {
        for i in 0..2048 {
            let x = domain.contour(k, (i as f64 + 0.5) / 2048.0).0;
            boundary = boundary.max(evaluate(x));
        }
    }
    let mut interior: f64 = 0.0;
    let scale = domain.bound();
    for y in 0..31 {
        for x in 0..31 {
            let z = scale * C::new((x as f64 - 15.0) / 15.0, (y as f64 - 15.0) / 15.0);
            if domain.clearance(z) > 0.0 {
                interior = interior.max(evaluate(z));
            }
        }
    }
    (boundary, interior)
}

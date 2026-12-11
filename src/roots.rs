use crate::{C, residual::Evaluation, winding};
use std::f64::consts::TAU;

#[derive(Clone, Debug)]
pub struct Root {
    pub position: C,
    pub residual: f64,
    pub uncertainty: f64,
    pub multiplicity: Option<i32>,
    pub isolation_radius: f64,
}

pub fn newton(function: &impl Fn(C) -> Evaluation, seed: C, bound: f64) -> Option<Root> {
    let mut z = seed;
    for _ in 0..40 {
        let v = function(z);
        if !v.value.is_finite() || !v.derivative.is_finite() || v.derivative.norm() == 0.0 {
            return None;
        }
        let step = v.value / v.derivative;
        let uncertainty = v.noise / v.derivative.norm();
        if step.norm() <= (8.0 * uncertainty).max(2e-14 * (1.0 + z.norm())) {
            if uncertainty > 0.02 * bound {
                return None;
            }
            return Some(Root {
                position: z,
                residual: v.value.norm(),
                uncertainty: uncertainty + step.norm() + f64::EPSILON * (1.0 + z.norm()),
                multiplicity: None,
                isolation_radius: f64::NAN,
            });
        }
        let mut shrink = 1.0;
        let mut next = z - step;
        for _ in 0..8 {
            if next.norm() <= bound && function(next).value.norm() < v.value.norm() {
                break;
            }
            shrink *= 0.5;
            next = z - shrink * step;
        }
        if !next.is_finite() || next.norm() > bound || next == z {
            return None;
        }
        z = next;
    }
    None
}

pub fn search(
    function: &impl Fn(C) -> Evaluation,
    bound: f64,
    grid: usize,
    keep: impl Fn(C) -> bool,
    roots: &mut Vec<Root>,
) {
    for y in 0..grid {
        for x in 0..grid {
            let seed = bound
                * C::new(
                    (2 * x + 1) as f64 / grid as f64 - 1.0,
                    (2 * y + 1) as f64 / grid as f64 - 1.0,
                );
            if !keep(seed) {
                continue;
            }
            if let Some(candidate) = newton(function, seed, 3.0 * bound)
                && keep(candidate.position)
            {
                let existing = roots.iter_mut().find(|r| {
                    (candidate.position - r.position).norm()
                        < (8.0 * (candidate.uncertainty + r.uncertainty)).max(1e-8 * bound)
                });
                match existing {
                    Some(r) if candidate.uncertainty < r.uncertainty => *r = candidate,
                    Some(_) => {}
                    None => roots.push(candidate),
                }
            }
        }
    }
}

pub fn isolate(
    function: &impl Fn(C) -> Evaluation,
    scale: f64,
    clearance: impl Fn(C) -> f64,
    roots: &mut [Root],
) {
    let positions: Vec<_> = roots.iter().map(|r| r.position).collect();
    for root in roots {
        let nearest = positions
            .iter()
            .filter(|&&z| z != root.position)
            .map(|&z| (z - root.position).norm())
            .fold(f64::INFINITY, f64::min);
        let radius = (0.04 * scale)
            .min(0.3 * nearest)
            .min(0.20 * clearance(root.position).abs());
        if radius < 24.0 * root.uncertainty || radius <= 0.0 {
            continue;
        }
        let contour = |t: f64| {
            let u = C::from_polar(radius, TAU * t);
            (root.position + u, TAU * C::i() * u)
        };
        let winding = winding::count(contour, function, 12, 192);
        root.multiplicity = winding.count.filter(|&n| n > 0);
        root.isolation_radius = radius;
    }
}

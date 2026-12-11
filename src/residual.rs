use crate::{C, aaa::Rational, compensated_sum};

#[derive(Clone, Copy, Debug)]
pub enum Target {
    Exp,
    Sqrt(C),
    Log(C),
    ExpPole(C),
    Rational(C),
    Polynomial(u32),
}

impl Target {
    pub fn analytic_clearance(self, z: C) -> f64 {
        match self {
            Self::Sqrt(a) | Self::Log(a) if z.re >= a.re => (z.im - a.im).abs(),
            Self::ExpPole(a) | Self::Rational(a) | Self::Sqrt(a) | Self::Log(a) => (z - a).norm(),
            _ => f64::INFINITY,
        }
    }

    pub fn value(self, z: C) -> C {
        match self {
            Self::Exp => z.exp(),
            Self::Sqrt(a) => (a - z).sqrt(),
            Self::Log(a) => (a - z).ln(),
            Self::ExpPole(a) => z.exp() + 0.08 / (z - a),
            Self::Rational(a) => 1.0 + 0.7 / (z - a),
            Self::Polynomial(m) => z.powu(m),
        }
    }

    /// (divided difference, its derivative with respect to z).
    pub fn divided(self, z: C, s: C) -> (C, C) {
        let d = z - s;
        match self {
            Self::Exp => exp_divided(z, s),
            Self::Sqrt(a) => {
                let u = (a - z).sqrt();
                let v = (a - s).sqrt();
                let g = -1.0 / (u + v);
                (g, -g * g / (2.0 * u))
            }
            Self::Log(a) => {
                let v = a - s;
                let x = d / v;
                if x.norm() < 0.25 && ((a - z).arg() - v.arg()).abs() < std::f64::consts::PI {
                    let (g, dg) = series(x, 1.0, |j, _| 1.0 / (j + 1) as f64);
                    return (-g / v, -dg / (v * v));
                }
                let g = ((a - z).ln() - v.ln()) / d;
                (g, (-1.0 / (a - z) - g) / d)
            }
            Self::ExpPole(a) | Self::Rational(a) => {
                let (base, derivative, residue) = if matches!(self, Self::ExpPole(_)) {
                    let (g, dg) = exp_divided(z, s);
                    (g, dg, 0.08)
                } else {
                    (C::default(), C::default(), 0.7)
                };
                let pole = -residue / ((z - a) * (s - a));
                (base + pole, derivative - pole / (z - a))
            }
            Self::Polynomial(m) => {
                let mut g = C::default();
                let mut dg = g;
                let mut power = C::new(1.0, 0.0);
                for _ in 0..m {
                    dg = dg * z + g;
                    g = g * z + power;
                    power *= s;
                }
                (g, dg)
            }
        }
    }
}

fn exp_divided(z: C, s: C) -> (C, C) {
    let x = z - s;
    if x.norm() < 0.5 {
        let (g, dg) = series(x, 1.0, |j, previous| previous / (j + 1) as f64);
        let e = s.exp();
        (e * g, e * dg)
    } else {
        let e = z.exp();
        let g = (e - s.exp()) / x;
        (g, (e - g) / x)
    }
}

fn series(x: C, constant: f64, next: impl Fn(usize, f64) -> f64) -> (C, C) {
    let mut value = C::new(constant, 0.0);
    let mut derivative = C::default();
    let mut power = C::new(1.0, 0.0);
    let mut coefficient = constant;
    for j in 1..=35 {
        coefficient = next(j, coefficient);
        derivative += (j as f64 * coefficient) * power;
        power *= x;
        value += coefficient * power;
    }
    (value, derivative)
}

#[derive(Clone, Copy)]
pub struct Evaluation {
    pub value: C,
    pub derivative: C,
    /// Conservative comparison scale for floating-point diagnostics, not a bound.
    pub noise: f64,
}

pub struct Residual<'a> {
    pub fit: &'a Rational,
    pub target: Target,
}

impl Residual<'_> {
    pub fn evaluate(&self, z: C) -> Evaluation {
        let terms = self
            .fit
            .nodes
            .iter()
            .zip(&self.fit.weights)
            .map(|(&s, &w)| {
                let (dd, derivative) = self.target.divided(z, s);
                (w * dd, w * derivative)
            });
        Evaluation {
            value: compensated_sum(terms.clone().map(|(g, _)| g)),
            derivative: compensated_sum(terms.clone().map(|(_, g)| g)),
            noise: (16.0 * f64::EPSILON) * terms.map(|(g, _)| g.norm()).sum::<f64>(),
        }
    }

    /// Use the factorization rather than subtracting two nearly equal values.
    pub fn error(&self, z: C) -> C {
        if self.fit.nodes.contains(&z) {
            return self.target.value(z) - self.fit.eval(z);
        }
        let omega = self.fit.nodes.iter().map(|&s| z - s).product::<C>();
        omega * self.evaluate(z).value / self.fit.denominator(z).0
    }
}

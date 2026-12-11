use crate::{C, compensated_sum, lapack};

#[derive(Clone, Copy)]
pub struct Options {
    pub degree: usize,
    /// Relative to the largest magnitude among the supplied values.
    pub tolerance: f64,
}

#[derive(Clone, Debug)]
pub struct Rational {
    pub nodes: Vec<C>,
    pub values: Vec<C>,
    pub weights: Vec<C>,
}

pub struct Fit {
    pub rational: Rational,
    pub singular_values: Vec<f64>,
    pub indices: Vec<usize>,
    pub error: f64,
    pub stop: &'static str,
}

pub fn smallest_right_singular_vector(
    matrix: Vec<C>,
    rows: usize,
    columns: usize,
) -> Result<(Vec<C>, Vec<f64>), String> {
    lapack::smallest_vector(matrix, rows, columns)
}

pub fn fit(z: &[C], f: &[C], options: Options) -> Result<Fit, String> {
    if z.len() != f.len()
        || options.degree.saturating_add(1) >= z.len()
        || !options.tolerance.is_finite()
        || options.tolerance < 0.0
        || z.iter().chain(f).any(|v| !v.is_finite())
    {
        return Err("invalid AAA inputs".into());
    }
    let mut unique = std::collections::HashSet::new();
    let bits = |x: f64| if x == 0.0 { 0 } else { x.to_bits() };
    if z.iter().any(|v| !unique.insert((bits(v.re), bits(v.im)))) {
        return Err("duplicate AAA samples".into());
    }
    let mut available: Vec<_> = (0..z.len()).collect();
    let mut indices = Vec::new();
    let mean = compensated_sum(f.iter().copied()) / z.len() as f64;
    let target = options.tolerance * f.iter().map(|x| x.norm()).fold(0.0, f64::max);
    let mut errors: Vec<_> = f.iter().map(|v| (*v - mean).norm()).collect();
    for n in 0..=options.degree {
        let pos = (1..available.len()).fold(0, |best, i| {
            if errors[available[i]] > errors[available[best]] {
                i
            } else {
                best
            }
        });
        indices.push(available.remove(pos));
        let mut loewner = Vec::with_capacity(available.len() * indices.len());
        for &j in &indices {
            loewner.extend(available.iter().map(|&i| (f[i] - f[j]) / (z[i] - z[j])));
        }
        if loewner.iter().any(|x| !x.is_finite()) {
            return Err("nonfinite Loewner entry".into());
        }
        let (weights, singular_values) =
            smallest_right_singular_vector(loewner, available.len(), indices.len())?;
        let rational = Rational {
            nodes: indices.iter().map(|&j| z[j]).collect(),
            values: indices.iter().map(|&j| f[j]).collect(),
            weights,
        };
        let mut error: f64 = 0.0;
        for &i in &available {
            let magnitude = (f[i] - rational.eval(z[i])).norm();
            errors[i] = if magnitude.is_finite() {
                magnitude
            } else {
                f64::INFINITY
            };
            error = error.max(errors[i]);
        }
        if error <= target || n == options.degree {
            return Ok(Fit {
                rational,
                singular_values,
                indices,
                error,
                stop: if error <= target {
                    "tolerance"
                } else {
                    "degree_cap"
                },
            });
        }
    }
    unreachable!()
}

impl Rational {
    pub fn eval(&self, z: C) -> C {
        let nearest = self
            .nodes
            .iter()
            .zip(&self.weights)
            .filter(|(_, w)| **w != C::default())
            .min_by(|(a, _), (b, _)| (z - **a).norm().total_cmp(&(z - **b).norm()));
        let Some((&node, _)) = nearest else {
            return C::new(f64::NAN, f64::NAN);
        };
        if let Some(index) = self
            .nodes
            .iter()
            .zip(&self.weights)
            .position(|(&s, &w)| z == s && w != C::default())
        {
            return self.values[index];
        }
        let scale = z - node;
        let terms = self
            .nodes
            .iter()
            .zip(&self.weights)
            .filter(|(_, w)| **w != C::default())
            .map(|(&s, &w)| w * (scale / (z - s)));
        let den = compensated_sum(terms.clone());
        let num = compensated_sum(
            self.nodes
                .iter()
                .zip(&self.weights)
                .zip(&self.values)
                .filter(|((_, w), _)| **w != C::default())
                .map(|((&s, &w), &f)| w * (scale / (z - s)) * f),
        );
        if den == C::default() && num == C::default() {
            let (p, q) = self.polynomials(1.0);
            return removable_value(&p, &q, z);
        }
        num / den
    }

    /// Numerator and denominator in x=z/scale, in ascending coefficient order.
    pub fn polynomials(&self, scale: f64) -> (Vec<C>, Vec<C>) {
        let mut p = vec![C::default(); self.nodes.len()];
        let mut q = p.clone();
        for (j, (&w, &f)) in self.weights.iter().zip(&self.values).enumerate() {
            let mut basis = vec![C::new(1.0, 0.0)];
            for (k, &s) in self.nodes.iter().enumerate() {
                if j != k {
                    basis.push(C::default());
                    for i in (1..basis.len()).rev() {
                        basis[i] = basis[i - 1] - (s / scale) * basis[i];
                    }
                    basis[0] *= -s / scale;
                }
            }
            for ((a, b), coefficient) in p.iter_mut().zip(&mut q).zip(basis) {
                *a += coefficient * w * f;
                *b += coefficient * w;
            }
        }
        (p, q)
    }

    /// Polynomial value and sum of individual term magnitudes, without monomial expansion.
    pub fn denominator(&self, z: C) -> (C, f64) {
        let terms: Vec<_> = self
            .weights
            .iter()
            .enumerate()
            .map(|(j, &w)| {
                self.nodes
                    .iter()
                    .enumerate()
                    .filter(|(k, _)| *k != j)
                    .fold(w, |prod, (_, &s)| prod * (z - s))
            })
            .collect();
        (
            compensated_sum(terms.iter().copied()),
            terms.iter().map(|t| t.norm()).sum(),
        )
    }
}

pub fn polynomial(coefficients: &[C], z: C) -> C {
    coefficients
        .iter()
        .rev()
        .fold(C::default(), |value, &a| value * z + a)
}

fn removable_value(p: &[C], q: &[C], z: C) -> C {
    let mut p = p.to_vec();
    let mut q = q.to_vec();
    while !q.is_empty() {
        let a = polynomial(&p, z);
        let b = polynomial(&q, z);
        if a != C::default() || b != C::default() {
            return a / b;
        }
        for v in [&mut p, &mut q] {
            for k in 1..v.len() {
                v[k - 1] = v[k] * k as f64;
            }
            v.pop();
        }
    }
    C::new(f64::NAN, f64::NAN)
}

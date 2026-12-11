use crate::{C, aaa::Rational, compensated_sum, lapack};

#[derive(Clone, Debug)]
pub struct Pole {
    pub position: C,
    pub residue: C,
    pub multiplicity_hint: usize,
    pub simple_residue: bool,
    pub nearest_zero: f64,
    pub doublet: bool,
    pub backward_error: f64,
}

pub struct Spectrum {
    pub poles: Vec<Pole>,
    pub zeros: Vec<C>,
    pub numerator_degree: Option<usize>,
    pub denominator_degree: Option<usize>,
}

pub(crate) fn finite_roots(nodes: &[C], weights: &[C], scale: f64) -> Result<Vec<C>, String> {
    let size = nodes.len() + 1;
    let mut a = vec![C::default(); size * size];
    let mut b = a.clone();
    let max_weight = weights.iter().map(|w| w.norm()).fold(0.0, f64::max);
    if max_weight == 0.0 {
        return Ok(Vec::new());
    }
    for (j, (&node, &weight)) in nodes.iter().zip(weights).enumerate() {
        let index = j + 1;
        a[index] = C::new(1.0, 0.0);
        a[index * size] = weight / max_weight;
        a[index * (size + 1)] = node / scale;
        b[index * (size + 1)] = C::new(1.0, 0.0);
    }
    let mut roots: Vec<_> = lapack::generalized_eigenvalues(a, b, size)?
        .into_iter()
        .filter(|(alpha, beta)| beta.norm() > 32.0 * f64::EPSILON * alpha.norm())
        .map(|(alpha, beta)| scale * (alpha / beta))
        .collect();
    roots.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| a.im.total_cmp(&b.im)));
    Ok(roots)
}

pub fn spectrum(r: &Rational, scale: f64) -> Result<Spectrum, String> {
    let (p, q) = r.polynomials(scale);
    // Infer effective coefficient degrees; tiny floating leading terms can encode
    // additional extremely remote roots. Keep the QZ roots as separate evidence.
    let degree = |poly: &[C]| {
        let reference = poly.iter().map(|a| a.norm()).fold(0.0, f64::max);
        poly.iter()
            .rposition(|a| a.norm() > 128.0 * f64::EPSILON * reference)
    };
    let weighted_values: Vec<_> = r
        .weights
        .iter()
        .zip(&r.values)
        .map(|(&w, &f)| w * f)
        .collect();
    let zeros = finite_roots(&r.nodes, &weighted_values, scale)?;
    let positions = finite_roots(&r.nodes, &r.weights, scale)?;
    let poles = positions
        .iter()
        .map(|&z| {
            let nearest_zero = zeros
                .iter()
                .map(|&x| (z - x).norm())
                .fold(f64::INFINITY, f64::min);
            let cluster = 1e-6 * (scale + z.norm());
            let multiplicity_hint = positions
                .iter()
                .filter(|&&x| (x - z).norm() <= cluster)
                .count();
            let (q, q_scale) = r.denominator(z);
            let near_node = r
                .nodes
                .iter()
                .any(|&s| (z - s).norm() <= 32.0 * f64::EPSILON * scale);
            let simple_residue = !near_node && multiplicity_hint == 1;
            let residue = if simple_residue {
                let n = compensated_sum(
                    r.nodes
                        .iter()
                        .zip(&weighted_values)
                        .map(|(&s, &v)| v / (z - s)),
                );
                let d = compensated_sum(
                    r.nodes
                        .iter()
                        .zip(&r.weights)
                        .map(|(&s, &w)| -w / (z - s).powu(2)),
                );
                n / d
            } else {
                C::new(f64::NAN, f64::NAN)
            };
            Pole {
                position: z,
                residue,
                multiplicity_hint,
                simple_residue,
                nearest_zero,
                doublet: nearest_zero <= 1e-5 * (scale + z.norm()),
                backward_error: q.norm() / q_scale,
            }
        })
        .collect();
    Ok(Spectrum {
        poles,
        zeros,
        numerator_degree: degree(&p),
        denominator_degree: degree(&q),
    })
}

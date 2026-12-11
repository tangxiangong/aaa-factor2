use crate::C;
use std::f64::consts::TAU;
use std::sync::LazyLock;

static RADII: LazyLock<Vec<f64>> = LazyLock::new(|| {
    include_str!("../results/nonconvex_radius_coefficients.txt")
        .lines()
        .map(|line| line.parse().expect("invalid radius coefficient"))
        .collect()
});

#[derive(Clone, Copy, Debug)]
pub enum Domain {
    Disk(f64),
    Square(f64),
    Nonconvex,
    Annulus { inner: f64, outer: f64 },
}

#[derive(Clone, Copy)]
pub enum Sampling {
    Uniform,
    ArcLength,
    Random,
    Clustered,
    Interior,
}

impl Sampling {
    pub const ALL: [Self; 5] = [
        Self::Uniform,
        Self::ArcLength,
        Self::Random,
        Self::Clustered,
        Self::Interior,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Self::Uniform => "uniform",
            Self::ArcLength => "arclength",
            Self::Random => "random",
            Self::Clustered => "clustered",
            Self::Interior => "interior",
        }
    }
}

pub struct Random(u64);
impl Random {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn uniform(&mut self) -> f64 {
        // SplitMix64 with the upper 53 output bits mapped to [0,1).
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((x ^ (x >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn nonconvex_radius(theta: f64) -> (f64, f64) {
    RADII
        .iter()
        .enumerate()
        .fold((0.0, 0.0), |(r, dr), (k, &a)| {
            let (sine, cosine) = (k as f64 * theta).sin_cos();
            (r + a * cosine, dr - a * k as f64 * sine)
        })
}

impl Domain {
    pub fn components(self) -> usize {
        if matches!(self, Self::Annulus { .. }) {
            2
        } else {
            1
        }
    }

    pub fn bound(self) -> f64 {
        match self {
            Self::Square(a) | Self::Disk(a) | Self::Annulus { outer: a, .. } => a,
            Self::Nonconvex => 5.2,
        }
    }

    /// Position and tangent with respect to t in [0,1), including hole orientation.
    pub fn contour(self, component: usize, t: f64) -> (C, C) {
        let t = t.rem_euclid(1.0);
        let unit = C::from_polar(1.0, TAU * t);
        match self {
            Self::Disk(a) | Self::Annulus { outer: a, .. } if component == 0 => {
                (a * unit, C::i() * (TAU * a) * unit)
            }
            Self::Annulus { inner, .. } => {
                (inner * unit.conj(), -C::i() * (TAU * inner) * unit.conj())
            }
            Self::Square(a) => {
                let side = (4.0 * t) as usize;
                let rotation = [C::new(1.0, 0.0), C::i(), C::new(-1.0, 0.0), -C::i()][side];
                let u = 4.0 * t - side as f64;
                (
                    rotation * C::new(a, a * (2.0 * u - 1.0)),
                    rotation * C::i() * (8.0 * a),
                )
            }
            Self::Nonconvex => {
                let (r, dr) = nonconvex_radius(TAU * t);
                (r * unit, TAU * unit * C::new(dr, r))
            }
            Self::Disk(_) => unreachable!("a disk has one boundary component"),
        }
    }

    /// Positive inside, negative outside. For the polar curve this is radial
    /// clearance, not the Euclidean distance to the boundary.
    pub fn clearance(self, z: C) -> f64 {
        match self {
            Self::Disk(a) => a - z.norm(),
            Self::Square(a) => a - z.re.abs().max(z.im.abs()),
            Self::Nonconvex => nonconvex_radius(z.arg()).0 - z.norm(),
            Self::Annulus { inner, outer } => (outer - z.norm()).min(z.norm() - inner),
        }
    }

    pub fn samples(self, n: usize, strategy: Sampling, seed: u64) -> Vec<C> {
        let mut rng = Random::new(seed);
        let mut points = Vec::new();
        for component in 0..self.components() {
            let count = n / self.components() + usize::from(component < n % self.components());
            let arc = match strategy {
                Sampling::ArcLength => {
                    let resolution = 16384;
                    let mut lengths = vec![0.0; resolution + 1];
                    let mut previous = self.contour(component, 0.0).0;
                    for i in 1..=resolution {
                        let next = self.contour(component, i as f64 / resolution as f64).0;
                        lengths[i] = lengths[i - 1] + (next - previous).norm();
                        previous = next;
                    }
                    Some(lengths)
                }
                _ => None,
            };
            for i in 0..count {
                let u = i as f64 / count as f64;
                let t = match strategy {
                    Sampling::Uniform | Sampling::Interior => u,
                    Sampling::Random => rng.uniform(),
                    Sampling::Clustered => u.powi(3),
                    Sampling::ArcLength => {
                        let a = arc.as_ref().expect("arc-length table");
                        let wanted = u * a[a.len() - 1];
                        let hi = a.partition_point(|&x| x <= wanted).min(a.len() - 1);
                        (hi as f64 - 1.0 + (wanted - a[hi - 1]) / (a[hi] - a[hi - 1]))
                            / (a.len() - 1) as f64
                    }
                };
                points.push(self.contour(component, t).0);
            }
        }
        if matches!(strategy, Sampling::Interior) {
            let limit = points.len() + n / 4;
            let a = self.bound();
            while points.len() < limit {
                let z = a * C::new(2.0 * rng.uniform() - 1.0, 2.0 * rng.uniform() - 1.0);
                if self.clearance(z) > 0.0 {
                    points.push(z);
                }
            }
        }
        points
    }
}

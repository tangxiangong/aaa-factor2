//! Small SVG renderer for the reproducible statistical and complex-plane figures.
use crate::{C, domains::Domain, poles::Pole, residual::Residual, roots::Root};
use std::f64::consts::TAU;
use std::{fmt::Write as _, fs, io};

const INK: &str = "#172738";
const GRID: &str = "#dce5ee";
const SERIES: [&str; 5] = ["#176881", "#a13749", "#8d6728", "#5c49a5", "#337546"];
const MAG: [&str; 12] = [
    "#16172d", "#26345d", "#304d78", "#336888", "#387f90", "#429492", "#62a88c", "#84b982",
    "#a8c77a", "#cbd27f", "#e7db91", "#f6e4ad",
];
const PHASE: [&str; 12] = [
    "#902345", "#a83b37", "#bc623d", "#c59953", "#94a55a", "#5c9c73", "#2b9286", "#287993",
    "#3a5c96", "#5c4d9a", "#7b448d", "#8b3971",
];

fn start_svg(width: usize, height: usize) -> String {
    format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}"><rect width="100%" height="100%" fill="#fff"/><g fill="{INK}" font-family="DejaVu Sans, sans-serif">"##
    )
}
fn label(out: &mut String, x: f64, y: f64, size: usize, s: &str) {
    let s = s.replace('&', "&amp;").replace('<', "&lt;");
    write!(
        out,
        r#"<text x="{x:.2}" y="{y:.2}" font-size="{size}">{s}</text>"#
    )
    .unwrap();
}
fn finish(name: &str, mut out: String) -> io::Result<()> {
    out.push_str("</g></svg>\n");
    fs::create_dir_all("figures")?;
    fs::write(format!("figures/{name}.svg"), out)
}

#[derive(Clone, Copy)]
struct Frame {
    x: f64,
    y: f64,
    w: f64,
    h: f64,
}
impl Frame {
    fn map(self, z: C, limit: f64) -> (f64, f64) {
        (
            self.x + self.w * (z.re / limit + 1.0) / 2.0,
            self.y + self.h * (1.0 - z.im / limit) / 2.0,
        )
    }
    fn border(self, out: &mut String) {
        let Self { x, y, w, h } = self;
        write!(out,r#"<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="none" stroke="{INK}" stroke-width="1"/>"#).unwrap();
    }
}
fn dot(out: &mut String, x: f64, y: f64, r: f64, fill: &str) {
    write!(out,r#"<circle cx="{x:.2}" cy="{y:.2}" r="{r}" fill="{fill}" stroke="{INK}" stroke-width="1.1"/>"#).unwrap();
}

pub fn fit_plot(
    name: &str,
    domain: Domain,
    residual: &Residual<'_>,
    roots: &[Root],
    poles: &[Pole],
) -> io::Result<()> {
    let mut out = start_svg(816, 500);
    let title = match name {
        "exp_square2" => "exp(z)   |   Square [−2, 2] × [−2, 2]",
        "sqrt_disk3" => "√(3.5 + 3.5i − z)   |   Disk radius 3",
        "sqrt_disk4" => "√(3.5 + 3.5i − z)   |   Disk radius 4",
        _ => "log(5 − z)   |   Digitized nonconvex domain",
    };
    label(&mut out, 45.0, 29.0, 21, title);
    let roots: Vec<_> = roots.iter().filter(|r| r.multiplicity.is_some()).collect();
    for (i, (subtitle, limit, palette)) in [
        ("Log magnitude   |   Exterior view", 10.0, MAG),
        (
            "Phase in radians   |   Interior detail",
            1.05 * domain.bound(),
            PHASE,
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let frame = Frame {
            x: 45.0 + i as f64 * 397.0,
            y: 65.0,
            w: 330.0,
            h: 330.0,
        };
        label(&mut out, frame.x, 56.0, 13, subtitle);
        let size = 144;
        let pixel = frame.w / size as f64;
        let mut paths = vec![String::new(); palette.len()];
        for y in 0..size {
            for x in 0..size {
                let z = limit
                    * C::new(
                        (2.0 * x as f64 + 1.0) / size as f64 - 1.0,
                        1.0 - (2.0 * y as f64 + 1.0) / size as f64,
                    );
                if i == 1 && domain.clearance(z) < 0.0 {
                    continue;
                }
                let error = residual.error(z);
                let bin = if i == 0 {
                    (error.norm().log10() + 11.0).floor().clamp(0.0, 11.0) as usize
                } else {
                    ((error.arg() / TAU + 0.5) * 12.0).floor().clamp(0.0, 11.0) as usize
                };
                let xx = frame.x + x as f64 * pixel;
                let yy = frame.y + y as f64 * pixel;
                let p = pixel + 0.022;
                write!(paths[bin], "M{xx:.3} {yy:.3}h{p:.3}v{p:.3}h-{p:.3}Z").unwrap();
            }
        }
        for (color, path) in palette.iter().zip(paths) {
            write!(out, r#"<path fill="{color}" d="{path}"/>"#).unwrap();
        }
        for k in 0..domain.components() {
            let mut path = String::new();
            for j in 0..=768 {
                let (x, y) = frame.map(domain.contour(k, j as f64 / 768.0).0, limit);
                write!(path, "{}{x:.2} {y:.2}", if j == 0 { "M" } else { "L" }).unwrap();
            }
            write!(out,r##"<path d="{path}" fill="none" stroke="#ffffff" stroke-width="3"/><path d="{path}" fill="none" stroke="{INK}" stroke-width="1.2"/>"##).unwrap();
        }
        for p in poles {
            if p.position.re.abs().max(p.position.im.abs()) < limit {
                let (x, y) = frame.map(p.position, limit);
                write!(out, r##"<path d="M{} {}l8 8m-8 0l8 -8" fill="none" stroke="#f8cae3" stroke-width="3"/><path d="M{} {}l8 8m-8 0l8 -8" fill="none" stroke="#8b1b4a" stroke-width="1.5"/>"##, x-4.0,y-4.0,x-4.0,y-4.0).unwrap();
            }
        }
        for &z in &residual.fit.nodes {
            let (x, y) = frame.map(z, limit);
            dot(&mut out, x, y, 3.8, "#ffe28d");
        }
        for root in &roots {
            if root.position.re.abs().max(root.position.im.abs()) < limit {
                let (x, y) = frame.map(root.position, limit);
                dot(&mut out, x, y, 3.6, "#a9f5d4");
            }
        }
        frame.border(&mut out);
        for j in [0.0, 0.5, 1.0] {
            let value = (2.0 * j - 1.0) * limit;
            label(
                &mut out,
                frame.x + frame.w * j - 10.0,
                frame.y + frame.h + 17.0,
                10,
                &format!("{value:.1}"),
            );
            label(
                &mut out,
                frame.x - 30.0,
                frame.y + frame.h * (1.0 - j) + 4.0,
                10,
                &format!("{value:.1}"),
            );
        }
        let width = 22.0;
        for (j, color) in palette.iter().enumerate() {
            let x = frame.x + j as f64 * width;
            write!(
                out,
                r#"<rect x="{x}" y="428" width="{width}" height="11" fill="{color}"/>"#
            )
            .unwrap();
        }
        let labels = if i == 0 {
            ["≤ −11", "−5", "≥ 0"]
        } else {
            ["−π", "0", "π"]
        };
        for (j, text) in labels.iter().enumerate() {
            label(
                &mut out,
                frame.x + j as f64 * 6.0 * width - 2.0,
                455.0,
                10,
                text,
            );
        }
    }
    dot(&mut out, 52.0, 479.0, 4.0, "#ffe28d");
    label(&mut out, 65.0, 483.0, 12, "Support");
    dot(&mut out, 160.0, 479.0, 4.0, "#a9f5d4");
    label(&mut out, 173.0, 483.0, 12, "Isolated residual zero");
    label(&mut out, 353.0, 483.0, 12, "×  Denominator root");
    finish(name, out)
}

struct Csv {
    names: Vec<String>,
    rows: Vec<Vec<String>>,
}
impl Csv {
    fn read(name: &str) -> io::Result<Self> {
        let data = fs::read_to_string(format!("results/{name}.csv"))?;
        let mut lines = data.lines();
        let parse = |s: &str| s.split(',').map(str::to_owned).collect::<Vec<_>>();
        let names = lines.next().map(parse).unwrap_or_default();
        Ok(Self {
            names,
            rows: lines.map(parse).collect(),
        })
    }
    fn get<'a>(&self, row: &'a [String], name: &str) -> &'a str {
        &row[self
            .names
            .iter()
            .position(|x| x == name)
            .expect("missing column")]
    }
}

type Series<'a> = (&'a str, Vec<(f64, f64)>);

fn chart(
    out: &mut String,
    frame: Frame,
    title: &str,
    limits: (f64, f64),
    y_max: f64,
    series: &[Series<'_>],
) {
    label(out, frame.x, frame.y - 12.0, 13, title);
    for j in 0..=4 {
        let y = frame.y + frame.h * j as f64 / 4.0;
        let v = y_max * (1.0 - j as f64 / 4.0);
        write!(
            out,
            r#"<path d="M{} {y}h{}" stroke="{GRID}"/>"#,
            frame.x, frame.w
        )
        .unwrap();
        label(out, frame.x - 31.0, y + 4.0, 10, &format!("{v:.0}"));
    }
    let map_x = |x| frame.x + frame.w * (x - limits.0) / (limits.1 - limits.0);
    for j in 0..=4 {
        let value = limits.0 + (limits.1 - limits.0) * j as f64 / 4.0;
        label(
            out,
            map_x(value) - 5.0,
            frame.y + frame.h + 17.0,
            9,
            &format!("{value:.0}"),
        );
    }
    for (i, (_, data)) in series.iter().enumerate() {
        let color = SERIES[i % SERIES.len()];
        let mut last = None;
        for &(x, y) in data {
            if !y.is_finite() {
                last = None;
                continue;
            }
            let xx = map_x(x);
            let yy = frame.y + frame.h * (1.0 - y / y_max);
            if let Some((a, b)) = last {
                write!(out,r#"<path d="M{a:.2} {b:.2}L{xx:.2} {yy:.2}" stroke="{color}" stroke-width="1.1" fill="none"/>"#).unwrap();
            }
            write!(
                out,
                r#"<circle cx="{xx:.2}" cy="{yy:.2}" r="2.65" fill="{color}"/>"#
            )
            .unwrap();
            last = Some((xx, yy));
        }
    }
    frame.border(out);
}

pub fn sweep_plots() -> io::Result<()> {
    let data = Csv::read("degree_sweep")?;
    let cases = [
        "exp_square2",
        "sqrt_disk3",
        "sqrt_disk4",
        "log_nonconvex",
        "exp_disk1",
        "near_pole_disk",
        "near_log_disk",
        "pole_in_hole",
        "exact_rational",
        "polynomial2",
        "polynomial9",
    ];
    let mut out = start_svg(900, 825);
    label(
        &mut out,
        40.0,
        28.0,
        20,
        "Verified additional interior zeros versus requested degree",
    );
    label(
        &mut out,
        40.0,
        49.0,
        11,
        "Uniform sampling · 1024 boundary points · missing marks indicate unresolved cases · gray diagonal is N = n",
    );
    for (i, name) in cases.iter().enumerate() {
        let frame = Frame {
            x: 44.0 + 300.0 * (i % 3) as f64,
            y: 87.0 + 183.0 * (i / 3) as f64,
            w: 230.0,
            h: 129.0,
        };
        let series = data
            .rows
            .iter()
            .filter(|r| data.get(r, "case") == *name && data.get(r, "tolerance") == "0.0e0")
            .map(|r| {
                (
                    data.get(r, "degree").parse().unwrap(),
                    data.get(r, "verified_interior").parse().unwrap_or(f64::NAN),
                )
            })
            .collect();
        chart(
            &mut out,
            frame,
            name,
            (0.0, 20.0),
            20.0,
            &[("count", series)],
        );
        write!(
            out,
            r##"<path d="M{} {}l{} {}" stroke="#8896a5" stroke-dasharray="4 4" fill="none"/>"##,
            frame.x,
            frame.y + frame.h,
            frame.w,
            -frame.h
        )
        .unwrap();
    }
    finish("degree_counts", out)?;
    let data = Csv::read("sampling_sweep")?;
    let mut out = start_svg(830, 620);
    label(&mut out, 40.0, 30.0, 20, "Sampling sensitivity at degree 6");
    label(
        &mut out,
        40.0,
        50.0,
        11,
        "Horizontal axis is log₂(boundary samples). Vertical axis is digits of boundary accuracy, −log₁₀(max error).",
    );
    let strategies = ["uniform", "arclength", "random", "clustered", "interior"];
    for (i, name) in cases[..4].iter().enumerate() {
        let frame = Frame {
            x: 50.0 + 400.0 * (i % 2) as f64,
            y: 97.0 + 241.0 * (i / 2) as f64,
            w: 340.0,
            h: 174.0,
        };
        let series = strategies.map(|method| {
            (
                method,
                data.rows
                    .iter()
                    .filter(|r| {
                        data.get(r, "case") == *name
                            && data.get(r, "degree") == "6"
                            && data.get(r, "strategy") == method
                    })
                    .map(|r| {
                        (
                            data.get(r, "boundary_samples")
                                .parse::<f64>()
                                .unwrap()
                                .log2(),
                            -data
                                .get(r, "max_boundary_error")
                                .parse::<f64>()
                                .unwrap()
                                .log10(),
                        )
                    })
                    .collect(),
            )
        });
        chart(&mut out, frame, name, (7.0, 12.0), 10.0, &series);
    }
    for (i, name) in strategies.iter().enumerate() {
        let x = 53.0 + i as f64 * 152.0;
        dot(&mut out, x, 581.0, 4.0, SERIES[i]);
        label(&mut out, x + 10.0, 585.0, 11, name);
    }
    finish("sampling_sensitivity", out)?;
    if let Ok(data) = Csv::read("precision") {
        let mut out = start_svg(700, 330);
        label(
            &mut out,
            43.0,
            29.0,
            19,
            "Interpolation count after recomputing AAA",
        );
        label(
            &mut out,
            43.0,
            50.0,
            11,
            "Unit disk, exp(z), 128 samples. Horizontal axis is decimal working precision.",
        );
        let frame = Frame {
            x: 68.0,
            y: 86.0,
            w: 568.0,
            h: 182.0,
        };
        let series = ["disk_n8", "disk_n12"].map(|name| {
            (
                name,
                data.rows
                    .iter()
                    .filter(|r| data.get(r, "case") == name)
                    .map(|r| {
                        (
                            data.get(r, "digits").parse().unwrap(),
                            data.get(r, "winding").parse().unwrap_or(f64::NAN),
                        )
                    })
                    .collect(),
            )
        });
        chart(
            &mut out,
            frame,
            "Numerical winding counts",
            (0.0, 120.0),
            16.0,
            &series,
        );
        for (i, (name, _)) in series.iter().enumerate() {
            dot(&mut out, 70.0 + i as f64 * 160.0, 307.0, 4.0, SERIES[i]);
            label(&mut out, 82.0 + i as f64 * 160.0, 311.0, 11, name);
        }
        finish("precision_counts", out)?;
    }
    Ok(())
}

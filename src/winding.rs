use crate::{C, residual::Evaluation};
use std::f64::consts::TAU;

#[derive(Clone, Debug)]
pub struct Winding {
    pub count: Option<i32>,
    pub phase_turns: f64,
    pub integral: C,
    pub min_abs: f64,
    pub min_signal: f64,
    pub max_step: f64,
    pub panels: usize,
    pub reason: &'static str,
}

pub fn count(
    contour: impl Fn(f64) -> (C, C),
    function: impl Fn(C) -> Evaluation,
    initial: usize,
    cap: usize,
) -> Winding {
    assert!(initial >= 4 && cap >= initial);
    let mut previous = None;
    let mut streak = 0;
    let mut panels = initial;
    loop {
        let start = function(contour(0.0).0);
        let mut last = start.value;
        let mut phase = 0.0;
        let mut integral = C::default();
        let mut min_abs = f64::INFINITY;
        let mut min_signal = f64::INFINITY;
        let mut max_step: f64 = 0.0;
        let mut finite = true;
        for i in 0..panels {
            let (point, tangent) = contour((i as f64 + 0.5) / panels as f64);
            let middle = function(point);
            let end = if i + 1 == panels {
                start
            } else {
                function(contour((i + 1) as f64 / panels as f64).0)
            };
            for v in [middle, end] {
                let step = v.value.arg() - last.arg();
                let delta = (step + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
                max_step = max_step.max(delta.abs());
                phase += delta;
                min_abs = min_abs.min(v.value.norm());
                min_signal = min_signal.min(v.value.norm() / v.noise.max(f64::MIN_POSITIVE));
                finite &= v.value.is_finite() && v.value != C::default();
                last = v.value;
            }
            integral += middle.derivative / middle.value * tangent;
        }
        let phase_turns = phase / TAU;
        integral /= C::i() * (TAU * panels as f64);
        let integer = phase_turns.round() as i32;
        let reason = if !finite || !integral.is_finite() {
            "zero_or_nonfinite_on_mesh"
        } else if min_signal < 32.0 {
            "contour_cancellation"
        } else if max_step > 0.65 {
            "rapid_phase_near_contour"
        } else if (phase_turns - integer as f64).abs() > 1e-6
            || (integral - integer as f64).norm() > 2e-3
        {
            "integral_disagrees"
        } else {
            "converged"
        };
        if reason == "converged" && previous == Some(integer) {
            streak += 1;
        } else {
            streak = 0;
        }
        previous = (reason == "converged").then_some(integer);
        let result = Winding {
            count: (streak >= 2).then_some(integer),
            phase_turns,
            integral,
            min_abs,
            min_signal,
            max_step,
            panels,
            reason: if reason == "converged" && streak < 2 {
                "refinement_cap"
            } else {
                reason
            },
        };
        if streak >= 2 || panels > cap / 2 || min_signal < 1.0 {
            return result;
        }
        panels *= 2;
    }
}

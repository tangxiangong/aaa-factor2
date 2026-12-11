pub mod aaa;
pub mod domains;
pub mod experiments;
pub mod figures;
mod lapack;
pub mod poles;
pub mod residual;
pub mod roots;
pub mod winding;

pub type C = num_complex::Complex64;

/// Neumaier summation on real and imaginary parts independently.
pub fn compensated_sum(values: impl IntoIterator<Item = C>) -> C {
    fn add(sum: &mut f64, correction: &mut f64, value: f64) {
        let next = *sum + value;
        *correction += if sum.abs() >= value.abs() {
            (*sum - next) + value
        } else {
            (value - next) + *sum
        };
        *sum = next;
    }
    let mut sum = C::new(0.0, 0.0);
    let mut correction = sum;
    for value in values {
        add(&mut sum.re, &mut correction.re, value.re);
        add(&mut sum.im, &mut correction.im, value.im);
    }
    sum + correction
}

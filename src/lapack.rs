//! Thin LP64 bindings for reference LAPACK, using its column-major storage.
use crate::C;
use std::ffi::c_char;

#[link(name = "liblapack.so.3", kind = "dylib", modifiers = "+verbatim")]
unsafe extern "C" {
    fn zgesvd_(
        jobu: *const c_char,
        jobvt: *const c_char,
        m: *const i32,
        n: *const i32,
        a: *mut C,
        lda: *const i32,
        s: *mut f64,
        u: *mut C,
        ldu: *const i32,
        vt: *mut C,
        ldvt: *const i32,
        work: *mut C,
        lwork: *const i32,
        rwork: *mut f64,
        info: *mut i32,
    );
    fn zggev_(
        jobvl: *const c_char,
        jobvr: *const c_char,
        n: *const i32,
        a: *mut C,
        lda: *const i32,
        b: *mut C,
        ldb: *const i32,
        alpha: *mut C,
        beta: *mut C,
        vl: *mut C,
        ldvl: *const i32,
        vr: *mut C,
        ldvr: *const i32,
        work: *mut C,
        lwork: *const i32,
        rwork: *mut f64,
        info: *mut i32,
    );
}

pub fn smallest_vector(
    mut a: Vec<C>,
    rows: usize,
    cols: usize,
) -> Result<(Vec<C>, Vec<f64>), String> {
    let m = i32::try_from(rows).map_err(|e| e.to_string())?;
    let n = i32::try_from(cols).map_err(|e| e.to_string())?;
    if rows == 0 || cols == 0 || a.len() != rows * cols {
        return Err("invalid SVD dimensions".into());
    }
    let mut sigma = vec![0.0; rows.min(cols)];
    let mut vh = vec![C::default(); cols * cols];
    let mut rwork = vec![0.0; 5 * rows.min(cols)];
    let mut dummy = C::default();
    let mut call = |work: &mut [C], lwork: i32| {
        let mut info = 0;
        // No U is requested, so a single dummy element suffices for that output.
        unsafe {
            zgesvd_(
                c"N".as_ptr(),
                c"A".as_ptr(),
                &m,
                &n,
                a.as_mut_ptr(),
                &m,
                sigma.as_mut_ptr(),
                &mut dummy,
                &1,
                vh.as_mut_ptr(),
                &n,
                work.as_mut_ptr(),
                &lwork,
                rwork.as_mut_ptr(),
                &mut info,
            );
        }
        (info == 0)
            .then_some(())
            .ok_or_else(|| format!("ZGESVD INFO={info}"))
    };
    let mut query = [C::default()];
    call(&mut query, -1)?;
    let lwork = query[0].re as i32;
    call(&mut vec![C::default(); lwork as usize], lwork)?;
    let w = (0..cols).map(|j| vh[j * cols + cols - 1].conj()).collect();
    sigma.resize(cols, 0.0);
    Ok((w, sigma))
}

pub fn generalized_eigenvalues(
    mut a: Vec<C>,
    mut b: Vec<C>,
    size: usize,
) -> Result<Vec<(C, C)>, String> {
    let n = i32::try_from(size).map_err(|e| e.to_string())?;
    if size == 0 || a.len() != size * size || b.len() != size * size {
        return Err("invalid generalized eigenproblem dimensions".into());
    }
    let mut alpha = vec![C::default(); size];
    let mut beta = alpha.clone();
    let mut rwork = vec![0.0; 8 * size];
    let mut vl = C::default();
    let mut vr = C::default();
    let mut call = |work: &mut [C], lwork: i32| {
        let mut info = 0;
        unsafe {
            zggev_(
                c"N".as_ptr(),
                c"N".as_ptr(),
                &n,
                a.as_mut_ptr(),
                &n,
                b.as_mut_ptr(),
                &n,
                alpha.as_mut_ptr(),
                beta.as_mut_ptr(),
                &mut vl,
                &1,
                &mut vr,
                &1,
                work.as_mut_ptr(),
                &lwork,
                rwork.as_mut_ptr(),
                &mut info,
            );
        }
        (info == 0)
            .then_some(())
            .ok_or_else(|| format!("ZGGEV INFO={info}"))
    };
    let mut query = [C::default()];
    call(&mut query, -1)?;
    let lwork = query[0].re as i32;
    call(&mut vec![C::default(); lwork as usize], lwork)?;
    Ok(alpha.into_iter().zip(beta).collect())
}

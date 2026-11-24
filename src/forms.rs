//! The forms of a matrix (Definition 5.1): M is a k x (l+1) matrix over R_q = F_q[Y]/(Y^{d_R} + 1), expanded from a seed
//! (H_seed, Section 5.2); with w_1..w_N packed d_R at a time as ring elements w^_j, the forms are phi_0(w) = w_0,
//! phi_e = 0 for 0 < e < d_R, and phi_{i d_R + s}(w) = the coefficient of Y^s in M_{i,0} w_0 + sum_j M_{i,j} w^_j, for i in [k].
//! So n = (k+1) d_R forms; a vector v with v_0 = 0 is in the kernel of all of them exactly when columns 1..l of M map
//! (v^_1, ..., v^_l) to zero: an MSIS instance, which is where Module-SIS enters.
use ark_ff::PrimeField;
use sha2::{Digest, Sha256};

/// H_seed(seed, i, j): one ring element, d_R coefficients, each from 64 bytes of SHA-256 output reduced mod q
pub fn h_seed<F: PrimeField>(seed: &[u8], i: usize, j: usize, d_r: usize) -> Vec<F> {
    (0..d_r).map(|s| {
        let mut bytes = Vec::with_capacity(64);
        for half in 0..2u8 {
            let mut h = Sha256::new();
            h.update(b"tacit-praxis/H_seed"); h.update(seed);
            h.update((i as u64).to_le_bytes()); h.update((j as u64).to_le_bytes()); h.update((s as u64).to_le_bytes()); h.update([half]);
            bytes.extend_from_slice(&h.finalize());
        }
        F::from_le_bytes_mod_order(&bytes)
    }).collect()
}

/// the matrix M (rows 1..k, columns 0..l), l = ceil(N / d_R)
pub fn matrix<F: PrimeField>(seed: &[u8], n_unknowns: usize, k: usize, d_r: usize) -> Vec<Vec<Vec<F>>> {
    let l = n_unknowns.div_ceil(d_r);
    (0..k).map(|i| (0..=l).map(|j| h_seed(seed, i, j, d_r)).collect()).collect()
}

/// Forms(M): the coefficient vectors of phi_0..phi_{n-1} over F^{N+1}
pub fn forms_of<F: PrimeField>(m: &[Vec<Vec<F>>], n_unknowns: usize, d_r: usize) -> Vec<Vec<F>> {
    let k = m.len();
    let n1 = n_unknowns + 1;
    let mut out = vec![vec![F::zero(); n1]; (k + 1) * d_r];
    out[0][0] = F::one();
    for i in 0..k {
        for s in 0..d_r {
            let row = &mut out[(i + 1) * d_r + s];
            row[0] = m[i][0][s];                                     // M_{i,0} w_0
            for c in 1..n1 {                                         // w_c sits in w^_j at Y^t, j = (c-1)/d_R + 1, t = (c-1) % d_R
                let (j, t) = ((c - 1) / d_r + 1, (c - 1) % d_r);
                // coefficient of Y^s in M_{i,j} Y^t, modulo Y^{d_R} + 1
                row[c] = if s >= t { m[i][j][s - t] } else { -m[i][j][s + d_r - t] };
            }
        }
    }
    out
}

pub fn forms_from_seed<F: PrimeField>(seed: &[u8], n_unknowns: usize, k: usize, d_r: usize) -> Vec<Vec<F>> {
    forms_of(&matrix(seed, n_unknowns, k, d_r), n_unknowns, d_r)
}

/// the product of two ring elements modulo Y^{d_R} + 1 (for tests)
pub fn ring_mul<F: PrimeField>(a: &[F], b: &[F]) -> Vec<F> {
    let d = a.len();
    let mut o = vec![F::zero(); d];
    for i in 0..d { for j in 0..d { let p = a[i] * b[j]; if i + j < d { o[i + j] += p; } else { o[i + j - d] -= p; } } }
    o
}

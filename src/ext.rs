//! The extension field F_{q^n} = F_q[T]/(T^n - c0) (Section 5.1), with sigma^j(a)(T) = a(omega^j T), omega = c0^((q-1)/n).
//! Elements are coefficient vectors of length n. Schoolbook products: this layer is a reference, not the fast path.
use ark_ff::PrimeField;

#[derive(Clone, Debug)]
pub struct Ext<F: PrimeField> { pub n: usize, pub c0: F, pub omega: F }

impl<F: PrimeField> Ext<F> {
    pub fn new(n: usize, c0: F) -> Self {
        let qm1 = F::MODULUS_BIT_SIZE; let _ = qm1;
        // omega = c0^((q-1)/n); requires n | q-1
        let mut e = F::MODULUS; let one = <F::BigInt as From<u64>>::from(1u64);
        use ark_ff::BigInteger;
        e.sub_with_borrow(&one);
        let (qd, rem) = div_small(e, n as u64);
        assert_eq!(rem, 0, "n must divide q - 1");
        let omega = c0.pow(qd);
        assert!(omega.pow([n as u64]).is_one());
        assert!(!omega.pow([(n / 2) as u64]).is_one(), "omega has order n");
        Ext { n, c0, omega }
    }
    pub fn mul(&self, a: &[F], b: &[F]) -> Vec<F> {
        let n = self.n;
        let mut out = vec![F::zero(); n];
        for i in 0..n { if a[i].is_zero() { continue; } for j in 0..n {
            let p = a[i] * b[j];
            if i + j < n { out[i + j] += p; } else { out[i + j - n] += self.c0 * p; }
        } }
        out
    }
    /// a(x T): coefficient e scaled by x^e
    pub fn subst(&self, a: &[F], x: F) -> Vec<F> { let mut p = F::one(); a.iter().map(|c| { let v = *c * p; p *= x; v }).collect() }
    pub fn sigma(&self, a: &[F], j: usize) -> Vec<F> { self.subst(a, self.omega.pow([j as u64])) }
}

fn div_small<B: ark_ff::BigInteger>(x: B, d: u64) -> ([u64; 8], u64) {
    // long division of a little-endian limb array by a small divisor; returns up to 8 limbs (enough for 512-bit)
    let limbs = x.as_ref();
    let mut out = [0u64; 8];
    let mut rem: u128 = 0;
    for i in (0..limbs.len()).rev() {
        let cur = (rem << 64) | limbs[i] as u128;
        out[i] = (cur / d as u128) as u64;
        rem = cur % d as u128;
    }
    (out, rem as u64)
}

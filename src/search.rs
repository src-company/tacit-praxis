//! The search of decryption (Section 5.2): find the integer t with |t| <= B and t * base = target, by baby-step giant-step
//! on sign classes. The name of an element V is the smaller of the byte strings of V and -V, so one table of the names of
//! j * base for 0 <= j < m serves both signs; giant steps go outward from 0 in strides of 2m - 1, and a name that matches
//! gives two candidates, +j and -j, checked in full. O(sqrt(B)) group operations and a table of m entries.
use crate::group::Encoding;
use ark_ff::PrimeField;
use std::collections::HashMap;

pub fn name<F: PrimeField, G: Encoding<F>>(v: &G) -> Vec<u8> {
    let (a, b) = (v.bytes(), G::zero().sub(*v).bytes());
    if a <= b { a } else { b }
}

/// the integer t of least absolute value with |t| <= bound and t * base == target, or None. `m` is the baby-step count
/// (about sqrt(bound) minimises the work); `steps` counts the group operations, for tests and benchmarks.
pub fn bsgs<F: PrimeField, G: Encoding<F>>(base: G, target: G, bound: u64, m: Option<u64>, steps: &mut u64) -> Option<i64> {
    let fx = |t: i64| if t >= 0 { F::from(t as u64) } else { -F::from((-t) as u64) };
    if base == G::zero() { return if target == G::zero() { Some(0) } else { None }; }
    let m = m.unwrap_or_else(|| ((bound as f64).sqrt() as u64).max(1) + 1);
    let mut table: HashMap<Vec<u8>, u64> = HashMap::with_capacity(m as usize);
    let mut cur = G::zero();
    for j in 0..m { table.entry(name::<F, G>(&cur)).or_insert(j); cur = cur.add(base); *steps += 1; }
    let stride = 2 * m - 1;
    let giant = base.mul(F::from(stride));
    let mut best: Option<i64> = None;
    let (mut up, mut down) = (target, target);                     // target - i * stride * base, for i >= 0 and i <= 0
    let rounds = bound / stride + 2;
    for i in 0..=rounds as i64 {
        for (sgn, x) in [(1i64, up), (-1i64, down)] {
            if i == 0 && sgn == -1 { continue; }
            if let Some(&j) = table.get(&name::<F, G>(&x)) {
                for cand in [i * sgn * stride as i64 + j as i64, i * sgn * stride as i64 - j as i64] {
                    if cand.unsigned_abs() <= bound && base.mul(fx(cand)) == target {
                        if best.map_or(true, |b: i64| cand.unsigned_abs() < b.unsigned_abs()) { best = Some(cand); }
                    }
                }
            }
        }
        if let Some(b) = best { if (b.unsigned_abs() as i64) < (i - 1) * stride as i64 { break; } }
        up = up.sub(giant); down = down.add(giant); *steps += 2;
        if (i as u64) * stride > bound + stride { break; }
    }
    best
}

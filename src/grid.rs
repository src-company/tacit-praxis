//! Praxis on the factored grid (Section 5.1, Figures 6 and 7; one chunk of powers, J = J' = 1): the 3n/2 weighted copies
//! of Section 5.1 share K1 left and 3K2 right factors (K1 K2 = n/2); cell (k1, leg) is the copy of exponent 2k1 + k_leg,
//! (U, k_c) on legs of kind E and O, (V, k_c/2) on legs of kind V, with gamma_c = pi_{k1} s_leg. The tie masks live in the
//! right factors' first coordinates; the cancellation column [zeta'' y_i]_1 with the tie and cross bases removes them on
//! stacks that satisfy the ties (the honest one among them), by the cancellation polynomials of Equation (6).
use crate::ext::Ext;
use crate::group::Encoding;
use crate::opening::Qap;
use crate::pairing::Bilinear;
use crate::poly::{divide_by_linear, interpolate, lagrange_at, Poly};
use crate::system::dot;
use crate::template::centre;
use ark_ff::PrimeField;
use ark_poly::{DenseUVPolynomial, Polynomial};
use rand::Rng;
use sha2::{Digest, Sha256};

#[derive(Clone, Copy, Debug, PartialEq)] pub enum LegKind { E, O, V }
#[derive(Clone, Copy, Debug)] pub struct Leg { pub kind: LegKind, pub k2: usize, pub exp: usize }
#[derive(Clone, Copy, Debug, PartialEq)] pub enum CopyId { U(usize), V(usize) }

pub struct Grid { pub n: usize, pub k1: usize, pub k2: usize }
impl Grid {
    pub fn new(n: usize, k1: usize, k2: usize) -> Self { assert_eq!(k1 * k2, n / 2, "K1 K2 = n/2"); Grid { n, k1, k2 } }
    pub fn legs(&self) -> Vec<Leg> {
        let mut v = vec![];
        for kind in [LegKind::E, LegKind::O, LegKind::V] { for k2 in 0..self.k2 {
            let exp = 2 * self.k1 * k2 + if kind == LegKind::O { 1 } else { 0 };
            v.push(Leg { kind, k2, exp });
        } }
        v
    }
    /// the copy of cell (k1, leg) and its exponent
    pub fn cell(&self, k1: usize, leg: &Leg) -> (CopyId, usize) {
        let kc = 2 * k1 + leg.exp;
        (if leg.kind == LegKind::V { CopyId::V(kc / 2) } else { CopyId::U(kc) }, kc)
    }
}

pub struct Coins<F: PrimeField> {
    pub y: Vec<F>, pub r: Vec<u64>, pub tau: F, pub om12: F, pub om22: F, pub alpha: F, pub pi: F,
    pub s: [F; 3], pub ups: F, pub zeta: F, pub zeta1: F, pub zeta2: F, pub eta: [F; 3], pub eps: F,
}

pub fn sample<F: PrimeField, R: Rng>(rng: &mut R, q: &Qap<F>, ext: &Ext<F>, grid: &Grid, g: u64) -> Coins<F> {
    let nz = |rng: &mut R| loop { let v = F::rand(rng); if !v.is_zero() { break v; } };
    let tau = loop { let t = F::rand(rng); if !q.pts.contains(&t) { break t; } };
    let bad: Vec<F> = (0..grid.k1).map(|k| -ext.omega.pow([2 * k as u64]).inverse().unwrap()).collect();
    let eps = loop { let e = nz(rng); if !bad.contains(&e) { break e; } };
    Coins {
        y: (0..=q.n).map(|_| F::rand(rng)).collect(), r: (0..=q.n).map(|_| rng.gen_range(2..=g + 1)).collect(), tau,
        om12: F::rand(rng), om22: nz(rng), alpha: nz(rng), pi: nz(rng), s: [nz(rng), nz(rng), nz(rng)], ups: nz(rng),
        zeta: nz(rng), zeta1: nz(rng), zeta2: nz(rng), eta: [nz(rng), nz(rng), nz(rng)], eps,
    }
}

pub struct Ciphertext<F: PrimeField, P: Bilinear<F>> {
    pub n: usize, pub g: u64,
    pub f: Vec<Vec<[P::G1; 2]>>,             // f[k1][i] = [F^{k1}_i Omega]_1
    pub quo: Vec<P::G1>, pub rem: Vec<(usize, P::G1)>, pub ycol: Vec<P::G1>,
    pub h: Vec<Vec<[P::G2; 2]>>, pub ah: Vec<Vec<[P::G2; 2]>>,    // per leg, per j
    pub s: Vec<P::G2>, pub as_: Vec<P::G2>,                         // per leg
    pub bquo: Vec<Vec<P::G2>>, pub abquo: Vec<Vec<P::G2>>,          // per k1, per leg
    pub brem: Vec<Vec<P::G2>>, pub abrem: Vec<Vec<P::G2>>,
    pub btie: Vec<(usize, i8, Vec<P::G2>)>, pub abtie: Vec<(usize, i8, Vec<P::G2>)>,   // (a, iota, bases over e)
    pub akappa: P::GT, pub masked: [u8; 32],
}

pub fn key_of<T: core::fmt::Debug>(e: &T) -> [u8; 32] {
    let mut h = Sha256::new(); h.update(b"tacit-praxis/grid/key"); h.update(format!("{:?}", e).as_bytes()); h.finalize().into()
}

/// the index set I of (a, iota): ([3] x {-1, 0, 1}) minus (1, -1)
pub const I: [(usize, i8); 8] = [(1, 0), (1, 1), (2, -1), (2, 0), (2, 1), (3, -1), (3, 0), (3, 1)];

fn subst_vec<F: PrimeField>(phi: &[Vec<F>], x: F) -> Vec<F> {
    // the vector z[x] = sum_e phi_e x^e
    let n1 = phi[0].len();
    let mut out = vec![F::zero(); n1];
    let mut p = F::one();
    for f in phi { for i in 0..n1 { out[i] += p * f[i]; } p *= x; }
    out
}

pub fn encrypt<F: PrimeField, P: Bilinear<F>>(q: &Qap<F>, ext: &Ext<F>, grid: &Grid, phi: &[Vec<F>], g: u64, c: &Coins<F>, msg: [u8; 32]) -> Ciphertext<F, P> {
    let n1 = q.n + 1;
    let lag = lagrange_at(&q.pts, c.tau);
    let a_t: Vec<F> = (0..n1).map(|i| (0..q.d()).map(|p| q.a[p][i] * lag[p]).sum()).collect();
    let b_t: Vec<F> = (0..n1).map(|i| (0..q.d()).map(|p| q.b[p][i] * lag[p]).sum()).collect();
    let rho_idx = q.d() - 1;
    let z_t: F = q.pts[..rho_idx].iter().map(|p| c.tau - p).product();        // Z(tau), over P minus rho
    let zp_t = z_t * (c.tau - q.rho);
    let z0_t: F = q.p0.iter().map(|p| c.tau - p).product();
    let w = ext.omega;
    let legs = grid.legs();
    let pik: Vec<F> = (0..grid.k1).map(|k1| c.pi * c.ups.pow([2 * k1 as u64]) * (F::one() + c.eps * w.pow([2 * k1 as u64]))).collect();
    let sx = |k: LegKind| match k { LegKind::E => c.s[0], LegKind::O => c.s[1], LegKind::V => c.s[2] };
    let sleg: Vec<F> = legs.iter().map(|l| sx(l.kind) * c.ups.pow([l.exp as u64])).collect();
    let gamma_key = pik[0] * sleg[0];
    let kappa = gamma_key * lag[rho_idx];
    let (zm, zo, zp) = (subst_vec(phi, -c.ups * w.inverse().unwrap()), subst_vec(phi, -c.ups), subst_vec(phi, -w * c.ups));
    let einv = c.eps.inverse().unwrap();
    let theta: Vec<Vec<F>> = legs.iter().map(|l| {
        let up = c.ups.pow([l.exp as u64]);
        (0..n1).map(|j| match l.kind {
            LegKind::E | LegKind::O => up * (c.eta[0] * zo[j] + c.eta[1] * zp[j]) - einv * (-w * c.ups).pow([l.exp as u64]) * (c.eta[1] * zm[j] + c.eta[2] * zo[j]),
            LegKind::V => up * (c.eta[2] * zp[j] - c.eta[0] * zm[j]),
        }).collect()
    }).collect();
    let inv22 = c.om22.inverse().unwrap();
    let f = pik.iter().map(|pk| (0..n1).map(|i| {
        let (f0, f1) = (*pk * c.y[i], *pk * a_t[i]);
        [P::G1::enc(f0), P::G1::enc(f0 * c.om12 + f1 * c.om22)]
    }).collect()).collect();
    let hv: Vec<Vec<(F, F)>> = legs.iter().enumerate().map(|(li, _)| (0..n1).map(|j| {
        let (h0, h1) = (sleg[li] * (F::from(c.r[j]) + a_t[j]) + theta[li][j], sleg[li] * (b_t[j] - c.y[j]));
        (h0 - c.om12 * inv22 * h1, h1 * inv22)
    }).collect()).collect();
    let enc2 = |v: &Vec<Vec<(F, F)>>, s: F| v.iter().map(|row| row.iter().map(|(x, y)| [P::G2::enc(s * x), P::G2::enc(s * y)]).collect()).collect();
    let mut quo = vec![]; let mut pw = F::one();
    for _ in 0..q.d() { quo.push(P::G1::enc(c.zeta * pw)); pw *= c.tau; }                // k in [0, D-1]: h_oth may reach degree D-1
    let rem = (0..q.rem_pts.len()).filter(|k| q.allowed(*k)).map(|k| (k, P::G1::enc(c.zeta1 * c.tau.pow([k as u64])))).collect();
    let ycol = c.y.iter().map(|v| P::G1::enc(c.zeta2 * v)).collect();
    let (zi, zi1, zi2) = (c.zeta.inverse().unwrap(), c.zeta1.inverse().unwrap(), c.zeta2.inverse().unwrap());
    let gam = |k1: usize, li: usize| pik[k1] * sleg[li];
    let bq: Vec<Vec<F>> = (0..grid.k1).map(|k1| (0..legs.len()).map(|li| {
        let key = k1 == 0 && li == 0;
        gam(k1, li) * if key { zp_t } else { z_t } * zi
    }).collect()).collect();
    let br: Vec<Vec<F>> = (0..grid.k1).map(|k1| (0..legs.len()).map(|li| gam(k1, li) * z0_t * zi1).collect()).collect();
    let enc_m = |m: &Vec<Vec<F>>, s: F| m.iter().map(|row| row.iter().map(|x| P::G2::enc(s * x)).collect()).collect();
    let p_ups = c.ups.pow([ext.n as u64]) - ext.c0;
    let mut btie = vec![]; let mut abtie = vec![];
    for (a, iota) in I {
        let len = if iota == 0 { ext.n - 1 } else { 2 * ext.n - 1 };
        let base = c.pi * c.eta[a - 1] * if iota == 0 { p_ups } else if iota == 1 { c.eps } else { einv } * zi2;
        let vals: Vec<F> = (0..len).map(|e| base * c.ups.pow([e as u64])).collect();
        btie.push((a, iota, vals.iter().map(|v| P::G2::enc(*v)).collect()));
        abtie.push((a, iota, vals.iter().map(|v| P::G2::enc(c.alpha * v)).collect()));
    }
    let key = key_of(&P::GT::enc(kappa));
    let mut masked = msg; for (m, k) in masked.iter_mut().zip(key) { *m ^= k; }
    Ciphertext {
        n: q.n, g, f, quo, rem, ycol, h: enc2(&hv, F::one()), ah: enc2(&hv, c.alpha),
        s: sleg.iter().map(|v| P::G2::enc(*v)).collect(), as_: sleg.iter().map(|v| P::G2::enc(c.alpha * v)).collect(),
        bquo: enc_m(&bq, F::one()), abquo: enc_m(&bq, c.alpha), brem: enc_m(&br, F::one()), abrem: enc_m(&br, c.alpha),
        btie, abtie, akappa: P::GT::enc(c.alpha * kappa), masked,
    }
}

// ── decryption ──
fn pmul<F: PrimeField>(a: &[F], b: &[F]) -> Vec<F> {
    let mut o = vec![F::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() { if x.is_zero() { continue; } for (j, y) in b.iter().enumerate() { o[i + j] += *x * y; } }
    o
}
fn psub<F: PrimeField>(a: &[F], b: &[F]) -> Vec<F> {
    let mut o = vec![F::zero(); a.len().max(b.len())];
    for (i, x) in a.iter().enumerate() { o[i] += x; } for (i, x) in b.iter().enumerate() { o[i] -= x; }
    o
}
/// exact division by P(T) = T^n - c0; None if not exact
fn div_p<F: PrimeField>(a: &[F], n: usize, c0: F) -> Option<Vec<F>> {
    let mut r = a.to_vec();
    if r.len() <= n { return if r.iter().all(|x| x.is_zero()) { Some(vec![F::zero()]) } else { None }; }
    let mut qd = vec![F::zero(); r.len() - n];
    for k in (n..r.len()).rev() { let t = r[k]; qd[k - n] = t; r[k] = F::zero(); r[k - n] += t * c0; }
    if r.iter().all(|x| x.is_zero()) { Some(qd) } else { None }
}
fn scale_pow<F: PrimeField>(a: &[F], x: F) -> Vec<F> { let mut p = F::one(); a.iter().map(|c| { let v = *c * p; p *= x; v }).collect() }

/// the cancellation polynomials x^iota_a of Equation (6), for (a, iota) in I, from the weights at w
pub fn cancellation<F: PrimeField>(ext: &Ext<F>, grid: &Grid, phi: &[Vec<F>], w: &[F], u: &[F], v: &[F]) -> Option<Vec<Vec<F>>> {
    let n = ext.n; let om = ext.omega;
    let z: Vec<F> = phi.iter().map(|p| dot(p, w)).collect();
    let (zm, zo, zp) = (scale_pow(&z, -om.inverse().unwrap()), scale_pow(&z, -F::one()), scale_pow(&z, -om));
    let (mut uw, mut vw, mut u1, mut v1, mut u2) = (vec![F::zero(); n], vec![F::zero(); n], vec![F::zero(); n], vec![F::zero(); n], vec![F::zero(); n]);
    for leg in grid.legs() { for k1 in 0..grid.k1 {
        let (id, kc) = grid.cell(k1, &leg);
        let w2 = om.pow([2 * k1 as u64]);
        match id {
            CopyId::U(k) => { uw[kc] += u[k]; u1[kc] += u[k] * w2; u2[kc] += u[k] * (-om).pow([leg.exp as u64]); }
            CopyId::V(j) => { vw[kc] += v[2 * j]; v1[kc] += v[2 * j] * w2; }
        }
    } }
    let uwm = scale_pow(&uw, -om);                                     // U_w(-omega T)
    let x01 = div_p(&psub(&pmul(&uw, &zo), &pmul(&vw, &zm)), n, ext.c0)?;
    let x02 = div_p(&psub(&pmul(&uw, &zp), &pmul(&uwm, &zm)), n, ext.c0)?;
    let x03 = div_p(&psub(&pmul(&vw, &zp), &pmul(&uwm, &zo)), n, ext.c0)?;
    let x11 = psub(&pmul(&u1, &zo), &pmul(&v1, &zm));
    let x21 = pmul(&u1, &zp);
    let x2m = pmul(&u2, &zm).iter().map(|x| -*x).collect();
    let x31 = pmul(&v1, &zp);
    let x3m = pmul(&u2, &zo).iter().map(|x| -*x).collect();
    // in the order of I: (1,0) (1,1) (2,-1) (2,0) (2,1) (3,-1) (3,0) (3,1)
    Some(vec![x01, x11, x2m, x02, x21, x3m, x03, x31])
}

pub struct Combined<F: PrimeField, P: Bilinear<F>> { pub lam: P::GT, pub psi: P::GT, pub alam: P::GT, pub apsi: P::GT, pub xi_key: F }

pub fn decrypt<F: PrimeField, P: Bilinear<F>>(q: &Qap<F>, ext: &Ext<F>, grid: &Grid, phi: &[Vec<F>], ct: &Ciphertext<F, P>, w: &[bool]) -> Option<([u8; 32], i64)> {
    let cb = combine(q, ext, grid, phi, ct, w)?;
    let (lam, psi, alam, apsi, xi_key) = (cb.lam, cb.psi, cb.alam, cb.apsi, cb.xi_key);
    let cw = centre(w, ct.g);
    let fx = |t: i64| if t >= 0 { F::from(t as u64) } else { -F::from((-t) as u64) };
    let lp = alam.sub(ct.akappa.mul(xi_key)).sub(apsi.mul(fx(cw)));      // Lambda' = t * Psi^alpha
    let bound = (ct.n as i64 + 1) * (ct.g as i64 + 1);
    let (mut up, mut down) = (P::GT::zero(), P::GT::zero());
    for d in 0..=bound {
        if d > 0 { up = up.add(apsi); down = down.sub(apsi); }
        for (t, val) in [(d, up), (-d, down)] {
            if val == lp {
                let k = lam.sub(psi.mul(fx(cw + t))).mul(xi_key.inverse().unwrap());
                let key = key_of(&k);
                let mut m = ct.masked; for (b, kk) in m.iter_mut().zip(key) { *b ^= kk; }
                return Some((m, cw + t));
            }
            if d == 0 { break; }
        }
    }
    None
}

/// the combination along the honest stack of w: (Lambda, Psi) and their alpha-copies (Figure 7, Comb)
pub fn combine<F: PrimeField, P: Bilinear<F>>(q: &Qap<F>, ext: &Ext<F>, grid: &Grid, phi: &[Vec<F>], ct: &Ciphertext<F, P>, w: &[bool]) -> Option<Combined<F, P>> {
    let wf: Vec<F> = w.iter().map(|&b| if b { F::one() } else { F::zero() }).collect();
    let n = ext.n;
    let z: Vec<F> = phi.iter().map(|p| dot(p, &wf)).collect();
    let u = ext.mul(&z, &ext.sigma(&z, n / 2 - 1));
    let v = ext.mul(&z, &ext.sigma(&z, n / 2));
    let xi_key = u[0];
    if xi_key.is_zero() { return None; }
    // quotients and remainder (Equation (4))
    let aw = interpolate(&q.pts, &q.a.iter().map(|x| dot(x, &wf)).collect::<Vec<_>>());
    let bw = interpolate(&q.pts, &q.b.iter().map(|x| dot(x, &wf)).collect::<Vec<_>>());
    let pw = &aw * &bw;
    let z0 = q.z0();
    let rvals: Vec<F> = q.rem_pts.iter().map(|p| pw.evaluate(p) * z0.evaluate(p).inverse().unwrap()).collect();
    let r = interpolate(&q.rem_pts, &rvals);
    if r.coeffs.iter().enumerate().any(|(k, c)| !q.allowed(k) && !c.is_zero()) { return None; }
    let mut ind = vec![F::zero(); q.d()]; ind[q.d() - 1] = F::one();
    let lrho = interpolate(&q.pts, &ind);
    let base = &pw - &(&z0 * &r);
    let mut hoth = base.clone();
    for p in &q.pts[..q.d() - 1] { if !hoth.evaluate(p).is_zero() { return None; } hoth = divide_by_linear(&hoth, *p); }
    let mut hkey = &base - &lrho;
    for p in &q.pts { if !hkey.evaluate(p).is_zero() { return None; } hkey = divide_by_linear(&hkey, *p); }
    let x = cancellation(ext, grid, phi, &wf, &u, &v)?;
    let legs = grid.legs();
    let xi_cell = |k1: usize, leg: &Leg| match grid.cell(k1, leg).0 { CopyId::U(k) => u[k], CopyId::V(j) => v[2 * j] };
    // sums in G1
    let fk: Vec<[P::G1; 2]> = ct.f.iter().map(|row| {
        let mut acc = [P::G1::zero(), P::G1::zero()];
        for (i, e) in row.iter().enumerate() { if w[i] { acc[0] = acc[0].add(e[0]); acc[1] = acc[1].add(e[1]); } }
        acc
    }).collect();
    let fleg: Vec<[P::G1; 2]> = legs.iter().map(|l| {
        let mut acc = [P::G1::zero(), P::G1::zero()];
        for k1 in 0..grid.k1 { let xi = xi_cell(k1, l); acc[0] = acc[0].add(fk[k1][0].mul(xi)); acc[1] = acc[1].add(fk[k1][1].mul(xi)); }
        acc
    }).collect();
    let yw = ct.ycol.iter().zip(w).filter(|(_, b)| **b).fold(P::G1::zero(), |a, (e, _)| a.add(*e));
    let msm = |coeffs: &[F], pows: &[P::G1]| coeffs.iter().zip(pows).fold(P::G1::zero(), |a, (c, e)| a.add(e.mul(*c)));
    let pkey = msm(&hkey.coeffs, &ct.quo);
    let poth = msm(&hoth.coeffs, &ct.quo);
    let prem = ct.rem.iter().fold(P::G1::zero(), |a, (k, e)| a.add(e.mul(r.coeffs.get(*k).copied().unwrap_or(F::zero()))));
    let comb = |h: &Vec<Vec<[P::G2; 2]>>, bquo: &Vec<Vec<P::G2>>, brem: &Vec<Vec<P::G2>>, btie: &Vec<(usize, i8, Vec<P::G2>)>, s: &Vec<P::G2>| -> (P::GT, P::GT) {
        let mut lam = P::GT::zero();
        for (li, _) in legs.iter().enumerate() {
            let mut hw = [P::G2::zero(), P::G2::zero()];
            for (j, e) in h[li].iter().enumerate() { if w[j] { hw[0] = hw[0].add(e[0]); hw[1] = hw[1].add(e[1]); } }
            lam = lam.add(P::pair(fleg[li][0], hw[0])).add(P::pair(fleg[li][1], hw[1]));
        }
        let mut oth = P::G2::zero(); let mut remb = P::G2::zero();
        for k1 in 0..grid.k1 { for (li, l) in legs.iter().enumerate() {
            let xi = xi_cell(k1, l);
            if !(k1 == 0 && li == 0) { oth = oth.add(bquo[k1][li].mul(xi)); }
            remb = remb.add(brem[k1][li].mul(xi));
        } }
        let mut bw = P::G2::zero();
        for (idx, (_, _, bases)) in btie.iter().enumerate() {
            for (e, b) in bases.iter().enumerate() { if let Some(c) = x[idx].get(e) { if !c.is_zero() { bw = bw.add(b.mul(*c)); } } }
        }
        lam = lam.sub(P::pair(pkey, bquo[0][0].mul(xi_key))).sub(P::pair(poth, oth)).sub(P::pair(prem, remb)).sub(P::pair(yw, bw));
        let psi = legs.iter().enumerate().fold(P::GT::zero(), |a, (li, _)| a.add(P::pair(fleg[li][0], s[li])));
        (lam, psi)
    };
    let (lam, psi) = comb(&ct.h, &ct.bquo, &ct.brem, &ct.btie, &ct.s);
    let (alam, apsi) = comb(&ct.ah, &ct.abquo, &ct.abrem, &ct.abtie, &ct.as_);
    Some(Combined { lam, psi, alam, apsi, xi_key })
}
#[allow(unused)] fn _u<F: PrimeField>(p: &Poly<F>) -> usize { p.coeffs().len() }

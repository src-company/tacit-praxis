use ark_ff::{One, UniformRand, Zero};
use rand::{rngs::StdRng, Rng, SeedableRng};
use tacit_praxis::ext::Ext;
use tacit_praxis::forms::*;
use tacit_praxis::grid::*;
use tacit_praxis::opening::Qap;
use tacit_praxis::pairing::MockPairing;
use tacit_praxis::system::{dot, Constraint, System};
type Fr = ark_bn254::Fr;

/// the forms agree with the ring computation they are defined by (Definition 5.1)
#[test]
fn forms_match_the_ring_computation() {
    let mut rng = StdRng::seed_from_u64(51);
    for (nu, k, d) in [(9usize, 1usize, 2usize), (13, 2, 4), (30, 3, 8)] {
        let m = matrix::<Fr>(b"seed", nu, k, d);
        let phi = forms_of(&m, nu, d);
        assert_eq!(phi.len(), (k + 1) * d, "n = (k+1) d_R forms");
        assert_eq!(phi[0], { let mut e = vec![Fr::zero(); nu + 1]; e[0] = Fr::one(); e }, "phi_0 = e_0");
        for e in 1..d { assert!(phi[e].iter().all(|x| x.is_zero()), "phi_e = 0 for 0 < e < d_R"); }
        let w: Vec<Fr> = (0..=nu).map(|i| if i == 0 { Fr::one() } else { Fr::rand(&mut rng) }).collect();
        let l = nu.div_ceil(d);
        for i in 0..k {
            let mut acc: Vec<Fr> = m[i][0].iter().map(|x| *x * w[0]).collect();
            for j in 1..=l {
                let what: Vec<Fr> = (0..d).map(|s| w.get((j - 1) * d + s + 1).copied().unwrap_or(Fr::zero())).collect();
                let p = ring_mul(&m[i][j], &what);
                for s in 0..d { acc[s] += p[s]; }
            }
            for s in 0..d { assert_eq!(dot(&phi[(i + 1) * d + s], &w), acc[s], "row {i}, coefficient {s}"); }
        }
    }
    assert_ne!(matrix::<Fr>(b"seed", 9, 1, 2), matrix::<Fr>(b"other", 9, 1, 2), "the seed fixes the matrix");
}

/// the grid decrypts with seed-derived forms (n = (k+1) d_R must divide q - 1)
#[test]
fn grid_with_seed_forms() {
    let mut rng = StdRng::seed_from_u64(52);
    for (k, d, k1, k2) in [(1usize, 2usize, 1usize, 2usize), (1, 4, 2, 2), (3, 2, 2, 2)] {
        let n = (k + 1) * d;
        let ext = Ext::new(n, Fr::from(5u64));
        let grid = Grid::new(n, k1, k2);
        let nu = 8;
        let w: Vec<bool> = (0..=nu).map(|i| i == 0 || rng.gen_bool(0.5)).collect();
        let wf: Vec<Fr> = w.iter().map(|&b| if b { Fr::one() } else { Fr::zero() }).collect();
        let (a, b) = ((0..=nu).map(|_| Fr::rand(&mut rng)).collect::<Vec<_>>(), (0..=nu).map(|_| Fr::rand(&mut rng)).collect::<Vec<_>>());
        let mut c: Vec<Fr> = vec![Fr::zero(); nu + 1]; c[0] = dot(&a, &wf) * dot(&b, &wf);
        let s = System::with_booleanity(nu, vec![Constraint { products: vec![(a, b)], c }]);
        let q = Qap::setup_cosets(&s);
        let seed: [u8; 13] = rng.gen();
        let phi = forms_from_seed::<Fr>(&seed, nu, k, d);
        let coins = sample(&mut rng, &q, &ext, &grid, 256);
        let msg: [u8; 32] = rng.gen();
        let ct: Ciphertext<Fr, MockPairing> = encrypt(&q, &ext, &grid, &phi, 256, &coins, msg);
        match decrypt(&q, &ext, &grid, &phi, &ct, &w) {
            Some((m, _)) => assert_eq!(m, msg),
            None => { // only when xi_key(w) = U_0(w) = 0, which Dec reports as bottom
                let z: Vec<Fr> = phi.iter().map(|p| dot(p, &wf)).collect();
                let u = ext.mul(&z, &ext.sigma(&z, n / 2 - 1));
                assert!(u[0].is_zero(), "decryption failed with a nonzero key weight (k {k}, d {d})");
            }
        }
    }
}

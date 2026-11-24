use ark_ff::UniformRand;
use rand::{rngs::StdRng, Rng, SeedableRng};
use tacit_praxis::group::{Encoding, Mock};
use tacit_praxis::pairing::GT;
use tacit_praxis::search::bsgs;
type Fr = ark_bn254::Fr;

fn fx(t: i64) -> Fr { if t >= 0 { Fr::from(t as u64) } else { -Fr::from((-t) as u64) } }

#[test]
fn bsgs_finds_every_t_in_range_and_nothing_outside() {
    let mut rng = StdRng::seed_from_u64(5);
    for bound in [1u64, 10, 1000, 100_000] {
        let base = Mock(Fr::rand(&mut rng));
        for _ in 0..30 {
            let t = rng.gen_range(-(bound as i64)..=bound as i64);
            let mut steps = 0;
            assert_eq!(bsgs(base, base.mul(fx(t)), bound, None, &mut steps), Some(t), "bound {bound}");
            assert!(steps <= 6 * ((bound as f64).sqrt() as u64 + 2), "about sqrt(B) steps ({steps} for B = {bound})");
        }
        let mut s = 0;
        assert_eq!(bsgs(base, base.mul(fx(bound as i64 + 7)), bound, None, &mut s), None, "outside the range: nothing");
        assert_eq!(bsgs(base, Mock(Fr::rand(&mut rng)), bound, None, &mut s), None, "a random target: nothing");
    }
}

#[test]
fn bsgs_over_bn254_gt() {
    let mut rng = StdRng::seed_from_u64(6);
    let base = GT::enc(Fr::rand(&mut rng));
    for t in [-3000i64, -1, 0, 17, 2999] {
        let mut s = 0;
        assert_eq!(bsgs(base, base.mul(fx(t)), 3000, None, &mut s), Some(t));
    }
}

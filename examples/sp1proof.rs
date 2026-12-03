//! encode the verifier of a gnark Solidity key and check a real SP1 proof against the equations
//!   cargo run --release --example sp1proof -- Groth16Verifier.sol sample-proof.json
use ark_bn254::{Fq, Fq2, Fr, G1Affine, G2Affine};
use num_bigint::BigUint;
use std::str::FromStr;
use tacit_praxis::enc::Builder;
use tacit_praxis::g16::{encode, p_big, Proof, Vk};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert_eq!(args.len(), 2, "usage: sp1proof Groth16Verifier.sol sample-proof.json");
    let sol = std::fs::read_to_string(&args[0]).unwrap();
    let json = std::fs::read_to_string(&args[1]).unwrap();

    let constant = |name: &str| -> Fq {
        let tag = format!("uint256 constant {name} = ");
        let rest = &sol[sol.find(&tag).unwrap_or_else(|| panic!("no {name}")) + tag.len()..];
        Fq::from_str(rest.split(';').next().unwrap()).ok().unwrap()
    };
    let g1 = |n: &str| G1Affine::new(constant(&format!("{n}_X")), constant(&format!("{n}_Y")));
    let g2 = |n: &str| {
        let f = |a: &str| Fq2::new(constant(&format!("{n}_{a}_0")), constant(&format!("{n}_{a}_1")));
        G2Affine::new(f("X"), f("Y"))
    };
    // the contract stores -beta, -gamma, -delta
    let vk = Vk {
        alpha: g1("ALPHA"),
        beta: -g2("BETA_NEG"),
        gamma: -g2("GAMMA_NEG"),
        delta: -g2("DELTA_NEG"),
        ic: std::iter::once(g1("CONSTANT")).chain((0..5).map(|i| g1(&format!("PUB_{i}")))).collect(),
    };

    let after = |key: &str| &json[json.find(&format!("\"{key}\"")).unwrap_or_else(|| panic!("no {key}")) + key.len() + 2..];
    let list = after("public_inputs");
    let public: Vec<Fr> = list[list.find('[').unwrap() + 1..list.find(']').unwrap()]
        .split(',')
        .map(|x| Fr::from_str(x.trim().trim_matches('"')).ok().unwrap())
        .collect();
    let enc = after("encoded_proof").split('"').nth(1).unwrap();
    // 32-byte words: exit code, vk root, nonce, then A, B (imaginary part first), C
    let word = |i: usize| -> Fq {
        let n = BigUint::parse_bytes(enc[64 * (3 + i)..64 * (4 + i)].as_bytes(), 16).unwrap();
        Fq::from(n)
    };
    let proof = Proof {
        a: G1Affine::new(word(0), word(1)),
        b: G2Affine::new(Fq2::new(word(3), word(2)), Fq2::new(word(5), word(4))),
        c: G1Affine::new(word(6), word(7)),
    };
    assert!(vk.verify(&public, &proof), "the proof does not verify natively");
    println!("native verification: ok");

    let mut wrong = public.clone();
    wrong[1] += Fr::from(1u64);
    for (label, x, want_ok) in [("the proof's own inputs", &public, true), ("a changed public input", &wrong, false)] {
        let started = std::time::Instant::now();
        let mut b = Builder::<Fr>::new(p_big(), 8);
        b.keep = false;
        encode(&mut b, &vk, x, Some(&proof));
        let s = b.stats.clone();
        println!(
            "{label}: {} unknowns, {} constraints, {} nonzeros, {} unsatisfied ({:.0} s)",
            b.unknowns(), s.constraints, s.nonzeros, s.unsatisfied, started.elapsed().as_secs_f64()
        );
        assert_eq!(s.unsatisfied == 0, want_ok);
    }
}

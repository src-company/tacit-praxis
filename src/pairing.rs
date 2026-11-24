//! A bilinear group for the factored scheme: encodings in G1, G2 and GT and a pairing. `MockPairing` keeps
//! exponents (e(a, b) = ab) for algebra tests; `Bn254` is the real thing.
use crate::group::{Encoding, Mock};
use ark_ec::{pairing::{Pairing, PairingOutput}, PrimeGroup};
use ark_ff::PrimeField;

pub trait Bilinear<F: PrimeField> {
    type G1: Encoding<F>;
    type G2: Encoding<F>;
    type GT: Encoding<F>;
    fn pair(a: Self::G1, b: Self::G2) -> Self::GT;
}

pub struct MockPairing;
impl<F: PrimeField> Bilinear<F> for MockPairing {
    type G1 = Mock<F>; type G2 = Mock<F>; type GT = Mock<F>;
    fn pair(a: Mock<F>, b: Mock<F>) -> Mock<F> { Mock(a.0 * b.0) }
}

// ── BN254 ──
fn ser<T: ark_serialize::CanonicalSerialize>(t: &T) -> Vec<u8> { let mut v = vec![]; t.serialize_compressed(&mut v).unwrap(); v }
type Fr = ark_bn254::Fr;
#[derive(Clone, Copy, PartialEq, Eq, Debug)] pub struct G1(pub ark_bn254::G1Projective);
#[derive(Clone, Copy, PartialEq, Eq, Debug)] pub struct G2(pub ark_bn254::G2Projective);
#[derive(Clone, Copy, PartialEq, Eq, Debug)] pub struct GT(pub PairingOutput<ark_bn254::Bn254>);

impl Encoding<Fr> for G1 {
    fn enc(v: Fr) -> Self { G1(ark_bn254::G1Projective::generator() * v) }
    fn zero() -> Self { G1(ark_bn254::G1Projective::default()) }
    fn add(self, o: Self) -> Self { G1(self.0 + o.0) }
    fn sub(self, o: Self) -> Self { G1(self.0 - o.0) }
    fn mul(self, k: Fr) -> Self { G1(self.0 * k) }
    fn bytes(&self) -> Vec<u8> { ser(&ark_ec::CurveGroup::into_affine(self.0)) }
}
impl Encoding<Fr> for G2 {
    fn enc(v: Fr) -> Self { G2(ark_bn254::G2Projective::generator() * v) }
    fn zero() -> Self { G2(ark_bn254::G2Projective::default()) }
    fn add(self, o: Self) -> Self { G2(self.0 + o.0) }
    fn sub(self, o: Self) -> Self { G2(self.0 - o.0) }
    fn mul(self, k: Fr) -> Self { G2(self.0 * k) }
    fn bytes(&self) -> Vec<u8> { ser(&ark_ec::CurveGroup::into_affine(self.0)) }
}
impl Encoding<Fr> for GT {
    fn enc(v: Fr) -> Self { GT(PairingOutput::<ark_bn254::Bn254>::generator() * v) }
    fn zero() -> Self { GT(PairingOutput::<ark_bn254::Bn254>::default()) }
    fn add(self, o: Self) -> Self { GT(self.0 + o.0) }
    fn sub(self, o: Self) -> Self { GT(self.0 - o.0) }
    fn mul(self, k: Fr) -> Self { GT(self.0 * k) }
    fn bytes(&self) -> Vec<u8> { ser(&self.0 .0) }
}
pub struct Bn254;
impl Bilinear<Fr> for Bn254 {
    type G1 = G1; type G2 = G2; type GT = GT;
    fn pair(a: G1, b: G2) -> GT { GT(ark_bn254::Bn254::pairing(a.0, b.0)) }
}

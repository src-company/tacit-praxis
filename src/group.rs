//! The encoding [v] of a field element. The template needs only a group of prime order q in which the
//! encoding is linear; `Mock` stores the exponent itself, which is the right tool for testing the algebra
//! (every identity of the scheme is an identity of exponents) and is, of course, not hiding.
use ark_ff::PrimeField;

pub trait Encoding<F: PrimeField>: Copy + PartialEq + core::fmt::Debug {
    fn enc(v: F) -> Self;
    fn zero() -> Self;
    fn add(self, o: Self) -> Self;
    fn sub(self, o: Self) -> Self;
    fn mul(self, k: F) -> Self;
    /// a canonical byte string (for search tables and the key oracle)
    fn bytes(&self) -> Vec<u8>;
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Mock<F: PrimeField>(pub F);

impl<F: PrimeField> Encoding<F> for Mock<F> {
    fn enc(v: F) -> Self { Mock(v) }
    fn zero() -> Self { Mock(F::zero()) }
    fn add(self, o: Self) -> Self { Mock(self.0 + o.0) }
    fn sub(self, o: Self) -> Self { Mock(self.0 - o.0) }
    fn mul(self, k: F) -> Self { Mock(self.0 * k) }
    fn bytes(&self) -> Vec<u8> { let mut v = vec![]; ark_serialize::CanonicalSerialize::serialize_compressed(&self.0, &mut v).unwrap(); v }
}

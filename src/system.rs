//! Boolean quadratic systems (Section 2.1). Unknowns w_1..w_N, w_0 = 1; constraint t reads
//! sum_f a_{t,f}(w) b_{t,f}(w) = w_0 c_t(w), with vectors in F^{N+1}. Booleanity w_j^2 = w_0 w_j is part of
//! every system (added by `with_booleanity`), so a witness lies in {0,1}^{N+1}.
use ark_ff::PrimeField;

#[derive(Clone, Debug)]
pub struct Constraint<F: PrimeField> {
    /// the pairs (a_f, b_f) of the products, dense vectors of length N+1
    pub products: Vec<(Vec<F>, Vec<F>)>,
    /// the right-hand side c_t (multiplied by w_0)
    pub c: Vec<F>,
}

#[derive(Clone, Debug)]
pub struct System<F: PrimeField> {
    pub n: usize,
    pub constraints: Vec<Constraint<F>>,
    /// how many Booleanity constraints `with_booleanity` appended (the last ones)
    pub n_bool: usize,
}

pub fn unit<F: PrimeField>(len: usize, i: usize) -> Vec<F> { let mut v = vec![F::zero(); len]; v[i] = F::one(); v }
pub fn dot<F: PrimeField>(v: &[F], w: &[F]) -> F { v.iter().zip(w).map(|(a, b)| *a * b).sum() }

impl<F: PrimeField> System<F> {
    /// a system of `n` unknowns with the given constraints and the Booleanity of every unknown
    pub fn with_booleanity(n: usize, mut constraints: Vec<Constraint<F>>) -> Self {
        for j in 1..=n {
            constraints.push(Constraint { products: vec![(unit(n + 1, j), unit(n + 1, j))], c: unit(n + 1, j) });
        }
        System { n, constraints, n_bool: n }
    }
    /// the residual of constraint t at an assignment (w_0 must be 1)
    pub fn residual(&self, t: usize, w: &[F]) -> F {
        let k = &self.constraints[t];
        k.products.iter().map(|(a, b)| dot(a, w) * dot(b, w)).sum::<F>() - w[0] * dot(&k.c, w)
    }
    /// the constraints other than Booleanity
    pub fn core(&self) -> &[Constraint<F>] { &self.constraints[..self.constraints.len() - self.n_bool] }
    pub fn f_max(&self) -> usize { self.core().iter().map(|k| k.products.len()).max().unwrap_or(1) }
    pub fn is_witness(&self, w: &[F]) -> bool {
        w.len() == self.n + 1 && w[0] == F::one() && (0..self.constraints.len()).all(|t| self.residual(t, w).is_zero())
    }
    /// the public symmetric test matrix C_t of constraint t: <C_t, W> = 0 is the test (Section 2.2)
    pub fn test_matrix(&self, t: usize) -> Vec<Vec<F>> {
        let n1 = self.n + 1;
        let half = F::from(2u64).inverse().unwrap();
        let mut m = vec![vec![F::zero(); n1]; n1];
        let k = &self.constraints[t];
        let mut add_sym = |x: &[F], y: &[F], s: F| {
            for i in 0..n1 { if x[i].is_zero() && y[i].is_zero() { continue; }
                for j in 0..n1 { m[i][j] += s * half * (x[i] * y[j] + y[i] * x[j]); } }
        };
        for (a, b) in &k.products { add_sym(a, b, F::one()); }
        add_sym(&unit(n1, 0), &k.c, -F::one());
        m
    }
}

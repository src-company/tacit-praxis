# tacit-praxis

An early, in-progress implementation of the witness-encryption scheme from ["Praxis: Practical Witness Encryption for NP"](https://eprint.iacr.org/2026/2971) (Tse, Vanjani, Vesely), built in layers that follow the paper section by section, each tested before the next.

**Status: not a working encryptor/decryptor yet.** This crate has the core building blocks, each proven out on BN254 with small test systems:

- `enc` — equations modulo the verifier's base field as exact Boolean constraints: the first layer of the Groth16 verifier encoder (the verifier itself is not encoded yet)
- `system` — Boolean quadratic systems (the statements Praxis encrypts to), Section 2.1 / Definition 4.1
- `template` — the rank template (one table, a test mask, a key in the corner, the search), Section 2.2
- `opening` — the factored table over a QAP and pairings, Section 2.3
- `weights` / `weights2` — the weights and ties that shorten the search, Section 2.4
- `grid` — shared factors across tied copies, Section 2.5
- `ext`, `poly`, `fastpoly`, `pairing`, `search`, `forms` — supporting field, polynomial, pairing and search code

All tests pass on the real curve, including a full lock-and-unlock of a message through the whole construction (`tests/grid.rs`), but only at small, hand-built system sizes. Nothing here has been run at the size of a real statement (SP1's circuit is roughly 2^18.6 Boolean unknowns), and there is no `praxis-gate` program yet — the piece that would turn this into a lock on an actual condition.

This is not a security review, and nothing here should be used to protect real value. It extends the Groth16 setup from Tacit's [Praxis ceremony](https://tacit.finance/praxis/), which added 265 public contributions to Succinct's original 18 for SP1 v6.1.0's verifier circuit.

```
cargo test --release
```

Paper: Tse, Vanjani, Vesely, "Praxis: Practical Witness Encryption for NP", ePrint 2026/2971. The paper's own formal proofs (Lean 4) are at [psivesely/praxis-lean](https://github.com/psivesely/praxis-lean); this repository is a separate, from-scratch implementation.

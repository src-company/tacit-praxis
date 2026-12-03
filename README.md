# tacit-praxis

An early, in-progress implementation of the witness-encryption scheme from ["Praxis: Practical Witness Encryption for NP"](https://eprint.iacr.org/2026/2971) (Tse, Vanjani, Vesely), built in layers that follow the paper section by section, each tested before the next.

**Status: not a working encryptor/decryptor yet.** This crate has the core building blocks, each proven out on BN254 with small test systems:

- `enc` — equations modulo the verifier's base field as exact Boolean constraints
- `g16` — a Groth16 verifier on BN254 written with them: about 849,000 Boolean unknowns, 5,688 constraints, at most 704 products in one (the paper reports 391,693 unknowns for its own encoding). The sample SP1 proof made with the Praxis ceremony's key satisfies it
- `system` — Boolean quadratic systems (the statements Praxis encrypts to), Section 2.1 / Definition 4.1
- `template` — the rank template (one table, a test mask, a key in the corner, the search), Section 2.2
- `opening` — the factored table over a QAP and pairings, Section 2.3
- `weights` / `weights2` — the weights and ties that shorten the search, Section 2.4
- `grid` — shared factors across tied copies, Section 2.5
- `ext`, `poly`, `fastpoly`, `pairing`, `search`, `forms` — supporting field, polynomial, pairing and search code

All tests pass on the real curve, including a full lock-and-unlock of a message through the whole construction (`tests/grid.rs`), but encryption and decryption have only run on small, hand-built systems. The verifier encoding is checked constraint by constraint at full size, and has not been joined to the encryptor. The paper's parameters were chosen for its own encoding and have not been re-derived for this one. There is no `praxis-gate` program yet — the piece that would turn this into a lock on an actual condition.

This is not a security review, and nothing here should be used to protect real value. It extends the Groth16 setup from Tacit's [Praxis ceremony](https://tacit.finance/praxis/), which added 265 public contributions to Succinct's original 18 for SP1 v6.1.0's verifier circuit.

```
cargo test --release

# encode a verifier and check a proof against it (about 5 minutes, one core)
cargo run --release --example sp1proof -- Groth16Verifier.sol sample-proof.json
```

The two files for the Praxis ceremony's key are in [ceremony-phase2/final](https://github.com/src-company/tacit/tree/main/ceremony-phase2/final).

Paper: Tse, Vanjani, Vesely, "Praxis: Practical Witness Encryption for NP", ePrint 2026/2971. The paper's own formal proofs (Lean 4) are at [psivesely/praxis-lean](https://github.com/psivesely/praxis-lean); this repository is a separate, from-scratch implementation.

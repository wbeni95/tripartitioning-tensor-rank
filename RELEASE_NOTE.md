# Release note: P_d asymptotic rank lower bounds, version 1.0.1

Release date: 2026-11-29.
Changes in 1.0.1 (2026-11-29): release date corrected to 2026-11-29 (the actual publication date); Zenodo metadata file `.zenodo.json` added. No change to any statement, proof, script or output.

## What is released

A short paper with complete proofs and its exact verification scripts:
- `paper/Pd_rank_lower_bounds.tex` and `paper/Pd_rank_lower_bounds.pdf`.
- `scripts/` contains six Python programs (standard library only); `outputs/` holds their recorded outputs.
- `README.md`, `NOTICE`, `LICENSE` (Apache-2.0, code) and `LICENSE-DATA` (CC BY 4.0, everything else).
- `MANIFEST_SHA256.txt` gives the SHA-256 of every other file of the release.

## Results

All three theorems hold over every field F. ω_F is the exponent of matrix multiplication over F.
- **Theorem 1.** AR(P_d) ≥ C(3d,d) · 2^{(ω_F/2−1)μ_d}.
  - Its ω-free form: ω_F > 2 implies AR(P_d) > C(3d,d) for every d ≥ 1.
  - The statement and proof are the same as in the author's open-problems column submitted in November 2026.
- **Theorem 2.** A two-level laser bound.
  - If ω_F ≥ 9/4: AR(P_2) > 17.5 and AR(P_3) > 106.
  - The proof is written out completely for the first time in this release.
- **Theorem 3.** The route "degenerate powers of P_d into matrix multiplication, then apply the asymptotic sum
  inequality" is capped at C(3d,d)^{ω/2}. If ω_F = 9/4, the cap for P_3 is below 147.

The values at ω = 9/4 are conditional on the OpenAI claim ω = 9/4 (preprint of 2026-11-24, not peer reviewed) and are
stated as implications. The lower bounds need only ω_F ≥ 9/4. The cap grows with ω, so its values hold for
ω_F = 9/4 (and stay below the known border-rank bounds 26 and 150 whenever ω_F ≤ 2.26).

## New in this version (compared with the column text)

- Lemma 1, the laser method in zero-penalty form for arbitrary blocks, with a complete proof.
- Lemma 2, the Gibbs criterion for maximal entropy.
- Theorem 2 and its complete proof, including the second laser step inside the P_1 blocks.
- Check C, an integer-only certificate of the Theorem 2 values, independent of checks A and B.
- Theorem 3 stated as a theorem. Its proof spells out how a degeneration onto oblique tensors is reduced to a
  restriction.

## Status

- Not peer reviewed.
- No human has checked the proofs.
- Written with AI assistance (Claude, by Anthropic) under the author's direction.
- Theorems 1 and 3 (column wording) were checked by independent AI referee agents on 2026-11-28.
- Lemma 1, Lemma 2, Theorem 2 and the Theorem 3 proof were checked by an independent AI referee agent on 2026-11-29
  (re-run of all scripts plus an independent exact evaluation of Theorem 2).

# Lower bounds on the asymptotic rank of the tripartitioning tensors P_d

Version 1.0.1 (2026-11-29). Author: Benjamin Weisz.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24647527.svg)](https://doi.org/10.5281/zenodo.24647527)

**Cite as:** Benjamin Weisz, *Lower bounds on the asymptotic rank of the tripartitioning tensors P_d*, Zenodo, 2026. doi:[10.5281/zenodo.24647527](https://doi.org/10.5281/zenodo.24647527) (all versions); version 1.0.1: doi:[10.5281/zenodo.24647528](https://doi.org/10.5281/zenodo.24647528).

**Paper:** `paper/Pd_rank_lower_bounds.pdf` (LaTeX source `paper/Pd_rank_lower_bounds.tex`).

## Statements

P_d is the C(3d,d) × C(3d,d) × C(3d,d) tensor whose entry at a triple of d-subsets of [3d] is 1 if the three sets
partition [3d], and 0 otherwise. ω_F is the exponent of matrix multiplication over the field F. All three theorems
are unconditional.

- **Theorem 1.** AR_F(P_d) ≥ C(3d,d) · 2^{(ω_F/2 − 1) μ_d}, with μ_d = ⌊3d/2⌋ · 4d/(3(3d−1)).
  - **ω-free form (Theorem A):** if ω_F > 2, then AR_F(P_d) > C(3d,d) for every d ≥ 1.
- **Theorem 2.** A two-level laser-method bound. It uses a blocking of [3d] into triples, with a second laser step
  inside the P_1 blocks.
- **Theorem 3.** Take any degeneration of a power of P_d into a direct sum of matrix multiplication tensors and apply
  the asymptotic sum inequality. The resulting lower bound is at most C(3d,d)^{ω/2}.

**Conditional values.** The Theorem 1 and Theorem 2 columns hold if ω_F ≥ 9/4. The last column is C(3d,d)^{ω/2}
evaluated at ω = 9/4; it is the cap on this route if ω_F = 9/4. The value ω_F = 9/4 is the claim of an OpenAI
preprint of 2026-11-24, which has not been peer reviewed.

| d | C(3d,d) | Theorem 1 | Theorem 2 | cap of Theorem 3 at ω = 9/4 |
|---|---|---|---|---|
| 1 | 3 | > 3.17 | (same) | < 3.45 |
| 2 | 15 | > 17.2 | > 17.5 | between 21 and 22 |
| 3 | 84 | > 99.8 | > 106 | between 146 and 147 |

## Verification

The scripts need Python 3 and its standard library only. Decisions are made by exact integer or rational
comparisons. `outputs/` holds the recorded outputs.

```
python scripts/check_numbers.py
python scripts/check_A_pair_blocking.py 4
python scripts/check_B_pair_blocking.py 1      # also 2, 3, 4
python scripts/check_A_twolevel.py 2 21/8 15/4 35/2
python scripts/check_A_twolevel.py 3 39/20 17/8 106
python scripts/check_B_twolevel.py 2 21/8 15/4 35/2
python scripts/check_B_twolevel.py 3 39/20 17/8 106
python scripts/check_C_twolevel_integer.py 2 21/8 15/4 9/4 35/2 1755/100 1756/100
python scripts/check_C_twolevel_integer.py 3 39/20 17/8 9/4 106 10617/100 10618/100
```

All runs together take well under a minute on a desktop computer. `MANIFEST_SHA256.txt` lists the SHA-256 of every
other file of the release.

## Status

This work is directed by Benjamin Weisz, who sets its goals, decides on publication and is responsible for its content.
Nearly all of the proofs, code, computations and text were produced by an AI system (Claude, by Anthropic) working
under that direction.

**Review status.** This work has not been peer reviewed. Its proofs have been checked only by the verification
scripts and by AI agents. No human has reviewed them, and the author does not count himself as a reviewer.

## Licence

Code (`scripts/`) is under Apache-2.0. Paper, outputs and documentation are under CC BY 4.0. See `NOTICE`.

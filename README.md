# PC-2442 · Nonlinear stability of spherical Einstein–Vlasov stars

[Theorem 1 and Corollary 1](PROOF.md) give global stability at sufficiently small central redshift for regular spherical initial data. The two errors are the energy-weighted integral of the absolute distribution difference and the supremum of the compactness difference. The redshift range depends on the profile. The initial tolerance may also depend on the star, the compact initial support neighborhood and the desired error.

Sections 2–4 control the gravitational term under a momentum bound. Section 5 uses the density estimates along characteristics to improve that bound. Section 6 closes both estimates for all positive and negative times. Appendix A explains the regularity restriction for equal Casimirs and constructs constraint states with high momentum concentration.

## Reproduce the verification

Run the commands from this directory. The [recorded run](outputs/verification_output.txt) used Python 3.12.13, SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1, Lean 4.35.0 and Mathlib v4.35.0. For the same Python dependencies in an active virtual environment, run

```sh
python3 -m pip install sympy==1.14.0 numpy==2.5.5 scipy==1.18.1
```

With Elan and Lake installed, use the pinned toolchain and dependency manifest to prepare a local Mathlib cache.

```sh
lake exe cache get
```

If a compatible build is already available, skip this preparation and set `MATHLIB_CACHE` to its `.lake` directory. The default is `.lake` here. The checker searches `packages/*/.lake/build/lib/lean` and `build/lib/lean` inside that directory. The cache must include all imports of both Lean files. Use `LEAN_BIN` to select a specific Lean executable if needed.

Run the combined verifier with `SKIP_LEAN` unset.

```sh
python3 -I -B verify_pc2442.py > outputs/verification_output.txt
```

A successful full run exits with code zero and ends with the count of eleven checked declarations and a final success message. For Python checks alone use `SKIP_LEAN=1 python3 -I -B verify_pc2442.py`. For compilation and raw axiom reports alone use `sh check_lean.sh`.

## Reading the results

| Check | Recorded result |
| --- | --- |
| Exact SymPy identities | Field remainder and (6), transport and moments, curl and signed boundary example, boost derivatives and Lane–Emden square passed |
| Instantaneous conservation on a nonstatic datum | Five relative rates below `4e-17` |
| Cutoff and dual estimates | Nine power laws, oscillatory error bounds and tests across vacuum passed |
| Static profiles | Four powers at four redshifts with aligned surfaces and four-mode Ritz diagnostics |
| Integrated identity (6) | Maximum normalized residual `7.42e-11` on sixteen states |
| Lean 4.35.0 | Ten declarations in [PC2442.lean](PC2442.lean) and one in [RadialGap.lean](RadialGap.lean) passed |

In the profile table, `X` and `Xkappa` are the limiting and relativistic surface locations, `Vkappa` is the scaled mass there, and `env/kap` is the density and mass combination in (3) divided by the redshift parameter. `rel Y` is the maximum sampled relative profile difference. `gap N` is the analytic constant from (5). `Ritz N` and `Ritz R` are the smallest quotients on the four test modes. `transfer` uses sampled coefficient extrema. These finite samples cannot certify a uniform lower bound.

[The verifier](verify_pc2442.py) calls [the shell checker](check_lean.sh) with warnings treated as errors, checks the Lean version and source hashes across compilation, and requires exactly `[propext, Classical.choice, Quot.sound]` as the axiom set for each named result. [Verification Scope](PROOF.md#verification-scope) maps the formal implications and the numerical diagnostics to the analytic proof. The full evolution theorem remains a written proof.

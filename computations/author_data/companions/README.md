# Companion certificates (Section 6.2, identity (6.4))

## Status

| File | $u$ | Multiplier $D_{k,v}(w)$ | Status |
|---|---|---|---|
| `uniform_k3_certificate.json` | generic | $1-w^2$ | present, verified |
| `uniform_k4_zero_certificate.json` | $1$ ($v=0$) | degree 17: $(w+1)^2(w^5+2w^4-w-1)^3$ | present, verified |
| `uniform_k4_half_certificate.json` | $w$ ($v=\tfrac12$) | degree 20 | present, verified |
| `uniform_k5_zero_certificate.json` | $1$ | degree 25 | present, verified |
| `uniform_k5_half_certificate.json` | $w$ | degree 42 | present, verified |
| `uniform_k6_zero_certificate.json`, `uniform_k6_half_certificate.json` | $1$, $w$ | | **missing** (see below) |

```bash
python3 verify_companions.py     # verifies every uniform_k*_certificate.json present (about 10 s in total)
```

`verify_companions.py` expands $\sum_i\mathcal T_iP_i$ in $\mathbb Z[w^{\pm1},u^{\pm1},a_0^{\pm1},\dots,a_{2k}^{\pm1}]$. It compares the result with $D_{k,v}(w)$ times the bracket in (6.4), with $u$ left free or specialized to $1$ or $w$, and checks that $D_{k,v}\neq0$. The operators and the target are in `companion_ops.py`.

As a control, the same code reproduces the printed $k=2$ certificate (6.2) exactly. Changing a single coefficient or the multiplier makes the check fail.

### File format

Each file has the following fields:

- `k`;
- `u`: `"generic"`, `"1"` or `"w"`;
- `target_multiplier`: a list of `[[w_exp, u_exp], int]`;
- `entries`: lists `[i, alpha, coefficient]`, where `coefficient` is a list of `[[w_exp, u_exp], int]`. An entry contributes $c(w,u)\prod_h a_h^{\alpha_h}$ to $P_i$. Here $q=w^2$.

## Differences from the text of Lemma 6.4

These are small changes to the paper; none of them affects a theorem.

1. **Nontrivial multipliers.** The proof says $D_{k,v}=1$ for $k=3,4,5$. Every certificate here carries a nonzero multiplier $D_{k,v}(w)$; they are listed in the status table above. The proof's own argument for $k=6$ (cancel $D_{k,v}$ off its zero set, then apply the identity theorem) applies verbatim.

   **Suggested wording:** "each file specifies, in its field `target_multiplier`, a nonzero polynomial $D_{k,v}(w)$."
2. **k = 4 is certified only at v ∈ {0, ½}.** The lemma states $k=4$ for every $v\in\mathbb Q$, but the certificates here are at $u=1$ and $u=w$ only. A generic-$u$ certificate on the support found has denominators involving $u$, for example $(w+u)^2$.

   This is all the paper needs. The proof of Theorem 6.3 uses the lemma only at $v=0$ and $v=\frac12$, and Theorem 7.6 uses $u=1$.

   **Suggested change:** state Lemma 6.4 for $k=3$ with $v\in\mathbb Q$, and for $k=4,5,6$ with $v\in\{0,\frac12\}$. Rename the file references accordingly: `uniform_k4_zero/half_certificate.json`.

## k = 6: found numerically, not yet produced exactly

**Numerical solution at u = 1.** A solution modulo $p=2^{31}-1$ exists at $u=1$. The search uses the per-operator box `opsup2.py` with degree allowance $i+5$, which has 3,193,574 unknowns. The C solver finds it in about 2.5 h, using 3.4 GB.

**Support.** The solution's support has 111,245 monomials, and they are linearly independent, so the solution on that support is unique. The support is saved in `search/k6_zero_support.txt.xz`.

**Multiplier.** The multiplier $D_{6,0}(w)$ was determined exactly: degree 91, divisible by $w^5$, coefficients up to about $6\cdot10^9$, stable over four primes. It is saved in `search/k6_zero_denominator.json`.

**Why the exact certificate was not produced.** It would have about $10^5$ entries, each a polynomial in $w$ of degree up to about 240 with large integer coefficients. That is tens of millions of terms, and several hundred MB of JSON. This exceeds:

- what this machine can reconstruct (2 cores, 8 GB);
- GitHub's 100 MB per-file limit;
- the in-memory verifier.

**What it needs.** A streaming verifier that works one tail monomial at a time, as the paper describes for $k=6$, and an archive such as Zenodo for the data.

**u = w.** The search at $u=w$ was not completed.

**To finish k = 6** on a larger machine:

1. Run `search/opsup2.py 6 5 k6.sup`.
2. Run `ech 6 0 0 0 12345 1 2147483647 k6.sup` and the same with `u = w`.
3. Shrink the support, then run `search/recon_big.py` with 340 points (N = NY = 340).
4. Write the result in the format above and verify it.

**What depends on k = 6.** Only Theorem 6.3 for $k=6$ (odd ranks $\ge13$) and Theorem 7.6 for $k=6$ (even ranks $\ge14$). None of the classifications in Section 3 use it.

## How the certificates were found (`search/`)

1. **Numerical search.** Solve (6.4) modulo $p$ at numerical $w$, and at $u=1$, $u=w$ or numerical $u$, with each $P_i$ supported in a box. The solvers are `ech.c` (C, sparse column echelon) and `search.py` (the same algorithm in Python).

   The boxes for $k\ge4$ come from `opsup2.py`. For operator $i$, the exponents are ≤ 2 except:

   - 0 at position $i$;
   - ≤ 1 at positions $i\pm1$;
   - ≤ 1 for $a_0$;
   - a growing cap on $a_{2k}$.

   The total degree is at most $i+4$, or $i+5$ for $k=6$. This pattern was read off the $k=3,4,5$ solutions.
2. **Shrinking the support.** The support is reduced to linearly independent columns, so the solution on it is unique.
3. **Exact reconstruction.**
   - The scripts are `recon.py` (generic $u$, 2-D interpolation), `recon_fast.py` and `recon_big.py` ($u=1$ or $w$).
   - Evaluate the solution at many $w$ modulo several primes.
   - Find the common denominator $D(w)$ by rational reconstruction.
   - Interpolate $y=Dx$, and lift by CRT with rational reconstruction until the result is stable.
4. **Export and verification.** `export_json.py` and `export_spec.py` write the JSON files, which `verify_companions.py` then checks exactly. The verification is independent of steps 1–3.

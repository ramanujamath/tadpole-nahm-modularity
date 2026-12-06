# Companion certificates (Section 6.2, identity (6.4))

## Status

| File | Status |
|---|---|
| `uniform_k3_certificate.json` | **present, verified**, u generic |
| `uniform_k4_certificate.json` | missing |
| `uniform_k5_zero_certificate.json`, `uniform_k5_half_certificate.json` | missing |
| `uniform_k6_zero_certificate.json`, `uniform_k6_half_certificate.json` | missing |

```bash
python3 verify_companions.py     # verifies every uniform_k*_certificate.json present (under a second for k = 3)
```

`verify_companions.py` expands $\sum_i\mathcal T_iP_i$ in $\mathbb Z[w^{\pm1},u^{\pm1},a_0^{\pm1},\dots,a_{2k}^{\pm1}]$ and compares it with $D_{k,v}(w)$ times the bracket in (6.4). The operators and the target are implemented in `companion_ops.py`. As a control, the same code reproduces the printed $k=2$ certificate (6.2) exactly. Changing a single coefficient or the multiplier makes the check fail.

### File format

Each file has the following fields:

- `k`;
- `u`: `"generic"`, `"1"` ($v=0$) or `"w"` ($v=\tfrac12$);
- `target_multiplier`: the polynomial $D_{k,v}$, as a list of `[[w_exp, u_exp], int]`;
- `entries`: lists `[i, alpha, coefficient]`, where `coefficient` is a list of `[[w_exp, u_exp], int]`. An entry contributes $c(w,u)\prod_h a_h^{\alpha_h}$ to $P_i$. Here $q=w^2$.

## The k = 3 certificate needs D = 1 − q, not D = 1

The paper says that $D_{k,v}=1$ for $k=3,4,5$. The certificate here satisfies (6.4) with $D_{3,v}=1-q$, for $u$ an independent indeterminate. Its coefficients are Laurent polynomials in $w,u$ with integer coefficients of absolute value at most 9.

The proof of Lemma 6.4 is unaffected. Since $1-q\neq0$ for $|q|<1$, the cancellation step already written for $k=6$ applies verbatim.

A certificate with $D=1$ probably exists: the linear system stays solvable at $w=\pm1$. Finding one requires choosing the solution differently. The one here is the unique solution on a support of 1405 monomials, and its only non-monomial denominator is $1-q$.

**Suggested change to the paper:** in the proof of Lemma 6.4, replace "Set $D_{k,v}=1$ for $k=3,4,5$" by "For $k=3$ the file also specifies $D_{3,v}=1-q$", or by a statement covering every file that carries a `target_multiplier`.

## How the k = 3 certificate was found (`search/`)

1. **Numerical search.** Solve (6.4) modulo $p=2^{31}-1$ at random numerical $(w,u)$, with $P_i$ supported in a box: $a_0$ exponent ≤ 1, other exponents ≤ E, total degree ≤ D. The tools are `search.py` (Python) and `ech.c` (the same algorithm in C). For $k=3$ the box $(E,D)=(4,8)$ has 24282 unknowns and contains a solution.
2. **Shrinking the support.** `shrink.py` reduces the support to 1405 linearly independent columns, so the solution on it is unique.
3. **Exact reconstruction.** `recon.py` evaluates that solution on a grid of $(w,u)$ and interpolates in $w$ and then $u$, modulo three primes. It checks the result at off-grid points and lifts by CRT. All three primes agree, and the coefficients are single-digit integers.
4. **Export.** `export_json.py` writes the JSON file, which `verify_companions.py` then checks exactly. The verification is independent of steps 1–3.

## k = 4, 5, 6: not yet found

**k = 4.** The boxes $(E,D)=(3,10)$, $(4,9)$ and $(3,11)$, with 282080, 255200 and 397728 unknowns, contain **no** solution. The box $(4,10)$ has 430720 unknowns. Its elimination did not finish in the time available on this machine (2 cores); the sparse elimination slows down badly in the columns of the last operators. A solution would then need the same two-variable reconstruction as $k=3$.

**k = 5 and 6.** These have 11 and 13 tail variables. Boxes of the corresponding size have millions of unknowns, which is beyond this approach without a much larger machine or a better solver (structured Gaussian elimination, or block Wiedemann).

**What depends on these files.**

- Theorem 3.8 (rank 9) uses the companions with $k\le4$, so it needs `uniform_k4_certificate.json`.
- Corollary 3.7 (rank 7) uses $k\le3$, which is covered.
- $k=5,6$ enter only Theorem 6.3 and Theorem 7.6 for ranks $2m+1\ge11$ and $2m\ge12$.

**The original files.** If you still have the files from the original computation, place them here under the names above and run `verify_companions.py`. It checks them in the same way, including `target_multiplier` for $k=6$.

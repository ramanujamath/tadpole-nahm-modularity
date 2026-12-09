# Companion certificates (Section 6.2, identity (6.4))

## Status

All companion certificates used in the paper are present and verified exactly.

| File | $u$ | Multiplier $D_{k,v}(w)$ | Size |
|---|---|---|---|
| `uniform_k3_certificate.json` | generic | $1-w^2$ | small |
| `uniform_k4_zero_certificate.json` | $1$ ($v=0$) | degree 17: $(w+1)^2(w^5+2w^4-w-1)^3$ | small |
| `uniform_k4_half_certificate.json` | $w$ ($v=\tfrac12$) | degree 20 | small |
| `uniform_k5_zero_certificate.json` | $1$ | degree 25 | 14,511 entries |
| `uniform_k5_half_certificate.json` | $w$ | degree 42 | 14,504 entries |
| `uniform_k6_zero_certificate.jsonl.xz` | $1$ | degree 91, divisible by $w^5$ | 111,245 entries, 13,486,497 coefficients (45 MB compressed, 273 MB raw) |
| `uniform_k6_half_certificate.jsonl.xz` | $w$ | $6D_{6,1/2}$, degree 114, divisible by $w^8$ | 111,545 entries, 7,730,703 coefficients (35 MB compressed) |

```bash
python3 verify_companions.py          # k = 3, 4, 5 (about 10 s)
python3 verify_companions_stream.py uniform_k6_zero_certificate.jsonl.xz uniform_k6_half_certificate.jsonl.xz   # k = 6 (under a minute each)
```

`verify_companions.py` expands $\sum_i\mathcal T_iP_i$ in $\mathbb Z[w^{\pm1},u^{\pm1},a_0^{\pm1},\dots,a_{2k}^{\pm1}]$. It compares the result with $D_{k,v}(w)$ times the bracket in (6.4), with $u$ left free or specialized to $1$ or $w$, and checks that $D_{k,v}\neq0$. The operators and the target are in `companion_ops.py`.

As a control, the same code reproduces the printed $k=2$ certificate (6.2) exactly. Changing a single coefficient or the multiplier makes the check fail.

`verify_companions_stream.py` checks the same identity for the large $k=6$ files, one entry at a time. Both sides have integer coefficients. In one pass it computes an exact bound $B$ on the absolute value of every coefficient of both sides; it then checks the identity coefficientwise modulo the primes $p_1=2^{61}-1$ and $p_2=2305843009213693921$, after asserting $p_1p_2>2B$. A difference of integers that is divisible by $p_1p_2$ and smaller than it in absolute value is zero, so this proves the identity over $\mathbb Z$. It reuses the target of `companion_ops.py`; its operator code agrees with `companion_ops.T` on random samples. As controls, it accepts the $k=5$ certificates converted to the same format and rejects them after a single coefficient is changed.

### File format

`.json` files have the fields `k`; `u` (`"generic"`, `"1"` or `"w"`); `target_multiplier`, a list of `[[w_exp, u_exp], int]`; and `entries`, lists `[i, alpha, coefficient]` where `coefficient` is a list of `[[w_exp, u_exp], int]`. An entry contributes $c(w,u)\prod_h a_h^{\alpha_h}$ to $P_i$. Here $q=w^2$.

`.jsonl.xz` files (k = 6) are xz-compressed JSON lines: the first line is a header with the same fields `k`, `u`, `target_multiplier`, and every further line is one entry `[i, alpha, coefficient]` in the same format.

### Scope of Lemma 6.4

The certificate for $k=3$ holds for generic $u$, i.e. every $v\in\mathbb Q$; for $k=4,5,6$ there are certificates at $u=1$ ($v=0$) and $u=w$ ($v=\tfrac12$). This is what Theorem 6.3 ($v=0,\tfrac12$) and Theorem 7.6 ($u=1$) use, and Lemma 6.4 is stated accordingly.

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

## How the k = 6 certificates were computed (`search/`)

The original pipeline (steps 1–4 above) solves the system once per evaluation point, which for $k=6$ would take days. The $k=6$ certificates were computed instead with a $w$-adic lifting solver:

1. **Support.** For $u=1$, the support `search/k6_zero_support.txt.xz` (111,245 columns) from the earlier mod-$p$ search. For $u=w$, the $u=1$ support together with all its neighbours at distance one inside the `opsup2.py` box (578,461 columns) was solved with `ech` at a random point (4 minutes), and the solution support was shrunk to 111,545 linearly independent columns: `search/k6_half_support.txt.xz`. The solution on each support is unique.
2. **Lifting.** `search/lift.c` builds the sparse column echelon of the system at one point $w_0$ (7 s), then computes the power series of the solution in $t=w-w_0$ term by term, reusing the echelon (0.1 s per term). Columns whose operator coefficient involves a negative power of $w$ are rescaled.
3. **Multiplier.** For $u=1$ the multiplier $D_{6,0}$ was known (`k6_zero_denominator.json`). For $u=w$ the series of random combinations of the solution was dumped (`DUMP=...`) and `search/pade.py` found the common denominator by Padé approximation; four combinations and three 61-bit primes agree, giving `k6_half_denominator.json` (degree 114).
4. **Numerators.** `lift.c` multiplies the series by $D(w_0+t)$, checks that it terminates (degree 195 for $u=1$ and 210 for $u=w$, followed by 49–144 zero terms), and shifts back to powers of $w$. This takes about 95 s per 61-bit prime.
5. **Exact coefficients.** `search/crt.py` combines three primes by CRT; the result is stable from two to three primes. For $u=w$ the coefficients have denominators dividing 6, so the file uses the multiplier $6D_{6,1/2}$. The pipeline was validated on $k=5$: it reproduces all 14,511 entries of `uniform_k5_zero_certificate.json` exactly.

The verification (`verify_companions_stream.py`) is independent of all of these steps.

```bash
cd search
gcc -O3 -o lift lift.c
P=2305843009213693951
xz -dk k6_zero_support.txt.xz
python3 prep.py 6 0 $P k6_zero_denominator.json z1
./lift 6 98765 0 $P k6_zero_support.txt z1.tgt z1.D 230 z1.out     # repeat for two more primes
python3 crt.py k6_zero_support.txt z1.out z2.out z3.out --write ../uniform_k6_zero_certificate.jsonl.xz --k 6 --u 1 --D k6_zero_denominator.json
```

# Companion certificates (Section 6)

Lemma 6.4 of the paper reduces the companion identity of index $k$ to a Laurent-polynomial identity (6.5)

$$\sum_{i=1}^{2k}\mathcal T_iP_i=D_{k,v}(w)\Bigl(w^{k^2}u^ka_{2k}\prod_{h<k}a_{2h+1}^2-M_kR_k(a_{2k})\Bigr),$$

where $\mathcal T_i$ are explicit operators, $M_k=a_0\cdots a_{2k}$, $q=w^2$, and $R_k(e)=\sum_jA_{k,j}(q)(-w/u;q)_je^j$. A certificate is a list of Laurent polynomials $P_1,\dots,P_{2k}$ together with a nonzero polynomial $D_{k,v}(w)$. The operators and the right-hand side are implemented in `companion_ops.py`.

| File | $u$ | entries | $D_{k,v}$ | size |
|---|---|---|---|---|
| `uniform_k2_certificate.json` | generic | 22 | 1 | the identity (6.2) printed in the paper |
| `uniform_k3_certificate.json` | generic | 1,405 | $1-w^2$ | 0.2 MB |
| `uniform_k4_zero_certificate.jsonl.xz` | 1 ($v=0$) | 1,668 | degree 10 | 0.02 MB |
| `uniform_k4_half_certificate.jsonl.xz` | $w$ ($v=\frac12$) | 1,630 | degree 14 | 0.02 MB |
| `uniform_k5_zero_certificate.jsonl.xz` | 1 | 14,511 | degree 25 | 0.7 MB |
| `uniform_k5_half_certificate.jsonl.xz` | $w$ | 14,504 | degree 42 | 0.6 MB |
| `uniform_k6_zero_certificate.jsonl.xz` | 1 | 111,245 | degree 91 | 45 MB |
| `uniform_k6_half_certificate.jsonl.xz` | $w$ | 111,545 | 114 | 35 MB |

## Checking

```bash
python3 verify_companions.py uniform_k2_certificate.json uniform_k3_certificate.json      # < 1 s
python3 verify_companions_stream.py uniform_k{4,5,6}_{zero,half}_certificate.jsonl.xz    # 49 s
```

`verify_companions.py` expands $\sum_i\mathcal T_iP_i$ exactly in $\mathbb Z[w^{\pm1},u^{\pm1},a_0^{\pm1},\dots,a_{2k}^{\pm1}]$ and compares it with the right-hand side.

`verify_companions_stream.py` reads a `.jsonl.xz` file one entry at a time. Both sides have integer coefficients. In the same pass it computes an exact bound $B$ on the absolute value of every coefficient of both sides, and it checks the identity coefficientwise modulo the primes $p_1=2^{61}-1$ and $p_2=2305843009213693921$, after asserting $p_1p_2>2B$. A difference of integers that is divisible by $p_1p_2$ and smaller than $p_1p_2$ in absolute value is zero, so this proves the identity over $\mathbb Z$. Changing one coefficient makes either checker fail.

**Formats.** A `.json` file has the fields `k`, `u` (`"generic"`, `"1"` or `"w"`), `target_multiplier` (a list of `[[w_exp, u_exp], int]`) and `entries`. Each entry is `[i, alpha, coefficient]`, where `coefficient` is a list of `[[w_exp, u_exp], int]`; it contributes $c(w,u)\prod_ha_h^{\alpha_h}$ to $P_i$. A `.jsonl.xz` file is xz-compressed JSON lines: a header with the same fields except `entries`, followed by one entry per line.

## How the certificates are found (`search/`)

For fixed $k$ and $u\in\{1,w\}$, identity (6.5) is a linear system for the coefficients of the $P_i$ over $\mathbb Q(w)$. One command finds a certificate:

```bash
cd search
gcc -O3 -o ech ech.c && gcc -O3 -o lift lift.c
python3 find_companion.py 4 1 ../uniform_k4_zero_certificate.jsonl.xz         # 2 s
python3 find_companion.py 5 w ../uniform_k5_half_certificate.jsonl.xz         # 73 s
python3 find_companion.py 6 1 ../uniform_k6_zero_certificate.jsonl.xz --support k6_zero_support.txt.xz --Nt 512
python3 find_companion.py 6 w ../uniform_k6_half_certificate.jsonl.xz --support k6_half_support.txt.xz --Nt 512
```

1. **Support** (`box.py`, `ech.c`). The candidate monomials of $P_i$ are taken from a box with these caps: exponent 0 for $a_i$; at most 1 for $a_{i\pm1}$ and for $a_0$; a slowly growing cap for $a_{2k}$; at most 2 otherwise; and total degree at most $i+4$. The caps were read off the solutions for $k\le5$. The system is solved once modulo $p=2^{61}-1$ at a random $w_0$ by sparse column echelon elimination. The solution uses only independent columns, so on its support (the columns where it is nonzero) the solution is unique.
2. **Lifting** (`lift.c`). The echelon at $w_0$ is built once, and the power series of the solution in $t=w-w_0$ is computed term by term, as in Dixon's $p$-adic lifting. Each term costs one sparse triangular solve.
3. **Multiplier** (`pade.py`). Padé approximation of random combinations of the series gives the common denominator $D(w)$ mod $p$. Three 61-bit primes and rational reconstruction give $D\in\mathbb Z[w]$, which must be the same with two primes as with three.
4. **Numerators** (`lift.c`, `crt.py`). The series times $D(w_0+t)$ must terminate; at least 20 vanishing orders are required. It is shifted back to powers of $w$ and lifted to $\mathbb Z$ by CRT and rational reconstruction over three primes. A common denominator of the coefficients is absorbed into the multiplier.

| $k$ | $u$ | box | support | $\deg D$ | time |
|---|---|---|---|---|---|
| 4 | 1 | 28,360 | 1,668 | 10 | 2 s |
| 4 | $w$ | 28,360 | 1,630 | 14 | 2 s |
| 5 | 1 | 284,603 | 14,511 | 25 | 69 s |
| 5 | $w$ | 284,603 | 14,504 | 42 | 73 s |
| 6 | 1 | (given) | 111,245 | 91 | 19 min |
| 6 | $w$ | (given) | 111,545 | 114 | 20 min |

For $k=6$ the box with total degree at most $i+5$ has 3.2 million columns, which is too large for one elimination in 7 GB of memory. The two supports are stored in `search/k6_{zero,half}_support.txt.xz`. The $u=1$ support comes from a search in a smaller box. The $u=w$ support comes from solving on the 578,461 monomials at distance at most one from the $u=1$ support, and keeping the support of the solution. The series needs 512 terms because the numerators have degree up to 210.

The $k=3$ certificate holds for generic $u$. It was found with two-variable interpolation in $(w,u)$ instead of lifting; that code is in `search/generic_u/` (`search.py` for the modular solves, `recon.py` for interpolation and reconstruction, and `export_json.py`).

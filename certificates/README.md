# Certificates

Every computer-assisted step in the paper is a **certificate**: a file of explicit algebraic data whose correctness is a finite polynomial identity. The checkers below only multiply and expand polynomials, in exact integer or rational arithmetic. They use no computer algebra system and no floating point, and they do not depend on how the certificates were found. Appendix B of the paper describes all of this in detail.

```bash
./verify_all.sh        # checks everything (about two minutes)
```

Requirements: Python ≥ 3.10 with `python-flint` and `numpy` (`pip install python-flint numpy`). The searches also need a C compiler and FLINT 3 (`apt install libflint-dev`).

## What is certified

| Paper | Certificate | Checker | Time |
|---|---|---|---|
| Obstruction polynomials (Section 2.1), all ranks | `rank{r}/obstructions.json` | `build_obstructions.py` (recomputes them) | 1 min; 8 min for rank 9 |
| Lemmas A.1–A.3 (ranks 3, 4, 5) | `rank{3,4,5}/certificate.json` | `verify_low.py` | < 1 s |
| Hypothesis of Lemma 2.3 (ranks 2, 6, 7, 9) | `rank{2,6,7,9}/gb_trace_top.txt.xz` | `verify_trace.py` | 8 s |
| Upper bounds in Theorems 3.1, 3.5, 3.6, 3.8 | `rank{2,6,7,9}/gb_trace.txt.xz` | `verify_trace.py` | 52 s |
| The zeros and the scalars C, all ranks | `rank{r}/zeros.json` | `verify_zeros.py` | < 1 s |
| Printed identity (6.2); Lemma 6.4 for k = 3 | `companions/uniform_k{2,3}_certificate.json` | `companions/verify_companions.py` | < 1 s |
| Lemma 6.4 for k = 4, 5, 6 | `companions/uniform_k{4,5,6}_{zero,half}_certificate.jsonl.xz` | `companions/verify_companions_stream.py` | 49 s |

## Ranks 2–9: the eliminations

Each folder `rank{r}` contains:

- `obstructions.json`: the obstruction polynomials, i.e. the primitive integer forms of the rational components of $c_1-\gamma_0$, $\kappa_2$, $\kappa_3$ (and $\kappa_4$ in rank 4). It also has the coordinates used (`variables`, with `coordinates_from_b` giving them as linear forms in $b_1,\dots,b_r$) and the first-order scalar `C0`. Polynomials are lists of `[exponent vector, coefficient]`, where a coefficient is an integer or a string `"num/den"`.
- `zeros.json`: the rational zeros, each with its shift vector `B`, the same point in the file's coordinates, and `C`. These are the rows of the tables in Section 3.
- ranks 3, 4, 5: `certificate.json`, multipliers $A_{ji}$ with $G_j=\sum_iA_{ji}E_i$ (Appendix A).
- ranks 2, 6, 7, 9: `gb_trace_top.txt.xz` and `gb_trace.txt.xz`, the traced certificates over $\mathbb F_p$ for the top parts and for the obstructions (Definition 2.6).

### How the traced certificates are checked (`verify_trace.py`)

A trace is a list of steps $g_k=c\,(X^\alpha g_a-X^\beta g_b-\sum_l q_lg_l)$ with $a,b,l<k$, starting from the input polynomials reduced mod $p$ and made monic. The checker recomputes every $g_k$, so every $g_k$ lies in the ideal. It then recomputes the leading monomials of the final polynomials in degree reverse lexicographic order and counts the monomials divisible by none of them. By Lemma 2.5 that count bounds the dimension of the quotient ring.

| Rank | p | top parts: steps → standard monomials | obstructions: steps → standard monomials |
|---|---|---|---|
| 2 | 1000003 | 1 → 5 | 1 → 5 |
| 6 | 1000003 | 66 → 103 | 160 → 9 |
| 7 | 1000003 | 356 → 1053 | 1397 → 12 |
| 9 | 1000033 | 722 → 1432 | 2139 → 15 |

A finite count for the top parts is the hypothesis of Lemma 2.3, and the second count is then an upper bound for the number of rational solutions. `verify_zeros.py` exhibits that many distinct rational zeros, so Lemma 2.4 shows that there are no others. As an independent cross-check, `verify_zeros.py --hilbert` recomputes the Hilbert functions of the top parts from Macaulay matrices; their sums are the counts 5, 103, 1053 and 1432. This takes 8 minutes for rank 9 and is not needed for the proof.

### How the certificates were found

```bash
python3 build_obstructions.py 2 3 4 5 6 7     # exact cusp polynomials over Q(t); add 9 for rank 9 (8 min)
python3 find_certificates_low.py 3 4 5        # ranks 3-5: exact linear algebra at fixed degree (26 s)
gcc -O2 -o trace_gb trace_gb.c -lflint        # traced Buchberger algorithm (FLINT nmod_mpoly)
python3 gb_search.py 2 6 7 9 --top            # top parts:   < 1 s, < 1 s, 1.4 s, 48 s
python3 gb_search.py 2 6 7 9                  # obstructions: < 1 s, < 1 s, 22 s, 3.6 min
```

`trace_gb.c` is Buchberger's algorithm with the Gebauer–Möller criteria and the normal selection strategy. It reduces each S-polynomial by the whole current basis with FLINT's `nmod_mpoly_divrem_ideal`, which returns all quotients at once, and writes the pair, the quotients and the normalizing constant of every new basis element. For comparison, Singular's `lift` (a Gröbner basis together with its cofactors) did not finish in 17 minutes and 3.2 GB in rank 7. The trace keeps each new element as a combination of earlier ones instead of expanding it in the inputs.

`lib/` contains the shared code: `exactcusp.py` (the procedure of Section 2.1 over $\mathbb Q(t)$), `polyio.py` (file format), `groebner_q.py` and `macaulay.py` (used by the rank 3–5 programs).

## Companion certificates (`companions/`)

See [`companions/README.md`](companions/README.md).

# Certificates and data for ranks 3, 4, 5, 7, 9 and the companion identities

This folder contains the data on which Appendix A, Theorems 3.2–3.4, 3.6 and 3.8, and the certified boundary reductions of Section 6 rely (Appendix B lists these computations). Each item has a program that produces it and a separate verifier. The verifiers use exact arithmetic only (python-flint): no floating point, and no computer algebra system except where stated.

## Requirements

- Python ≥ 3.10 with `python-flint` (`pip install python-flint`).
- Finding certificates and rerunning the finite-field computations also needs Singular and msolve. Verification does not need them.

## Ranks 3, 4, 5 (Lemmas A.1–A.3)

| File | Contents |
|---|---|
| `rank3/obstructions.json` | $E_0,\dots,E_4$ in the coordinates $(u,v,z)$ of Section 3.2, with the normalization of Appendix A.1, and $C_0$ |
| `rank3/certificate.json` | $A_0,\dots,A_4$ with $\sum A_iE_i=u$, each product of degree ≤ 6 |
| `rank4/obstructions.json` | $E^{(4)}_0,\dots,E^{(4)}_6$ (degrees 2,3,3,4,4,5,5), $C_4$ and $R_4$ |
| `rank4/certificate.json` | $A_{ji}$ with $G_j=\sum_iA_{ji}E^{(4)}_i$ for $j=1,\dots,10$, each product of degree ≤ 9 |
| `rank5/obstructions.json` | $E^{(5)}_0,\dots,E^{(5)}_7$ in $(u,v,x,y,z)$ (degrees 2,2,3,3,3,4,4,4), and $C_0$ |
| `rank5/certificate.json` | multipliers for the six generators $u,v,x^2-x,xy-x,y^2-y,4z^3-z$, each product of degree ≤ 7 |

Polynomials are lists of `[exponent vector, coefficient]`, where a coefficient is an integer or a string `"num/den"`. The variable order is given in each file.

```bash
python3 build_obstructions.py 3 4 5      # rebuild obstructions (uses ../elimination/exactcusp.py; under a minute)
python3 find_certificates_low.py 3 4 5   # rebuild certificates (exact linear algebra at the stated degree bounds)
python3 verify_low.py                    # verify (under a second)
```

`verify_low.py` checks the following:

- every certificate identity, by exact expansion, together with its degree bound;
- the substitutions $E_0|_{u=0}$ and $E_1|_{u=0}$ in rank 3;
- that every $E_i$ reduces to zero modulo the displayed generators, which is the reverse containment;
- the Gröbner-basis property, by all 45 S-polynomials in rank 4 and all 15 in rank 5;
- the standard monomials, giving quotient dimensions 8 and 9;
- that the listed rational zeros satisfy every obstruction;
- every value of $C$ in the tables of Theorems 3.2–3.4, and the formula for $C$ in Theorem 3.4.

The polynomials $E_0,E_1,E_2$, $C_4$ and $R_4$ agree term by term with those printed in Appendix A.

## Ranks 2 and 6 (Theorems 3.1 and 3.5): cofactor certificates

| File | Contents |
|---|---|
| `rank{2,6}/obstructions.json` | the 5 (rank 2) and 11 (rank 6) primitive integer obstruction polynomials in $b_1,\dots,b_r$, and $C_0$ (from `../elimination/classify.py`, `obstructions(r, 3)`) |
| `rank{2,6}/zeros.json` | the 5 and 9 rational zeros with their values $C=C_0(B)$, as in the tables of Theorems 3.1 and 3.5 |
| `rank{2,6}/modp_certificate.json` | over $\mathbb F_p$, $p=1000003$: a Gröbner basis $g_1,\dots,g_t$ of $\bar I$ (3 and 21 elements) with cofactors, $g_j=\sum_iT_{ji}\bar f_i$ |

```bash
python3 verify_modp.py 2 6               # about 5 s; needs no Groebner-basis software
python3 make_modp_certificates.py 2 6    # rebuild the certificates (Singular liftstd, about 1 s)
```

`verify_modp.py` checks the following:

1. every identity $g_j=\sum_iT_{ji}\bar f_i$, by expanding the right-hand side in $\mathbb F_p[b]$;
2. the leading monomials of the $g_j$ in the degree reverse lexicographic order leave exactly $d=5$ and $d=9$ standard monomials. Since every $g_j$ lies in $\bar I$, this gives $\dim\mathbb F_p[b]/\bar I\le d$; no Gröbner-basis property needs to be checked;
3. the Hilbert function of the ideal of top homogeneous parts mod $p$, from ranks of Macaulay matrices: $1,2,2,0$ in rank 2 and $1,6,18,34,38,6,0$ (total 103) in rank 6, so that quotient is finite;
4. the $d$ listed points are distinct exact zeros of every obstruction, and $C_0$ takes the listed values there.

By Lemma 2.3, (1)–(3) give $\dim_{\mathbb Q}\mathbb Q[b]/I\le d$, and (4) then shows that the listed points are all the zeros. Changing one cofactor coefficient makes the check fail. These certificates replace the earlier reliance on `../elimination/gbmodp.py`.

## Ranks 7 and 9 (Theorems 3.6 and 3.8)

| File | Contents |
|---|---|
| `rank{7,9}/obstructions.json` | the 8 (rank 7) and 14 (rank 9) primitive integer obstruction polynomials in the coordinates $(u,x,z)$, and $C_0$ |
| `rank{7,9}/singular_input.sing`, `singular_output.txt` | Singular over $\mathbb F_p$: std of $\bar I$, quotient dimension, comparison with $\bar J$, Hilbert series of the top-part ideal |
| `rank{7,9}/msolve_input.ms`, `msolve_output.txt` | msolve (F4) over $\mathbb F_p$: reduced Gröbner basis of $\bar I$ |

Here $p=1000003$ in rank 7 and $p=1000033$ in rank 9.

**Rank-9 obstructions are exact.** The paper derives the rank-9 obstructions modulo $p$ at the five roots of $f$. Here they were computed exactly over $K=\mathbb Q(t)$, which takes about 8 minutes, so the rank-9 data are exact rational polynomials. Their reductions mod $p$ have the degrees stated in the paper: 2 (×4), 3 (×5) and 4 (×5).

```bash
python3 build_obstructions.py 7 9   # about 1 + 8 minutes
python3 oddrank_cas.py 7            # Singular + msolve (needs both programs)
python3 oddrank_cas.py 9
python3 verify_oddrank.py 7         # about 30 s
python3 verify_oddrank.py 9         # about 7 min; add --rerun to run Singular and msolve again
```

`verify_oddrank.py` checks the following:

1. $J=(u_i,\ x_i^2-x_i,\ x_ix_j-x_i,\ 4z^3-z)$ is a lex Gröbner basis with $3(m+1)$ standard monomials.
2. Every obstruction reduces to zero modulo $J$ **over $\mathbb Q$**, so $I\subseteq J$.
3. The reduced Gröbner basis of $\bar I$ in the recorded msolve output is exactly $\bar J$, and the input file is exactly the stored obstructions mod $p$. Singular's output agrees and gives quotient dimension 12 or 15.
4. The Hilbert function of the ideal of top homogeneous parts mod $p$, computed independently from ranks of Macaulay matrices, is:
   - $1,7,26,67,131,202,247,231,141,0$ in rank 7;
   - $1,9,41,124,271,431,449,106,0$ in rank 9.

   These are exactly the Hilbert series in the paper, so every monomial of degree 9 (rank 7) or 8 (rank 9) lies in the ideal. The leading forms do not vanish mod $p$.
5. The $3(m+1)$ rational zeros satisfy every obstruction, their evaluation matrix on the standard monomials is invertible, and $C_0$ at these points equals the formula in the paper.

Step 2 is exact over $\mathbb Q$, so Lemma 2.3 and step 5 give $I=J$ over $\mathbb Q$.

## Traced Gröbner-basis certificates, ranks 2, 6, 7 and 9

Step 3 above trusts the msolve and Singular outputs. These certificates remove that trust. Each one is a complete record of a Buchberger run over $\mathbb F_p$, and it can be replayed with nothing but polynomial multiplication.

| File | Contents |
|---|---|
| `trace_gb.c` | traced Buchberger search in C (FLINT `nmod_mpoly`, degrevlex, Gebauer–Möller criteria, normal selection, full reduction by `nmod_mpoly_divrem_ideal`) |
| `gb_search.py` | driver: writes the obstructions mod $p$, runs `trace_gb`, compresses the trace |
| `rank{2,6,7,9}/gb_trace.txt.xz` | the traces: 0.1 kB, 43 kB, 1.7 MB and 5.5 MB |
| `verify_trace.py` | independent replay with python-flint |

A trace step reads $B_k=c\,(m_aB_a-m_bB_b-\sum_l q_lB_l)$. Here $B_0,\dots,B_{s-1}$ are the obstructions reduced mod $p$ and made monic, and $a,b,l<k$. The replay shows that every $B_k$ lies in $\bar I$. The leading monomials of the final elements are then recomputed in Python in degrevlex, and the monomials divisible by none of them are counted. That count is an upper bound for $\dim\mathbb F_p[X]/\bar I$. No property of the search program is used.

```bash
gcc -O2 -o trace_gb trace_gb.c -lflint   # needs libflint-dev (FLINT 3)
python3 gb_search.py 2 6 7 9             # search: < 1 s, < 1 s, 22 s, 3.6 min
python3 verify_trace.py                  # replay: < 1 s, < 1 s, 7 s, 44 s
```

| Rank | $p$ | obstructions | steps replayed | final basis | standard monomials |
|---|---|---|---|---|---|
| 2 | 1000003 | 5 | 1 | 4 | 5 |
| 6 | 1000003 | 11 | 160 | 23 | 9 |
| 7 | 1000003 | 8 | 1397 | 10 | 12 |
| 9 | 1000033 | 14 | 2139 | 15 | 15 |

Lemma 2.3 needs two more inputs: the finiteness of the top-part quotient (Hilbert functions, step 4 above and `verify_modp.py`) and the rational zeros (step 5 and `verify_modp.py`). With these, each upper bound equals the number of rational zeros. For comparison, Singular's `lift` on rank 7 was stopped after 17 minutes at 3.2 GB.

## Companion certificates, k = 3, …, 6 (Section 6.2)

These are in `companions/`; see `companions/README.md` for details. All are present and verified exactly:

- **k = 3** (u generic), **k = 4, 5** (each at u = 1 and u = w): `companions/verify_companions.py`.
- **k = 6** (u = 1 and u = w, 45 MB and 35 MB compressed): `companions/verify_companions_stream.py`, a streaming exact verifier.

Every file carries an explicit nonzero multiplier $D_{k,v}(w)$, and Lemma 6.4 is stated for k = 3 with v ∈ ℚ and for k = 4, 5, 6 with v ∈ {0, ½}, which is what the theorems use.

## Other files

`polyio.py` (JSON I/O), `groebner_q.py` (lex normal forms and S-polynomials over $\mathbb Q$), `macaulay.py` (degree-bounded certificates by linear algebra) and `singular.py` (a minimal Singular driver).

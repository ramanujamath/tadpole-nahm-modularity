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

## Companion certificates, k = 3, …, 6 (Section 6.2)

These are in `companions/`; see `companions/README.md` for details.

- **k = 3** (u generic), **k = 4** and **k = 5** (each at u = 1 and u = w): present, and verified exactly by `companions/verify_companions.py`.
- **k = 6:** not yet produced exactly. A solution was found modulo p at u = 1 and its multiplier was determined exactly, but the certificate would be several hundred MB.

The files carry nonzero multipliers $D_{k,v}(w)$, where the paper says $D=1$ for k = 3, 4, 5, and k = 4 is certified at v ∈ {0, ½} only. Neither affects any theorem; `companions/README.md` suggests the wording for Lemma 6.4.

## Other files

`polyio.py` (JSON I/O), `groebner_q.py` (lex normal forms and S-polynomials over $\mathbb Q$), `macaulay.py` (degree-bounded certificates by linear algebra) and `singular.py` (a minimal Singular driver).

# tadpole-nahm-modularity

Paper, certificates and programs for **Modular shifts of tadpole Nahm sums: classifications, companion identities, and boundary calculus**.

For the tadpole matrix $T_r$, the paper studies the rational shifts $(B,C)$ for which the Nahm sum $F_{r,B,C}$ is a modular function. It proves:
- complete classifications in ranks 2, 3, 4, 5, 7 and 9, and at most nine shifts in rank 6;
- companion Wronskian identities in odd rank for the indices $k\le6$ and $k=m$, and in one even-rank sector for $k\le6$;
- a boundary calculus for the Hall–Littlewood side, valid for all indices.

It also states conjectures for all odd and even ranks.

## Layout

| Folder | Contents |
|---|---|
| `paper/` | LaTeX sources (`main.tex` and one file per section), the compiled PDF and the cover letter |
| `certificates/` | Every certificate used in a proof, the programs that check them (`verify_all.sh`), and the programs that found them. See [`certificates/README.md`](certificates/README.md) |
| `evidence/` | Exact $q$-series and cusp-condition tests that support the conjectures of Section 7. They are not used in any proof |

## Checking the proofs

```bash
pip install python-flint numpy
cd certificates && ./verify_all.sh      # about two minutes
```

The computer-assisted steps fall into three kinds of certificate:

- **Ideal-membership certificates over $\mathbb Q$** for ranks 3, 4, 5 (Appendix A).
- **Traced Gröbner-basis certificates over $\mathbb F_p$** for ranks 2, 6, 7, 9 (Section 2.4). Each is a list of polynomials, each an explicit combination of earlier ones; replaying the list and counting standard monomials bounds the number of rational solutions.
- **Telescoping certificates** for the companion identities with $3\le k\le6$ (Section 6).

The checkers only multiply and expand polynomials in exact arithmetic. Appendix B of the paper lists every certificate with its checker and running time, and describes the searches that produce the certificates. The slowest search takes under half an hour.

## Evidence (not used in proofs)

| Folder | What it tests |
|---|---|
| `evidence/qseries/` | Identity (4.3) as exact $q$-series outside the proved range (`exact12.py`); the even-rank Wronskian identities of Conjecture 7.2 (`evenexact.py`, with `prodexp.py`) and the relation for $B^{(iv)}$ (`ivrel.py`) |
| `evidence/cusp_conditions/` | The cusp conditions of Section 2.1 for the conjectured pairs in ranks 8, 10 (`even.py`), 11 and 13 (`r11.py`), and for unordered Boolean patterns (`r11b.py`); `cusp.py` also compares the cusp expansion with the Nahm sums numerically |

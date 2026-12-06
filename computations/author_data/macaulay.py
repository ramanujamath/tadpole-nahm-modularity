"""Degree-bounded ideal-membership certificates by exact linear algebra (Macaulay matrices).

Given polynomials E_i and a target g in Q[x_1..x_n], find A_i with sum A_i E_i = g and
deg(A_i E_i) <= D.  Pivot columns are found mod a prime, then the square subsystem is
solved exactly over Q with python-flint; the result is checked exactly by the caller.
"""
import itertools
import flint

def monomials_upto(n, D):
    out = []
    for d in range(D + 1):
        for c in itertools.combinations_with_replacement(range(n), d):
            e = [0] * n
            for i in c:
                e[i] += 1
            out.append(tuple(e))
    return out

def certificate(E, g, D, ctx, p=2**31 - 1):
    n = ctx.nvars()
    rows = monomials_upto(n, D)
    ridx = {m: i for i, m in enumerate(rows)}
    cols = []
    Ed = [e.to_dict() for e in E]
    for i, e in enumerate(E):
        de = int(e.total_degree())
        for m in monomials_upto(n, D - de):
            cols.append((i, m))
    nr, nc = len(rows), len(cols)
    # mod p matrix to choose pivot columns
    Mp = flint.nmod_mat(nr, nc + 1, p)
    entries = {}
    for j, (i, m) in enumerate(cols):
        for k, c in Ed[i].items():
            r = ridx[tuple(a + b for a, b in zip(k, m))]
            entries[(r, j)] = c
            Mp[r, j] = int(c.p) * pow(int(c.q), -1, p) % p
    gd = g.to_dict()
    for k, c in gd.items():
        Mp[ridx[tuple(k)], nc] = int(c.p) * pow(int(c.q), -1, p) % p
    R, rank = Mp.rref()
    piv = []
    r = 0
    for j in range(nc + 1):
        if r < rank and R[r, j] != 0:
            piv.append(j); r += 1
    if nc in piv:
        return None  # inconsistent mod p (not in the ideal at this degree)
    # exact solve on pivot columns: choose rank independent rows too
    Rt = flint.nmod_mat(len(piv), nr, p)
    for a, j in enumerate(piv):
        for (rr, jj), c in entries.items():
            pass
    sub = {}
    for (rr, jj), c in entries.items():
        sub.setdefault(jj, {})[rr] = c
    # pick independent rows of the column-submatrix mod p
    T = flint.nmod_mat(len(piv), nr, p)
    for a, j in enumerate(piv):
        for rr, c in sub.get(j, {}).items():
            T[a, rr] = int(c.p) * pow(int(c.q), -1, p) % p
    RT, rk = T.rref()
    rsel = []; r = 0
    for j in range(nr):
        if r < rk and RT[r, j] != 0:
            rsel.append(j); r += 1
    A = flint.fmpq_mat(len(rsel), len(piv))
    b = flint.fmpq_mat(len(rsel), 1)
    for a, j in enumerate(piv):
        for rr, c in sub.get(j, {}).items():
            if rr in rsel:
                pass
    rpos = {rr: a for a, rr in enumerate(rsel)}
    for a, j in enumerate(piv):
        for rr, c in sub.get(j, {}).items():
            if rr in rpos:
                A[rpos[rr], a] = c
    for k, c in gd.items():
        rr = ridx[tuple(k)]
        if rr in rpos:
            b[rpos[rr], 0] = c
    x = A.solve(b)
    mult = [dict() for _ in E]
    for a, j in enumerate(piv):
        if x[a, 0] != 0:
            i, m = cols[j]
            mult[i][m] = x[a, 0]
    return [ctx.from_dict(d) for d in mult]

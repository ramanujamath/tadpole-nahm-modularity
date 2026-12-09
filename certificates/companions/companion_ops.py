"""Exact Laurent-polynomial arithmetic for the companion certificates (Section 6, identity (6.5)).

Elements of Z[w^{+-1}, u^{+-1}, a_0^{+-1}, ..., a_{2k}^{+-1}] are dicts mapping
(alpha_0, ..., alpha_{2k}, w_exp, u_exp) -> int.  q = w^2.

  T_i P = a_{i-1} a_{i+1} (1 - a_i) P - u^{2(-1)^{i+1}} a_i^2 sigma_i P     (1 <= i < 2k)
  T_2k P = a_{2k-1} (1 - a_{2k}) P - (w u)^{-1} a_{2k} sigma_{2k} P
where sigma_i replaces a_i by q a_i.  The target of (6.5) is
  w^{k^2} u^k a_{2k} prod_{h<k} a_{2h+1}^2 - M_k R_k(a_{2k}; w/u),
  R_k(e; c) = sum_j A_{k,j}(q) (-c; q)_j e^j,  A_{k,j}(q) = (-1)^j q^{binom(k-j,2)} [k+j choose 2j]_q.
"""

def add_to(acc, key, c):
    if c:
        v = acc.get(key, 0) + c
        if v:
            acc[key] = v
        else:
            acc.pop(key, None)

def mul(P, Q):
    out = {}
    for k1, c1 in P.items():
        for k2, c2 in Q.items():
            add_to(out, tuple(a + b for a, b in zip(k1, k2)), c1 * c2)
    return out

def T(i, k, P):
    """apply T_i to P (dict); returns dict"""
    n = 2 * k + 1
    out = {}
    for key, c in P.items():
        al = list(key[:n]); we, ue = key[n], key[n + 1]
        if i < 2 * k:
            m1 = al[:]; m1[i - 1] += 1; m1[i + 1] += 1
            add_to(out, tuple(m1) + (we, ue), c)
            m2 = m1[:]; m2[i] += 1
            add_to(out, tuple(m2) + (we, ue), -c)
            m3 = al[:]; m3[i] += 2
            s = 2 if i % 2 == 1 else -2
            add_to(out, tuple(m3) + (we + 2 * al[i], ue + s), -c)
        else:
            m1 = al[:]; m1[2 * k - 1] += 1
            add_to(out, tuple(m1) + (we, ue), c)
            m2 = m1[:]; m2[2 * k] += 1
            add_to(out, tuple(m2) + (we, ue), -c)
            m3 = al[:]; m3[2 * k] += 1
            add_to(out, tuple(m3) + (we - 1 + 2 * al[2 * k], ue - 1), -c)
    return out

def qbinom(n, r):
    """Gaussian binomial [n choose r]_q as a list of integer coefficients in q"""
    def pm(a, b):
        c = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i + j] += x * y
        return c
    num = [1]; den = [1]
    for i in range(r):
        num = pm(num, [1] + [0] * (n - i - 1) + [-1])
        den = pm(den, [1] + [0] * i + [-1])
    quo = [0] * (len(num) - len(den) + 1)
    for i in range(len(quo) - 1, -1, -1):
        quo[i] = num[i + len(den) - 1] // den[-1]
        for j, d in enumerate(den):
            num[i + j] -= quo[i] * d
    assert not any(num)
    return quo

def target(k, n_extra=2):
    """the bracket in (6.5) as a dict (u generic)"""
    n = 2 * k + 1
    out = {}
    m = [0] * n; m[2 * k] = 1
    for h in range(k):
        m[2 * h + 1] += 2
    add_to(out, tuple(m) + (k * k, k), 1)
    for j in range(k + 1):
        # A_{k,j}(q) (-w/u; q)_j  as a polynomial in w, u^{-1}
        coeff = {}
        for t, c in enumerate(qbinom(k + j, 2 * j)):
            add_to(coeff, (2 * t + (k - j) * (k - j - 1), 0), (-1) ** j * c)
        for s in range(j):  # times (1 + w q^s / u)
            coeff = {kk: v for kk, v in coeff.items()}
            new = dict(coeff)
            for (we, ue), v in coeff.items():
                add_to(new, (we + 1 + 2 * s, ue - 1), v)
            coeff = new
        mm = [1] * n; mm[2 * k] += j
        for (we, ue), v in coeff.items():
            add_to(out, tuple(mm) + (we, ue), -v)
    return out

def specialize_u(P, k, uexp):
    """substitute u = w^uexp (uexp = 0 for u = 1, 1 for u = w)"""
    n = 2 * k + 1
    out = {}
    for key, c in P.items():
        add_to(out, key[:n] + (key[n] + uexp * key[n + 1], 0), c)
    return out

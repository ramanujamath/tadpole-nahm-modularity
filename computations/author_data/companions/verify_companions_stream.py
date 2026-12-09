#!/usr/bin/env python3
"""Streaming exact verifier for the large companion certificates (k = 6), identity (6.4).

    python3 verify_companions_stream.py uniform_k6_zero_certificate.jsonl.xz [...]

The certificate file is xz-compressed JSON lines: a header with k, u ("1" or "w") and
target_multiplier D(w), then one line [i, alpha, [[[w_exp, u_exp], c], ...]] per entry,
contributing c(w,u) prod_h a_h^alpha_h to P_i.  With q = w^2 and u specialised, the script checks

    sum_i T_i P_i  =  D(w) * (bracket of (6.4))      in Z[w^{+-1}, a_0, ..., a_{2k}],

where T_i are the operators of companion_ops.py.

Method (exact).  Both sides have integer coefficients.  While streaming, the script computes an
exact upper bound B for the absolute value of every coefficient of the left-hand side (the sum of
the absolute values of all contributions) and of the right-hand side.  It then checks the identity
coefficientwise modulo two primes p1, p2 with p1*p2 > 2B.  A difference of integer coefficients
that is divisible by p1*p2 and smaller than p1*p2 in absolute value is zero, so this proves the
identity over Z.  It also checks D != 0.  Memory: one residue array per prime (one pass each).
"""
import sys, os, json, lzma
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from companion_ops import target, specialize_u  # noqa: E402

PRIMES = [(1 << 61) - 1, 2305843009213693921]   # both prime, < 2^61


def header(path):
    with lzma.open(path, 'rt') as f:
        return json.loads(f.readline())


def entries(path):
    with lzma.open(path, 'rt') as f:
        f.readline()
        for line in f:
            yield json.loads(line)


def contributions(k, uexp, i, alpha):
    """(output monomial, extra w-exponent, sign) for T_i applied to prod a^alpha, u = w^uexp."""
    n = 2 * k + 1
    al = list(alpha)
    if i < 2 * k:
        m1 = al[:]; m1[i - 1] += 1; m1[i + 1] += 1
        m2 = m1[:]; m2[i] += 1
        m3 = al[:]; m3[i] += 2
        s = 2 if i % 2 == 1 else -2
        return [(tuple(m1), 0, 1), (tuple(m2), 0, -1), (tuple(m3), 2 * al[i] + s * uexp, -1)]
    m1 = al[:]; m1[2 * k - 1] += 1
    m2 = m1[:]; m2[2 * k] += 1
    m3 = al[:]; m3[2 * k] += 1
    assert len(al) == n
    return [(tuple(m1), 0, 1), (tuple(m2), 0, -1), (tuple(m3), -1 + 2 * al[2 * k] - uexp, -1)]


def rhs(k, uexp, D):
    """D(w) times the bracket of (6.4), as {monomial: {w_exp: int}}."""
    n = 2 * k + 1
    tg = specialize_u(target(k), k, uexp)
    out = {}
    for key, c in tg.items():
        al, we = key[:n], key[n]
        for (dw, du), dc in D:
            e = we + dw + uexp * du
            row = out.setdefault(al, {})
            row[e] = row.get(e, 0) + c * dc
    return {m: {e: c for e, c in r.items() if c} for m, r in out.items()}


def verify(path):
    h = header(path)
    k = h['k']; uexp = {'1': 0, 'w': 1}[h['u']]
    D = h['target_multiplier']
    assert any(c for _, c in D), 'D is zero'
    R = rhs(k, uexp, D)
    # pass 0: index the output monomials and the range of w-exponents; exact bound
    rows, lo, hi, bound, nent, ncoef = {}, 0, 0, 0, 0, 0
    for i, alpha, coeffs in entries(path):
        es = [e + uexp * ue for (e, ue), _ in coeffs]
        absum = sum(abs(c) for _, c in coeffs)
        for m, sh, _ in contributions(k, uexp, i, alpha):
            rows.setdefault(m, len(rows))
            if es:
                lo = min(lo, min(es) + sh); hi = max(hi, max(es) + sh)
        bound += 3 * absum; nent += 1; ncoef += len(coeffs)
    for m, r in R.items():
        rows.setdefault(m, len(rows))
        lo = min(lo, min(r)); hi = max(hi, max(r))
    rb = max((abs(c) for r in R.values() for c in r.values()), default=0)
    B = bound + rb
    assert PRIMES[0] * PRIMES[1] > 2 * B, 'primes too small for the coefficient bound'
    L = hi - lo + 1
    print(f'{path}: k={k}, u={h["u"]}, {nent} entries, {ncoef} coefficients, {len(rows)} monomials, '
          f'w-exponents {lo}..{hi}, coefficient bound 2^{B.bit_length()}', flush=True)
    for p in PRIMES:
        acc = np.zeros((len(rows), L), dtype=np.int64)
        for i, alpha, coeffs in entries(path):
            e = np.fromiter((ee + uexp * ue for (ee, ue), _ in coeffs), dtype=np.int64, count=len(coeffs))
            assert len(set(e.tolist())) == len(coeffs), 'repeated w-exponent in one coefficient'
            v = np.fromiter((c % p for _, c in coeffs), dtype=np.int64, count=len(coeffs))
            for m, sh, sg in contributions(k, uexp, i, alpha):
                r = acc[rows[m]]
                idx = e + sh - lo
                r[idx] = (r[idx] + (v if sg > 0 else p - v)) % p   # exponents within one entry are distinct
        for m, rr in R.items():
            r = acc[rows[m]]
            for e, c in rr.items():
                r[e - lo] = (r[e - lo] - c) % p
        bad = int(np.count_nonzero(acc))
        print(f'  mod p = {p}: nonzero coefficients of LHS - RHS: {bad}', flush=True)
        if bad:
            return False
    print('  identity (6.4) holds exactly (p1*p2 > 2*bound), and D != 0')
    return True


if __name__ == '__main__':
    ok = all(verify(p) for p in sys.argv[1:])
    print('ALL VERIFIED' if ok else 'FAILED')
    sys.exit(0 if ok else 1)

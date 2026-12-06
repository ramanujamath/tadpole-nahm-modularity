"""Verify the companion certificates of Section 6 (identity (6.4)) by exact expansion
in the Laurent polynomial ring over Z.  No floating point, no computer algebra system.

Each file uniform_k{k}[_{zero,half}]_certificate.json contains
  k, u               "generic", or "1" (v = 0) or "w" (v = 1/2)
  target_multiplier  D_{k,v}: list of [[w_exp, u_exp], int]  (a nonzero polynomial; for u generic
                     it involves only w, and is nonzero for 0 < |w| < 1)
  entries            [i, alpha, coefficient], coefficient = list of [[w_exp, u_exp], int];
                     the entry contributes coefficient * prod_h a_h^alpha_h to P_i
and the verifier checks   sum_i T_i P_i = D_{k,v} * (w^{k^2} u^k a_{2k} prod a_{2h+1}^2 - M_k R_k(a_{2k}))
with u generic or specialized.
Usage: python3 verify_companions.py [files...]
"""
import json, sys, os, glob, time
from companion_ops import T, target, add_to, mul, specialize_u

HERE = os.path.dirname(os.path.abspath(__file__))

def verify(path):
    t = time.time()
    d = json.load(open(path))
    k = d['k']; n = 2 * k + 1
    P = {}
    for i, alpha, coeff in d['entries']:
        assert 1 <= i <= 2 * k and len(alpha) == n
        for (we, ue), c in coeff:
            add_to(P.setdefault(i, {}), tuple(alpha) + (we, ue), c)
    lhs = {}
    for i, Pi in P.items():
        for key, c in T(i, k, Pi).items():
            add_to(lhs, key, c)
    D = {}
    for (we, ue), c in d['target_multiplier']:
        add_to(D, (0,) * n + (we, ue), c)
    assert D, 'target multiplier must be nonzero'
    rhs = mul(D, target(k))
    if d['u'] == 'generic':
        assert all(key[n + 1] == 0 for key in D), 'multiplier must not depend on u'
    else:
        uexp = {'1': 0, 'w': 1}[d['u']]
        lhs = specialize_u(lhs, k, uexp); rhs = specialize_u(rhs, k, uexp)
    ok = lhs == rhs
    print(f"{os.path.basename(path)}: k={k}, u={d['u']}, {sum(len(c) for _,_,c in d['entries'])} coefficient terms, "
          f"identity {'holds' if ok else 'FAILS'} ({time.time()-t:.1f}s)")
    return ok

if __name__ == '__main__':
    files = sys.argv[1:] or sorted(glob.glob(os.path.join(HERE, 'uniform_k*_certificate.json')))
    assert all(verify(f) for f in files)

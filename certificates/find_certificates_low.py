"""Find the ideal-membership certificates of Lemmas A.1-A.3 (ranks 3, 4, 5) and write
rank{r}/certificate.json.  Degree bounds are those stated in the paper: total degree of
every product A_i E_i at most 6 (rank 3), 9 (rank 4), 7 (rank 5).
Verification (verify_low.py) re-checks every identity by exact expansion.
"""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
from polyio import ctx_for, from_terms, to_terms, load, dump
from macaulay import certificate

HERE = os.path.dirname(os.path.abspath(__file__))
BOUND = {3: 6, 4: 9, 5: 7}

def targets(r, ctx):
    g = ctx.gens()
    if r == 3:
        u, v, z = g
        return [u]
    if r == 4:
        b1, b2, b3, b4 = g
        return [b1**2-b1-2*b2*b4+b2-b3**2+2*b3+2*b4**2-b4,
                b1*b2+b1+2*b2*b4-b2+b3**2-2*b3-2*b4**2+b4,
                2*b1*b3-2*b1-2*b2*b4-b2-2*b3**2+b3+2*b4**2-b4,
                b4*(b1+b2),
                b2**2-2*b2*b4+2*b2-b3**2+2*b3+2*b4**2-b4,
                2*b2*b3+2*b2*b4-b2+2*b3**2-b3-2*b4**2+b4,
                4*b2*b4**2-b2+4*b3**2-5*b3+2*b4**2-b4,
                b3*(2*b3-1)*(b3-1),
                b4*(2*b3+2*b4-1),
                b4*(2*b4-1)*(2*b4+1)]
    if r == 5:
        u, v, x, y, z = g
        return [u, v, x**2-x, x*y-x, y**2-y, 4*z**3-z]

def find(r):
    d = load(os.path.join(HERE, f'rank{r}', 'obstructions.json'))
    names = d['variables']; ctx = ctx_for(names)
    E = [from_terms(ctx, t) for t in d['polynomials']]
    cert = []
    for g in targets(r, ctx):
        A = certificate(E, g, BOUND[r], ctx)
        assert A is not None, 'no certificate within the degree bound'
        assert sum((a * e for a, e in zip(A, E)), ctx.from_dict({})) == g
        cert.append({'target': to_terms(g), 'multipliers': [to_terms(a) for a in A],
                     'max_product_degree': max(int((a * e).total_degree()) for a, e in zip(A, E) if not a.is_zero())})
    out = {'rank': r, 'variables': names, 'degree_bound': BOUND[r],
           'statement': 'for each entry: target = sum_i multipliers[i] * E_i, with E_i from obstructions.json',
           'certificates': cert}
    dump(out, os.path.join(HERE, f'rank{r}', 'certificate.json'))
    dig = max(len(str(c[1])) for x in cert for m in x['multipliers'] for c in m)
    print(f'rank {r}: {len(cert)} identities, product degrees', [c['max_product_degree'] for c in cert], 'longest coefficient', dig, 'chars')

if __name__ == '__main__':
    for r in [int(a) for a in sys.argv[1:]] or [3, 4, 5]:
        t = time.time(); find(r); print(f'  ({time.time()-t:.0f}s)')

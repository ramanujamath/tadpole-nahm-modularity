"""Build the exact obstruction polynomials of every classified rank (2-7 and 9) from the
cusp procedure of Section 2.1.

Uses lib/exactcusp.py (exact arithmetic over K = Q(t), t = 1 - cos(pi/(r+2))).
Writes rank{r}/obstructions.json with:
  variables      the coordinates used in the paper
  polynomials    E_0, E_1, ... (primitive integer polynomials, in the paper's order)
  C0             the first-order scalar C_0 (rational component of c_1 - gamma_0)
                 in the same coordinates
Usage:  python3 build_obstructions.py [2 3 4 5 6 7 9]   (rank 9 takes about 8 minutes)
"""
import sys, os, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'lib'))
from exactcusp import cusp_polys
from polyio import ctx_for, from_fr_dict, primitive, to_terms, dump
import flint

def lin(*pairs):
    """linear combination of component dicts: pairs (coef, dict)"""
    out = {}
    for c, d in pairs:
        for k, v in d.items():
            out[k] = out.get(k, Fr(0)) + c * v
    return {k: v for k, v in out.items() if v}

def bvars(r):
    return tuple(f'b{i}' for i in range(1, r + 1))

def change(p_b, ctx_new, subs):
    """substitute b_i = subs[i] (polys in ctx_new)"""
    return p_b.compose(*subs, ctx=ctx_new)

def rank3():
    R = cusp_polys(3, 3)
    # basis (1,t), t=(3-sqrt5)/4:  a + b t = (a + 3b/4) - (b/4) sqrt5
    rat = lambda c: lin((Fr(1), c[0]), (Fr(3, 4), c[1]))
    irr = lambda c: lin((Fr(-1, 4), c[1]))
    k1, k2, k3 = R['k1'], R['k2'], R['k3']
    cb = ctx_for(bvars(3))
    P = from_fr_dict(cb, lin((Fr(20), irr(k1))))          # C = C0 + sqrt5/20 * P
    E = [P,
         from_fr_dict(cb, lin((Fr(2400), rat(k2)))),
         from_fr_dict(cb, lin((Fr(600), irr(k2)))),
         from_fr_dict(cb, lin((Fr(2000), rat(k3)))),
         from_fr_dict(cb, lin((Fr(6000), irr(k3))))]
    C0 = from_fr_dict(cb, rat(k1))
    names = ('u', 'v', 'z')
    cn = ctx_for(names)
    u, v, z = cn.gens()
    subs = [u - v + 2 * z, v - 2 * z, z]
    E = [change(e, cn, subs) for e in E]
    return dict(rank=3, variables=names,
                coordinates='u=b1+b2, v=b2+2*b3, z=b3; inverse b1=u-v+2z, b2=v-2z, b3=z',
                normalization='E0=P(B); kappa2=E1/2400+sqrt5*E2/600; kappa3=E3/2000+sqrt5*E4/6000; C=C0+sqrt5/20*P(B)',
                polynomials=E, C0=change(C0, cn, subs))

def rank4():
    R = cusp_polys(4, 4)
    # basis (1,t), t = 1 - sqrt3/2:  a + b t = (a+b) - (b/2) sqrt3
    rat = lambda c: lin((Fr(1), c[0]), (Fr(1), c[1]))
    irr = lambda c: lin((Fr(-1, 2), c[1]))
    cb = ctx_for(bvars(4))
    raw = [irr(R['k1'])]
    for key in ('k2', 'k3', 'k4'):
        raw += [rat(R[key]), irr(R[key])]
    E = [primitive(from_fr_dict(cb, d)) for d in raw]
    C4 = from_fr_dict(cb, rat(R['k1']))
    R4 = from_fr_dict(cb, irr(R['k1']))
    return dict(rank=4, variables=bvars(4), coordinates='b1,b2,b3,b4 (no change)',
                normalization='E0..E6 = primitive(R4, Re k2, Im k2, Re k3, Im k3, Re k4, Im k4); Re/Im in basis 1, sqrt3',
                polynomials=E, C0=C4, R4=R4)

def rank5():
    R = cusp_polys(5, 3)
    cb = ctx_for(bvars(5))
    raw = [R['k1'][1], R['k1'][2]] + R['k2'] + R['k3']
    E = [primitive(from_fr_dict(cb, d)) for d in raw]
    names = ('u', 'v', 'x', 'y', 'z')
    cn = ctx_for(names)
    u, v, x, y, z = cn.gens()
    subs = [u - x + 2 * z, x - 2 * z, v - y + 2 * z, y - 2 * z, z]
    E = [primitive(change(e, cn, subs)) for e in E]
    C0 = change(from_fr_dict(cb, R['k1'][0]), cn, subs)
    return dict(rank=5, variables=names,
                coordinates='u=b1+b2, v=b3+b4, x=b2+2b5, y=b4+2b5, z=b5',
                normalization='primitive(C1, C2, K20, K21, K22, K30, K31, K32), basis 1,t,t^2, t=1-cos(pi/7)',
                polynomials=E, C0=C0)

def odd_rank(r, R=None):
    """ranks 7 and 9: nonconstant components of c1-gamma0, all components of kappa2, kappa3"""
    m = (r - 1) // 2
    R = R or cusp_polys(r, 3)
    cb = ctx_for(bvars(r))
    raw = list(R['k1'][1:]) + list(R['k2']) + list(R['k3'])
    E = [primitive(from_fr_dict(cb, d)) for d in raw]
    names = tuple(f'u{j}' for j in range(1, m + 1)) + tuple(f'x{j}' for j in range(1, m + 1)) + ('z',)
    cn = ctx_for(names)
    g = cn.gens(); U, X, z = g[0:m], g[m:2 * m], g[2 * m]
    subs = []
    for j in range(m):
        subs += [U[j] + 2 * z - X[j], X[j] - 2 * z]
    subs.append(z)
    E = [primitive(change(e, cn, subs)) for e in E]
    C0 = change(from_fr_dict(cb, R['k1'][0]), cn, subs)
    return dict(rank=r, variables=names,
                coordinates=f'z=b{r}, u_j=b_(2j-1)+b_(2j), x_j=b_(2j)+2z (j=1..{m})',
                normalization=f'primitive(nonconstant components of c1-gamma0, all components of kappa2, of kappa3) in the power basis of Q(t), t=1-cos(pi/{r+2})',
                polynomials=E, C0=C0)

def plain_rank(r):
    """ranks 2 and 6: nonconstant components of c1-gamma0, all components of kappa2, kappa3, in b"""
    R = cusp_polys(r, 3)
    cb = ctx_for(bvars(r))
    raw = [d for d in list(R['k1'][1:]) + list(R['k2']) + list(R['k3']) if d]
    E = [primitive(from_fr_dict(cb, d)) for d in raw]
    return dict(rank=r, variables=bvars(r), coordinates='b1,...,br (no change)',
                normalization=f'primitive(nonconstant components of c1-gamma0, all components of kappa2, of kappa3) in the power basis of Q(t), t=1-cos(pi/{r+2})',
                polynomials=E, C0=from_fr_dict(cb, R['k1'][0]))


def coordinates_from_b(r):
    """the coordinates of the file as linear forms in b_1..b_r (list of term lists)"""
    def lin(cs):
        out = []
        for i, c in cs.items():
            e = [0] * r; e[i] = 1; out.append([e, c])
        return out
    if r in (2, 4, 6):
        return [lin({i: 1}) for i in range(r)]
    if r == 3:
        return [lin({0: 1, 1: 1}), lin({1: 1, 2: 2}), lin({2: 1})]
    if r == 5:
        return [lin({0: 1, 1: 1}), lin({2: 1, 3: 1}), lin({1: 1, 4: 2}), lin({3: 1, 4: 2}), lin({4: 1})]
    m = (r - 1) // 2
    return ([lin({2 * j: 1, 2 * j + 1: 1}) for j in range(m)] + [lin({2 * j + 1: 1, r - 1: 2}) for j in range(m)]
            + [lin({r - 1: 1})])


def rank7():
    return odd_rank(7)

def rank9():
    # exact computation over Q(t) takes about 8 minutes; reuse a cached run if present
    import pickle
    cache = os.environ.get('R9_CACHE')
    R = None
    if cache and os.path.exists(cache):
        d = pickle.load(open(cache, 'rb'))
        R = {'k1': d['k1'], 'k2': d['k2'], 'k3': d['k3']}
    return odd_rank(9, R)

def save(d):
    out = dict(d)
    out['variables'] = list(d['variables'])
    out['polynomials'] = [to_terms(p) for p in d['polynomials']]
    out['degrees'] = [int(p.total_degree()) for p in d['polynomials']]
    out['coordinates_from_b'] = coordinates_from_b(d['rank'])
    for key in ('C0', 'R4'):
        if key in d:
            out[key] = to_terms(d[key])
    os.makedirs(os.path.join(HERE, f"rank{d['rank']}"), exist_ok=True)
    dump(out, os.path.join(HERE, f"rank{d['rank']}", 'obstructions.json'))
    print(f"rank {d['rank']}: {len(d['polynomials'])} polynomials, degrees {out['degrees']}")

if __name__ == '__main__':
    ranks = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5, 6, 7]
    for r in ranks:
        t = time.time()
        save({2: lambda: plain_rank(2), 3: rank3, 4: rank4, 5: rank5, 6: lambda: plain_rank(6), 7: rank7, 9: rank9}[r]())
        print(f'  ({time.time()-t:.0f}s)')

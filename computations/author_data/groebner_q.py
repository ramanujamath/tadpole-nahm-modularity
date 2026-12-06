"""Small exact tools over Q (python-flint): lex normal form, S-polynomials, standard monomials."""
import itertools
import flint

def lt(p):
    """leading (monomial, coeff) for lex order on the variable order of the context"""
    d = p.to_dict()
    m = max(d)
    return m, d[m]

def normal_form(f, G):
    """Remainder of f on division by the list G (lex order)."""
    ctx = f.context()
    LT = [lt(g) for g in G]
    r = {}
    p = dict(f.to_dict())
    while p:
        m = max(p); c = p[m]
        for g, (lm, lc) in zip(G, LT):
            if all(a >= b for a, b in zip(m, lm)):
                sh = tuple(a - b for a, b in zip(m, lm))
                fac = c / lc
                for k, v in g.to_dict().items():
                    kk = tuple(a + b for a, b in zip(k, sh))
                    nv = p.get(kk, 0) - fac * v
                    if nv != 0:
                        p[kk] = nv
                    else:
                        p.pop(kk, None)
                break
        else:
            r[m] = c
            del p[m]
    return ctx.from_dict(r)

def spoly(f, g):
    ctx = f.context()
    (mf, cf), (mg, cg) = lt(f), lt(g)
    L = tuple(max(a, b) for a, b in zip(mf, mg))
    mon = lambda e, c: ctx.from_dict({tuple(e): c})
    return mon([a - b for a, b in zip(L, mf)], 1 / cf) * f - mon([a - b for a, b in zip(L, mg)], 1 / cg) * g

def is_groebner(G):
    return all(normal_form(spoly(f, g), G).is_zero() for f, g in itertools.combinations(G, 2))

def standard_monomials(G, nvars, maxdeg=12):
    LT = [lt(g)[0] for g in G]
    out = []
    for e in itertools.product(range(maxdeg + 1), repeat=nvars):
        if not any(all(a >= b for a, b in zip(e, l)) for l in LT):
            out.append(e)
    return out

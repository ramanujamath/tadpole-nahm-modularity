"""Write the inputs of lift.c.
python3 prep.py k umode p Djson_or_cert outprefix [cert_for_support]
  umode 0: u = 1, umode 1: u = w
  D source: a certificate JSON (field target_multiplier) or a JSON list of integer coefficients of D(w)
writes outprefix.tgt and outprefix.D ; with cert_for_support also outprefix.sup (support from a certificate)."""
import sys, json
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from companion_ops import target, specialize_u

k, umode, p = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
dsrc, pre = sys.argv[4], sys.argv[5]
n = 2 * k + 1
tg = specialize_u(target(k), k, umode)
rows = {}
for key, c in tg.items():
    al, we = key[:n], key[n]
    assert we >= 0, key
    rows.setdefault(al, {})
    rows[al][we] = rows[al].get(we, 0) + c
with open(pre + '.tgt', 'w') as f:
    for al, poly in rows.items():
        terms = [(d, c % p) for d, c in sorted(poly.items()) if c % p]
        f.write(' '.join(map(str, al)) + f' {len(terms)} ' + ' '.join(f'{d} {c}' for d, c in terms) + '\n')
d = json.load(open(dsrc))
if isinstance(d, dict):
    D = {}
    for (we, ue), c in d['target_multiplier']:
        D[we + umode * ue] = D.get(we + umode * ue, 0) + c
    coeffs = [D.get(i, 0) for i in range(max(D) + 1)]
    assert min(D) >= 0
else:
    coeffs = d
with open(pre + '.D', 'w') as f:
    f.write(f'{len(coeffs) - 1} ' + ' '.join(str(c % p) for c in coeffs) + '\n')
if len(sys.argv) > 6:
    cert = json.load(open(sys.argv[6]))
    sup = sorted({(e[0], tuple(e[1])) for e in cert['entries']})
    with open(pre + '.sup', 'w') as f:
        for i, b in sup:
            f.write(f'{i} ' + ' '.join(map(str, b)) + '\n')
print('rows', len(rows), 'deg D', len(coeffs) - 1)

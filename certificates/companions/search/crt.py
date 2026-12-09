"""Combine lift.c outputs for several primes by CRT (symmetric residues), column by column.
python3 crt.py supfile out1 out2 ... [--write cert.jsonl.xz --k 6 --u 1 --D Djson]
Reports, for the combination of all primes and of all but the last, whether they agree (stability)
and the largest coefficient size. With --write, streams the integer certificate entries to a
JSON-lines xz file: one line [i, alpha, [[w_exp, coeff], ...]] per support column."""
import sys, struct, lzma, json
from array import array

args = sys.argv[1:]
opts = {}
while '--' in ' '.join(args):
    j = next(i for i, a in enumerate(args) if a.startswith('--'))
    opts[args[j][2:]] = args[j + 1]; del args[j:j + 2]
sup, outs = args[0], args[1:]
S = [(int(l.split()[0]), tuple(map(int, l.split()[1:]))) for l in open(sup)]
hdr = [struct.unpack('<4Q', open(o, 'rb').read(32)) for o in outs]
ps = [h[2] for h in hdr]; dm = [h[3] for h in hdr]
assert all(h[0] == len(S) for h in hdr) and len(set(dm)) == 1, (hdr,)
dmax = dm[0]


from fractions import Fraction
from math import lcm


def crt(res, ps):
    x, M = 0, 1
    for r, p in zip(res, ps):
        t = ((r - x) * pow(M, -1, p)) % p
        x += M * t; M *= p
    return x - M if 2 * x > M else x, M


def ratrec(a, M):
    r0, r1, t0, t1 = M, a % M, 0, 1
    while r1 * r1 * 2 > M:
        q = r0 // r1; r0, r1 = r1, r0 - q * r1; t0, t1 = t1, t0 - q * t1
    return Fraction(r1, t1)



def read_columns():
    fs = [open(o, 'rb') for o in outs]
    for f in fs:
        f.read(32)
    for key in S:
        cols = []
        for f in fs:
            s = struct.unpack('<Q', f.read(8))[0]
            a = array('Q'); a.frombytes(f.read(8 * (dmax + 1))); cols.append((s, a))
        yield key, cols


if opts.get('scale', '1') == 'auto':
    # first pass: common denominator of the rationally reconstructed coefficients
    SCALE = 1
    for key, cols in read_columns():
        for d in range(dmax + 1):
            res = [int(a[d]) for _, a in cols]
            if any(res):
                x, M = crt(res, ps)
                SCALE = lcm(SCALE, ratrec(x % M, M).denominator)
    print('common denominator of the coefficients:', SCALE, flush=True)
else:
    SCALE = int(opts.get('scale', 1))





def crt_scaled(res, ps):
    x, M = crt(res, ps)
    if SCALE == 1:
        return x
    f = ratrec(x % M, M) * SCALE
    assert f.denominator == 1, 'scale does not clear the denominators'
    return int(f)


w = lzma.open(opts['write'], 'wt', preset=6) if 'write' in opts else None
if w:
    Dc = json.load(open(opts['D'])); uexp = 0 if opts['u'] == '1' else 1
    if isinstance(Dc, dict):
        tm = Dc['target_multiplier']
    else:
        tm = [[[e, 0], SCALE * c] for e, c in enumerate(Dc) if c]
    w.write(json.dumps({'k': int(opts['k']), 'u': opts['u'], 'q': 'w^2', 'format': 'jsonl',
        'target_multiplier': tm,
        'description': 'Header line; each following line is an entry [i, alpha, [[[w_exp, u_exp], coefficient], ...]] '
                       'contributing coefficient * prod_h a_h^alpha_h to P_i in identity (6.5).'}) + '\n')
unstable = 0; maxbits = 0; nterms = 0
for c, (key, cols) in enumerate(read_columns()):
    s = cols[0][0]
    poly = []
    for d in range(dmax + 1):
        res = [int(a[d]) for _, a in cols]
        if not any(res):
            continue
        x = crt_scaled(res, ps)
        y = crt_scaled(res[:-1], ps[:-1])
        if x != y:
            unstable += 1
        maxbits = max(maxbits, abs(x).bit_length())
        poly.append([d + s, x]); nterms += 1
    if w:
        w.write(json.dumps([key[0], list(key[1]), [[[e, 0], c] for e, c in poly]], separators=(',', ':')) + '\n')
    if c % 20000 == 0:
        print('column', c, 'unstable so far', unstable, 'max bits', maxbits, flush=True)
if w:
    w.close()
print(f'columns {len(S)}, nonzero coefficients {nterms}, max |coeff| bits {maxbits}, '
      f'modulus bits {sum(p.bit_length() for p in ps)}, unstable coefficients {unstable}')

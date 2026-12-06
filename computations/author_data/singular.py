"""Minimal driver for Singular (used only to *find* certificates; the verifiers do not need it)."""
import subprocess, os, tempfile, shutil
SINGULAR = os.environ.get('SINGULAR') or shutil.which('Singular') or '/opt/cas/sage_wheels/bin/Singular'

def poly_str(p, names):
    terms = []
    for m, c in p.to_dict().items():
        mon = '*'.join(f'{n}^{e}' for n, e in zip(names, m) if e)
        terms.append(f'({c})' + ('*' + mon if mon else ''))
    return '+'.join(terms) if terms else '0'

def run(script):
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as f:
        f.write(script + '\nquit;\n')
        fn = f.name
    out = subprocess.run([SINGULAR, '-q', '--no-warn', fn], capture_output=True, text=True)
    os.unlink(fn)
    if out.returncode:
        raise RuntimeError(out.stderr)
    return out.stdout

DUMP = r'''
proc dumppoly(poly f, string tag) {
  poly g = f;
  while (g != 0) {
    intvec e = leadexp(g); number c = leadcoef(g);
    string s = tag + " " + string(e) + " " + string(c);
    print(s);
    g = g - lead(g);
  }
}
'''

def parse_terms(text, nvars):
    """lines 'TAG e1,e2,... coeff' -> {TAG: {exp: Fraction}}"""
    from fractions import Fraction
    out = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) != 3:
            continue
        tag, e, c = parts
        exp = tuple(int(x) for x in e.split(','))
        assert len(exp) == nvars
        out.setdefault(tag, {})[exp] = Fraction(c)
    return out

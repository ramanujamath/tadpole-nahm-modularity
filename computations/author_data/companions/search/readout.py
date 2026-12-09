"""Read a lift.c output file: returns (p, dmax, list of (s, coeffs mod p)) in support order."""
import struct
from array import array


def read_out(path, sup_len=None):
    with open(path, 'rb') as f:
        ncols, Nt, p, dmax = struct.unpack('<4Q', f.read(32))
        cols = []
        for _ in range(ncols):
            s = struct.unpack('<Q', f.read(8))[0]
            a = array('Q'); a.frombytes(f.read(8 * (dmax + 1)))
            cols.append((s, a))
    return p, dmax, cols


def read_sup(path):
    S = []
    for l in open(path):
        x = list(map(int, l.split()))
        S.append((x[0], tuple(x[1:])))
    return S

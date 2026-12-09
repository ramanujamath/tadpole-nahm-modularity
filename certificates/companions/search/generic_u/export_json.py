"""Write a reconstructed certificate (pickle from recon.py) as uniform_k{k}_certificate.json.
recon.py stores y(w,u) = (1-w^2) w^A u^B * x(w,u); the JSON entries are y * w^-A u^-B and the
identity is  sum_i T_i P_i = (1 - w^2) * target.   Usage: python3 export_json.py k raw.pkl out.json"""
import pickle, json, sys
k = int(sys.argv[1]); A, B, cert = pickle.load(open(sys.argv[2], 'rb'))
entries = [[i, list(beta), [[[dw - A, du - B], v] for (dw, du), v in sorted(poly.items())]]
           for (i, beta), poly in sorted(cert.items()) if poly]
json.dump({'k': k, 'u': 'generic', 'q': 'w^2', 'target_multiplier': [[[0, 0], 1], [[2, 0], -1]],
           'description': f'P_1..P_{2*k} for identity (6.5): sum_i T_i P_i = (1-q) * target, u generic',
           'entries': entries}, open(sys.argv[3], 'w'), separators=(',', ':'))

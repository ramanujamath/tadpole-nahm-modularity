#!/usr/bin/env bash
# Check every certificate used in the paper (Appendix B).  Needs Python >= 3.10 with python-flint
# and numpy.  About two minutes on one core.
set -euo pipefail
cd "$(dirname "$0")"
t0=$(date +%s)
step() { echo; echo "== $1"; }

step "Ranks 3, 4, 5: ideal-membership certificates over Q (Lemmas A.1-A.3)"
python3 verify_low.py

step "Ranks 2-7, 9: exact rational zeros and the scalars C"
python3 verify_zeros.py

step "Ranks 2, 6, 7, 9: traced certificates (top parts, then obstructions)"
python3 verify_trace.py

step "Companion certificates, k = 2 (printed) and k = 3 (generic u)"
python3 companions/verify_companions.py

step "Companion certificates, k = 4, 5, 6 (u = 1 and u = w)"
python3 companions/verify_companions_stream.py companions/uniform_k{4,5,6}_{zero,half}_certificate.jsonl.xz

echo
echo "All certificates verified in $(( $(date +%s) - t0 )) s."

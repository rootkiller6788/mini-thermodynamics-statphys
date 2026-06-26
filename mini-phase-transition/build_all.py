import os, sys

BASE = r"F:\nano-everything\mini-pure-physics\2. mini-thermodynamics-statphys\mini-phase-transition"

def w(relpath, content):
    path = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(content)
    print(f"  Wrote {relpath} ({len(content)} chars)")

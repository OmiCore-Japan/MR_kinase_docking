#!/usr/bin/env python3
"""mol2 -> PDB preserving residue names and numbers.

Open Babel renumbers residues 1..N on this conversion, which silently breaks
every selection made by residue number - the PyMOL scenes came out with no key
residues and no labels, and PyMOL reports nothing for an empty selection. The
KLIFS mol2 encodes the real numbering in subst_name (e.g. 'ALA1939'), so parse
it directly.
"""
import sys

def convert(src, dst, chain="A"):
    rows, on = [], False
    for line in open(src):
        if line.startswith("@<TRIPOS>ATOM"):
            on = True; continue
        if line.startswith("@<TRIPOS>BOND"):
            break
        if not on:
            continue
        p = line.split()
        if len(p) < 9:
            continue
        name = p[1]
        x, y, z = float(p[2]), float(p[3]), float(p[4])
        elem = p[5].split(".")[0]
        sub = p[7]
        resn = "".join(c for c in sub if c.isalpha())[:3].upper()
        digits = "".join(c for c in sub if c.isdigit())
        resi = int(digits) if digits else 1
        rows.append((name, resn, resi, x, y, z, elem))

    with open(dst, "w") as fh:
        for i, (name, resn, resi, x, y, z, elem) in enumerate(rows, 1):
            # PDB atom-name column rule: names of <=3 chars start at column 14
            nm = f" {name:<3s}" if len(name) < 4 else name[:4]
            fh.write(f"ATOM  {i:5d} {nm}{'':1s}{resn:>3s} {chain}{resi:4d}"
                     f"{'':4s}{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}"
                     f"{'':10s}{elem:>2s}\n")
        fh.write("END\n")
    return len(rows), len({(r[1], r[2]) for r in rows})

if __name__ == "__main__":
    n, nres = convert(sys.argv[1], sys.argv[2])
    print(f"{n} atoms, {nres} residues -> {sys.argv[2]}")

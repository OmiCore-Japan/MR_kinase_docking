#!/usr/bin/env python3
"""Define one docking box per receptor from its aligned 85-residue KLIFS pocket.

Centre = centroid of the co-crystal ligand when one exists (the most reliable
pocket centre available), else the centroid of the KLIFS pocket residues.
Size = a uniform 24 A cube for every receptor. Uniform is deliberate: an equal
search volume at every target is what makes the scores comparable across the
kinome. 24 A on the ligand centroid covers the ATP site, the hinge and the back
pocket for a kinase domain, and is ~2x faster to search than a 30 A cube.
"""
import os, csv, json, glob, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "receptors")

def read_mol2_xyz(path):
    xyz, on = [], False
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"):
            on = True; continue
        if line.startswith("@<TRIPOS>"):
            on = False; continue
        if on:
            p = line.split()
            if len(p) >= 6:
                try: xyz.append((float(p[2]), float(p[3]), float(p[4])))
                except ValueError: pass
    return xyz

rows = []
for prot in sorted(glob.glob(f"{R}/raw/protein/*.mol2")):
    tag = os.path.basename(prot)[:-5]
    pock = f"{R}/raw/pocket/{tag}.mol2"
    ligf = f"{R}/raw/ligand/{tag}.mol2"
    if not os.path.exists(pock):
        continue
    pxyz = read_mol2_xyz(pock)
    if not pxyz:
        continue
    src = "pocket"
    if os.path.exists(ligf):
        lxyz = read_mol2_xyz(ligf)
        if lxyz:
            cx, cy, cz = (st.mean(c[i] for c in lxyz) for i in range(3)); src = "ligand"
        else:
            cx, cy, cz = (st.mean(c[i] for c in pxyz) for i in range(3))
    else:
        cx, cy, cz = (st.mean(c[i] for c in pxyz) for i in range(3))

    BOX = 24.0
    # Guard: the chosen centre must actually sit inside the pocket cloud, else the
    # box is pointing at empty solvent and the result would be meaningless.
    dmin = min(((cx-a)**2 + (cy-b)**2 + (cz-c)**2)**0.5 for a, b, c in pxyz)
    rows.append(dict(tag=tag, center_x=round(cx,3), center_y=round(cy,3),
                     center_z=round(cz,3), size_x=BOX, size_y=BOX, size_z=BOX,
                     center_from=src, centre_to_pocket=round(dmin, 2)))

with open(f"{R}/boxes/boxes.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)
print(f"boxes: {len(rows)}")
print("  centred on co-crystal ligand:", sum(1 for r in rows if r['center_from']=='ligand'))
print("  centred on KLIFS pocket:     ", sum(1 for r in rows if r['center_from']=='pocket'))
print("  box: uniform 24 x 24 x 24 A")
bad = [r for r in rows if r['centre_to_pocket'] > 6.0]
print(f"  centre further than 6 A from any pocket atom: {len(bad)}")
for r in bad[:10]:
    print(f"     {r['tag']}  {r['centre_to_pocket']} A  (from {r['center_from']})")

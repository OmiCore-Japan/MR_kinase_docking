#!/usr/bin/env python3
"""Typed, geometric protein-ligand interaction analysis for the 18 complexes.

The v1 figures drew a single undifferentiated "contact" (any heavy-atom pair
within 4.5 A) and an H-bond flag that used a distance cut-off alone. This
resolves each contact into a physical interaction type, using the explicit
hydrogens already present in the prepared receptors:

  H-bond        D-H...A with H...A <= 2.5 A and D-H...A angle >= 120 deg,
                scored in both directions (protein donor / ligand donor).
  halogen bond  C-X...A with X...A <= 3.9 A and C-X...A angle >= 140 deg.
  pi-pi         aromatic centroids <= 5.5 A; parallel if interplanar angle
                <= 30 deg, T-shaped if >= 50 deg, offset otherwise.
  pi-cation     aromatic centroid to Lys NZ / Arg CZ <= 6.0 A.
  hydrophobic   apolar ligand atom (C, Cl, Br, S) to apolar protein atom
                <= 4.0 A, reported once per residue at its closest pair.

Written as structural/interactions/<name>.json, one record per interaction.
"""
import json, os, math, sys

os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
IN  = "structural/complexes_all"
OUT = "structural/interactions"
os.makedirs(OUT, exist_ok=True)

from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

# ---------------------------------------------------------------- geometry
def sub(a, b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def dot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
def norm(a):   return math.sqrt(dot(a, a))
def dist(a, b): return norm(sub(a, b))
def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def angle(a, b, c):
    """angle a-b-c in degrees"""
    u, v = sub(a, b), sub(c, b)
    nu, nv = norm(u), norm(v)
    if nu == 0 or nv == 0: return 0.0
    return math.degrees(math.acos(max(-1.0, min(1.0, dot(u, v)/(nu*nv)))))
def rotate_about(p, origin, axis, ang):
    """rotate point p about the line (origin, axis) by ang radians"""
    ln = norm(axis)
    ax = (axis[0]/ln, axis[1]/ln, axis[2]/ln)
    v = sub(p, origin)
    c, s_ = math.cos(ang), math.sin(ang)
    cr = cross(ax, v)
    dt = dot(ax, v)
    return tuple(origin[i] + v[i]*c + cr[i]*s_ + ax[i]*dt*(1-c) for i in range(3))

def centroid(pts):
    n = len(pts)
    return (sum(p[0] for p in pts)/n, sum(p[1] for p in pts)/n, sum(p[2] for p in pts)/n)
def plane_normal(pts):
    c = centroid(pts)
    n = (0.0, 0.0, 0.0)
    for i in range(len(pts)):                      # Newell's method
        p, q = pts[i], pts[(i+1) % len(pts)]
        n = (n[0] + (p[1]-q[1])*(p[2]+q[2]),
             n[1] + (p[2]-q[2])*(p[0]+q[0]),
             n[2] + (p[0]-q[0])*(p[1]+q[1]))
    ln = norm(n)
    return (n[0]/ln, n[1]/ln, n[2]/ln) if ln else (0.0, 0.0, 1.0)
def plane_angle(n1, n2):
    a = math.degrees(math.acos(max(-1.0, min(1.0, abs(dot(n1, n2))))))
    return a

# ---------------------------------------------------------------- protein
# aromatic rings by residue type and atom name
AROM = {
    "PHE": [("CG","CD1","CE1","CZ","CE2","CD2")],
    "TYR": [("CG","CD1","CE1","CZ","CE2","CD2")],
    "PTR": [("CG","CD1","CE1","CZ","CE2","CD2")],
    "HIS": [("CG","ND1","CE1","NE2","CD2")],
    "TRP": [("CG","CD1","NE1","CE2","CD2"),
            ("CD2","CE2","CZ2","CH2","CZ3","CE3")],
}
# sidechain H-bond acceptors
ACC = {"ASP": ("OD1","OD2"), "GLU": ("OE1","OE2"), "ASN": ("OD1",), "GLN": ("OE1",),
       "SER": ("OG",), "THR": ("OG1",), "TYR": ("OH",), "PTR": ("OH","O1P","O2P","O3P"),
       "HIS": ("ND1","NE2"), "MET": ("SD",), "CYS": ("SG",)}
# sidechain H-bond donor heavy atoms (their H is found by distance)
DON = {"ASN": ("ND2",), "GLN": ("NE2",), "SER": ("OG",), "THR": ("OG1",),
       "TYR": ("OH",), "PTR": ("OH",), "HIS": ("ND1","NE2"), "TRP": ("NE1",),
       "LYS": ("NZ",), "ARG": ("NE","NH1","NH2"), "CYS": ("SG",)}
CATION = {"LYS": ("NZ",), "ARG": ("CZ",)}
APOLAR_P = {"C", "S"}

def read_pdb(path):
    res = {}
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")): continue
        name = line[12:16].strip(); resn = line[17:20].strip()
        resi = line[22:27].strip(); ch = line[21]
        el = (line[76:78].strip() or name[0]).capitalize()
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        res.setdefault((ch, resi, resn), {})[name] = (el, xyz)
    return res

def hydrogens_on(atoms, heavy_xyz):
    return [v[1] for k, v in atoms.items()
            if v[0] == "H" and dist(v[1], heavy_xyz) <= 1.3]

# ---------------------------------------------------------------- ligand
def read_ligand(path):
    m = Chem.MolFromMolFile(path, removeHs=False, sanitize=False)
    if m is None: return None
    try: Chem.SanitizeMol(m)
    except Exception:
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^
                            Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    conf = m.GetConformer()
    atoms = []
    for a in m.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        atoms.append(dict(idx=a.GetIdx(), el=a.GetSymbol(),
                          xyz=(p.x, p.y, p.z), arom=a.GetIsAromatic(),
                          nH=a.GetTotalNumHs(includeNeighbors=True)))
    rings = []
    ri = m.GetRingInfo()
    for ring in ri.AtomRings():
        if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            rings.append([ (conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y,
                            conf.GetAtomPosition(i).z) for i in ring ])
    return m, atoms, rings

def lig_h_positions(atoms, heavy):
    return [a["xyz"] for a in atoms if a["el"] == "H" and dist(a["xyz"], heavy["xyz"]) <= 1.3]

# ---------------------------------------------------------------- main
man = json.load(open(f"{IN}/manifest.json"))
summary = []
for m in man:
    name = m["name"]
    prot = read_pdb(m["receptor_pdb"])
    lig = read_ligand(m["ligand_sdf"])
    if lig is None:
        print(f"  {name}: ligand unreadable"); continue
    mol, latoms, lrings = lig
    roles = {c["resi"]: c for c in json.load(open(f"{IN}/{name}_contacts.json"))}

    # hydroxyl oxygens: one H, one heavy neighbour -> torsion is free
    rot_oh = {}
    conf0 = mol.GetConformer()
    for at in mol.GetAtoms():
        if at.GetSymbol() != "O": continue
        hs = [nb for nb in at.GetNeighbors() if nb.GetSymbol() == "H"]
        hv = [nb for nb in at.GetNeighbors() if nb.GetSymbol() != "H"]
        if len(hs) == 1 and len(hv) == 1:
            p = conf0.GetAtomPosition(hv[0].GetIdx())
            rot_oh[at.GetIdx()] = (p.x, p.y, p.z)

    lheavy = [a for a in latoms if a["el"] != "H"]
    lig_c = centroid([a["xyz"] for a in lheavy])
    out = []

    for (ch, resi, resn), atoms in prot.items():
        # cheap rejection: any heavy atom within 8 A of the ligand centroid
        hv = [(n, v) for n, v in atoms.items() if v[0] != "H"]
        if not hv: continue
        if min(dist(v[1], lig_c) for _, v in hv) > 16.0: continue
        role = roles.get(resi, {}).get("role", "")
        kp = roles.get(resi, {}).get("klifs_pos")
        tag = dict(resn=resn, resi=resi, chain=ch, role=role, klifs_pos=kp)

        # ---- H-bonds, protein as donor -------------------------------------
        don_names = list(DON.get(resn, ())) + ["N"]
        for dn in don_names:
            if dn not in atoms: continue
            dxyz = atoms[dn][1]
            for hx in hydrogens_on(atoms, dxyz):
                for a in lheavy:
                    if a["el"] not in ("N", "O", "F", "S", "Cl"): continue
                    dHA = dist(hx, a["xyz"])
                    if dHA > 2.5: continue
                    ang = angle(dxyz, hx, a["xyz"])
                    if ang < 120: continue
                    out.append(dict(type="hbond", direction="protein_donor",
                                    prot_atom=dn, lig_atom=a["idx"], lig_el=a["el"],
                                    dist=round(dist(dxyz, a["xyz"]), 2),
                                    h_dist=round(dHA, 2), angle=round(ang, 1), **tag))
        # ---- H-bonds, ligand as donor --------------------------------------
        acc_names = list(ACC.get(resn, ())) + ["O", "OXT"]
        for a in lheavy:
            if a["el"] not in ("N", "O") or a["nH"] == 0: continue
            hpos = lig_h_positions(latoms, a)
            # A hydroxyl H rotates freely about its C-O bond, and the docking
            # engine does not optimise its torsion, so the H as placed may point
            # away from an otherwise perfectly good acceptor. Where the donor is
            # a rotatable hydroxyl, every rotamer is tested and the best taken,
            # flagged so the relaxation is visible in the output.
            rotatable = (a["el"] == "O" and len(hpos) == 1 and
                         a["idx"] in rot_oh)
            for an in acc_names:
                if an not in atoms: continue
                axyz = atoms[an][1]
                cand = []
                for hx in hpos:
                    cand.append((dist(hx, axyz), angle(a["xyz"], hx, axyz), hx, False))
                if rotatable:
                    cxyz = rot_oh[a["idx"]]
                    axis = sub(a["xyz"], cxyz)
                    for step in range(0, 360, 5):
                        hx = rotate_about(hpos[0], a["xyz"], axis, math.radians(step))
                        cand.append((dist(hx, axyz), angle(a["xyz"], hx, axyz), hx, True))
                good = [c for c in cand if c[0] <= 2.5 and c[1] >= 120]
                if not good: continue
                dHA, ang, hx, adj = min(good, key=lambda c: c[0])
                out.append(dict(type="hbond", direction="ligand_donor",
                                prot_atom=an, lig_atom=a["idx"], lig_el=a["el"],
                                dist=round(dist(a["xyz"], axyz), 2),
                                h_dist=round(dHA, 2), angle=round(ang, 1),
                                rotamer_adjusted=int(adj), **tag))
        # ---- halogen bonds ---------------------------------------------------
        for a in lheavy:
            if a["el"] not in ("Cl", "Br", "I"): continue
            nb = [b for b in lheavy if b is not a and dist(a["xyz"], b["xyz"]) <= 2.0]
            if not nb: continue
            for an in list(ACC.get(resn, ())) + ["O", "OXT"]:
                if an not in atoms: continue
                axyz = atoms[an][1]
                d = dist(a["xyz"], axyz)
                if d > 3.9: continue
                ang = angle(nb[0]["xyz"], a["xyz"], axyz)
                if ang < 140: continue
                out.append(dict(type="halogen", prot_atom=an, lig_atom=a["idx"],
                                lig_el=a["el"], dist=round(d, 2),
                                angle=round(ang, 1), **tag))
        # ---- pi-pi -----------------------------------------------------------
        for ringdef in AROM.get(resn, []):
            if not all(n in atoms for n in ringdef): continue
            pr = [atoms[n][1] for n in ringdef]
            pc, pn = centroid(pr), plane_normal(pr)
            for li, lr in enumerate(lrings):
                lc, ln = centroid(lr), plane_normal(lr)
                d = dist(pc, lc)
                if d > 5.5: continue
                pa = plane_angle(pn, ln)
                kind = "parallel" if pa <= 30 else ("T-shaped" if pa >= 50 else "offset")
                out.append(dict(type="pipi", geometry=kind, lig_ring=li,
                                dist=round(d, 2), plane_angle=round(pa, 1),
                                prot_centroid=[round(v, 3) for v in pc],
                                lig_centroid=[round(v, 3) for v in lc], **tag))
        # ---- pi-cation -------------------------------------------------------
        for cn in CATION.get(resn, ()):
            if cn not in atoms: continue
            cxyz = atoms[cn][1]
            for li, lr in enumerate(lrings):
                d = dist(centroid(lr), cxyz)
                if d <= 6.0:
                    out.append(dict(type="pication", prot_atom=cn, lig_ring=li,
                                    dist=round(d, 2),
                                    lig_centroid=[round(v, 3) for v in centroid(lr)],
                                    **tag))
        # ---- hydrophobic (one per residue, at its closest apolar pair) --------
        best = None
        for an, (el, axyz) in atoms.items():
            if el not in APOLAR_P: continue
            if an in ("C", "N", "O"): continue        # backbone polar/carbonyl C
            for a in lheavy:
                if a["el"] not in ("C", "Cl", "Br", "S"): continue
                d = dist(axyz, a["xyz"])
                if d <= 4.0 and (best is None or d < best["dist"]):
                    best = dict(type="hydrophobic", prot_atom=an, lig_atom=a["idx"],
                                lig_el=a["el"], dist=round(d, 2), **tag)
        if best: out.append(best)

    json.dump(out, open(f"{OUT}/{name}.json", "w"), indent=1)
    cnt = {}
    for i in out: cnt[i["type"]] = cnt.get(i["type"], 0) + 1
    nres = len({i["resi"] for i in out})
    summary.append(dict(name=name, kinase=m["kinase"], ligand=m["ligand"],
                        z=m["z"], n_res=nres, **cnt))
    print(f"  {name:26s} {nres:2d} res  " +
          "  ".join(f"{k}={v}" for k, v in sorted(cnt.items())))

json.dump(summary, open(f"{OUT}/summary.json", "w"), indent=1)
print(f"\ninteraction profiles written: {len(summary)}")

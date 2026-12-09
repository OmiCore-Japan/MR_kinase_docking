#!/usr/bin/env python3
"""Render the 18 complexes with physical interactions drawn and typed.

v1 drew one undifferentiated black dash for "polar contact <= 3.5 A". Here each
interaction detected by 26_interactions.py is drawn in its own colour, so the
reader can tell a hydrogen bond from a pi-cation from a halogen bond:

    hydrogen bond  blue      pi-cation   magenta
    pi-pi          teal      halogen     black

Hydrophobic contacts are not drawn as lines - at 8-13 per complex they bury the
picture - but the residues making them are shown as sticks and counted in the
caption.
"""
import json, os, subprocess, sys, shutil, tempfile

os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
IN, IX = "structural/complexes_all", "structural/interactions"
OUT = "structural/images_v2"
os.makedirs(OUT, exist_ok=True)
SCRATCH = os.environ.get("SCRATCH") or tempfile.mkdtemp(prefix="render_v2_")
SHIM = f"{SCRATCH}/shim"

PYMOL = shutil.which("pymol") or os.path.expanduser("~/miniconda3/envs/crc-viz/bin/pymol")
TPL = open("scripts/render_v2.pml.tpl").read()
LIGCOL = {"MR1": "tv_orange", "MR2": "orange", "MR3": "sand", "MR4": "wheat"}
STYLE = {"hbond":     ("marine",  3.2, 0.32),
         "pication":  ("magenta", 2.8, 0.40),
         "pipi":      ("teal",    2.8, 0.40),
         "halogen":   ("black",   3.0, 0.32)}
VIEWS = {"": ("0", "0"), "_v2": ("-25", "35")}

def pml_interactions(ix):
    """PyMOL commands drawing each typed interaction as its own dash object."""
    out, n = [], 0
    for i in ix:
        t = i["type"]
        if t == "hydrophobic": continue
        col, w, gap = STYLE[t]
        n += 1
        obj = f"{t}_{n}"
        if t in ("hbond", "halogen"):
            # ligand atom index: SDF order is preserved on load, PyMOL is 1-based
            a = f'(rec and resi {i["resi"]} and name {i["prot_atom"]})'
            b = f'(lig and index {i["lig_atom"]+1})'
            out.append(f'distance {obj}, {a}, {b}')
        elif t == "pication":
            c = i["lig_centroid"]
            out.append(f'pseudoatom pc_{n}, pos=[{c[0]}, {c[1]}, {c[2]}]')
            out.append(f'distance {obj}, pc_{n}, '
                       f'(rec and resi {i["resi"]} and name {i["prot_atom"]})')
            out.append(f'hide everything, pc_{n}')
        elif t == "pipi":
            c, p = i["lig_centroid"], i["prot_centroid"]
            out.append(f'pseudoatom pc_{n}, pos=[{c[0]}, {c[1]}, {c[2]}]')
            out.append(f'pseudoatom pp_{n}, pos=[{p[0]}, {p[1]}, {p[2]}]')
            out.append(f'distance {obj}, pc_{n}, pp_{n}')
            out.append(f'hide everything, pc_{n}')
            out.append(f'hide everything, pp_{n}')
        out.append(f'set dash_color, {col}, {obj}')
        out.append(f'set dash_width, {w}, {obj}')
        out.append(f'set dash_gap, {gap}, {obj}')
        out.append(f'set dash_radius, 0.045, {obj}')
        out.append(f'hide labels, {obj}')
    return "\n".join(out)

man = json.load(open(f"{IN}/manifest.json"))
only = sys.argv[1:] or None
env = dict(os.environ, PYTHONPATH=SHIM)
for m in man:
    n = m["name"]
    if only and n not in only: continue
    c = json.load(open(f"{IN}/{n}_contacts.json"))
    ix = json.load(open(f"{IX}/{n}.json"))
    sel = lambda role: "+".join(x["resi"] for x in c if x["role"] == role) or "0"
    # residues shown as sticks: anything making a typed interaction, plus the
    # landmark residues, so the pocket reads even where contacts are sparse
    keyr = "+".join(sorted({i["resi"] for i in ix} |
                           {x["resi"] for x in c if x["role"]}, key=int)) or "0"
    lab = []
    for role in ("gatekeeper", "DFG"):
        rs = [x for x in c if x["role"] == role]
        if rs: lab.append(min(rs, key=lambda x: x["min_dist"])["resi"])
    hg = [x for x in c if x["role"] == "hinge"]
    if hg:
        hb = [i for i in ix if i["type"] == "hbond" and i["role"] == "hinge"]
        lab.append(hb[0]["resi"] if hb else
                   min(hg, key=lambda x: x["min_dist"])["resi"])
    labr = "+".join(sorted(set(lab), key=int)) or "0"
    base = m["ligand"].replace("_open", "")
    for suff, (tx, ty) in VIEWS.items():
        png = f"{OUT}/{n}{suff}.png"
        s = (TPL.replace("{RECEPTOR}", m["receptor_pdb"])
                .replace("{LIGAND}", m["ligand_sdf"])
                .replace("{KEY_RESI}", keyr).replace("{LABEL_RESI}", labr)
                .replace("{GK_RESI}", sel("gatekeeper"))
                .replace("{HINGE_RESI}", sel("hinge"))
                .replace("{DFG_RESI}", sel("DFG"))
                .replace("{LYS_RESI}", sel("catalytic Lys"))
                .replace("{INTERACTIONS}", pml_interactions(ix))
                .replace("{LIGCOLOR}", LIGCOL.get(base, "orange"))
                .replace("{ZOOM}", "4.5").replace("{TURNX}", tx).replace("{TURNY}", ty)
                .replace("{W}", "2400").replace("{H}", "1920").replace("{PNG}", png))
        tmp = f"{SCRATCH}/r2_{n}{suff}.pml"
        open(tmp, "w").write(s)
        r = subprocess.run([PYMOL, "-cq", tmp], capture_output=True, text=True, env=env)
        err = [l for l in (r.stdout + r.stderr).splitlines()
               if "error" in l.lower() or "NameError" in l]
        ok = os.path.exists(png) and os.path.getsize(png) > 10000
        print(f"  {n}{suff:4s} {'OK' if ok else 'FAILED'}" + (f"   {err[:2]}" if err else ""))

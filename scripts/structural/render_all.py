#!/usr/bin/env python3
"""Render every selected MR-kinase complex with the same scene recipe."""
import json, os, subprocess, sys, tempfile
os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/../..")
PYMOL = os.path.expanduser("~/miniconda3/envs/crc-viz/bin/pymol")
TPL = open("structural/scripts/render.pml.tpl").read()
man = json.load(open("structural/complexes/manifest.json"))
LIGCOL = {"MR1": "tv_orange", "MR2": "orange", "MR3": "sand", "MR4": "wheat"}
VIEWS = {"": ("0", "0"), "_v2": ("-25", "35")}
SCRATCH = os.environ.get("SCRATCH") or tempfile.mkdtemp(prefix="render_all_")
os.makedirs(SCRATCH, exist_ok=True)

for m in man:
    n = m["name"]
    c = json.load(open(f"structural/complexes/{n}_contacts.json"))
    sel = lambda role: "+".join(x["resi"] for x in c if x["role"] == role) or "0"
    key = [x for x in c if x["role"]] + [x for x in c if x["hbond"] and not x["role"]]
    keyr = "+".join(sorted({x["resi"] for x in key}, key=int)) or "0"
    # Label only the structural landmarks, otherwise the labels collide: the
    # gatekeeper, the hinge residue that actually makes the H-bond (or the
    # closest hinge residue), the catalytic Lys and the DFG Asp.
    lab = []
    for role in ("gatekeeper", "DFG"):   # cat. Lys label collides with the gatekeeper
        rs = [x for x in c if x["role"] == role]
        if rs:
            lab.append(min(rs, key=lambda x: x["min_dist"])["resi"])
    hg = [x for x in c if x["role"] == "hinge"]
    if hg:
        hb = [x for x in hg if x["hbond"]]
        lab.append(min(hb or hg, key=lambda x: x["min_dist"])["resi"])
    labr = "+".join(sorted(set(lab), key=int)) or "0"
    base = m["ligand"].replace("_open", "")
    for suff, (tx, ty) in VIEWS.items():
        png = f"structural/images/{n}{suff}.png"
        s = (TPL.replace("{RECEPTOR}", m["receptor_pdb"])
                .replace("{LIGAND}", m["ligand_sdf"])
                .replace("{KEY_RESI}", keyr).replace("{LABEL_RESI}", labr).replace("{GK_RESI}", sel("gatekeeper"))
                .replace("{HINGE_RESI}", sel("hinge")).replace("{DFG_RESI}", sel("DFG"))
                .replace("{LYS_RESI}", sel("catalytic Lys"))
                .replace("{LIGCOLOR}", LIGCOL.get(base, "orange"))
                .replace("{ZOOM}", "9.0").replace("{TURNX}", tx).replace("{TURNY}", ty)
                .replace("{W}", "2400").replace("{H}", "1920").replace("{PNG}", png))
        tmp = os.path.join(SCRATCH, f"r_{n}{suff}.pml")
        open(tmp, "w").write(s)
        r = subprocess.run([PYMOL, "-cq", tmp], capture_output=True, text=True)
        err = [l for l in (r.stdout + r.stderr).splitlines()
               if "error" in l.lower() or "NameError" in l]
        ok = os.path.exists(png) and os.path.getsize(png) > 10000
        print(f"  {n}{suff:4s} {'OK' if ok else 'FAILED'}"
              + (f"   {err[:1]}" if err else ""))

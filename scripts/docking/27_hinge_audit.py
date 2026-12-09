#!/usr/bin/env python3
"""Hinge hydrogen-bond audit: criterion C3 re-examined with real geometry.

C3 as screened (19_binding_mode.py) asks only that a polar ligand atom lie
within 3.4 A of a hinge backbone N or O. That admits pairs that cannot hydrogen
bond at all - two acceptors, or a halogen against a backbone carbonyl. Here the
same 18 pairs are re-tested with donor-H...acceptor geometry (H...A <= 2.5 A,
D-H...A >= 120 deg), hydroxyl torsions relaxed, and tiered accordingly.
"""
import json, os
os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
IN, IX = "structural/complexes_all", "structural/interactions"

man = json.load(open(f"{IN}/manifest.json"))
rows = []
for m in man:
    ix = json.load(open(f"{IX}/{m['name']}.json"))
    hball = [i for i in ix if i["type"] == "hbond" and i["role"] == "hinge"]
    # "canonical" in the kinase sense means to the hinge BACKBONE amide - the
    # bond ATP itself makes. A hinge sidechain donor (e.g. a Tyr OH) is a real
    # hydrogen bond but is not the canonical one, and is counted separately.
    hb = [i for i in hball if i["prot_atom"] in ("N", "O")]
    side = [i for i in hball if i["prot_atom"] not in ("N", "O")]
    strict = [i for i in hb if not i.get("rotamer_adjusted")]
    relaxed = [i for i in hb if i.get("rotamer_adjusted")]
    tier = "high-confidence" if hb else "polar-contact only"
    best = min(hb, key=lambda i: i["h_dist"]) if hb else None
    bestside = min(side, key=lambda i: i["h_dist"]) if side else None
    rows.append(dict(name=m["name"], kinase=m["kinase"], ligand=m["ligand"],
                     pdb=m["pdb"], z=float(m["z"]), tier=tier,
                     n_hinge_hbond=len(hb), n_hinge_sidechain=len(side),
                     sidechain=f'{bestside["resn"]}{bestside["resi"]}.{bestside["prot_atom"]}'
                               f' {bestside["h_dist"]}A' if bestside else "",
                     strict=len(strict), rotamer_relaxed=len(relaxed),
                     best=f'{best["resn"]}{best["resi"]}.{best["prot_atom"]} '
                          f'{best["h_dist"]}A {best["angle"]}deg' if best else "",
                     n_hydrophobic=sum(1 for i in ix if i["type"] == "hydrophobic"),
                     n_pication=sum(1 for i in ix if i["type"] == "pication"),
                     n_pipi=sum(1 for i in ix if i["type"] == "pipi"),
                     n_halogen=sum(1 for i in ix if i["type"] == "halogen"),
                     n_hbond_total=sum(1 for i in ix if i["type"] == "hbond")))
rows.sort(key=lambda r: (r["tier"] != "high-confidence", r["z"]))
json.dump(rows, open(f"{IN}/hinge_audit.json", "w"), indent=1)

hi = [r for r in rows if r["tier"] == "high-confidence"]
print(f"high-confidence (genuine hinge H-bond): {len(hi)}/18")
for r in rows:
    mark = "OK " if r["tier"] == "high-confidence" else "-- "
    extra = f'  [{r["rotamer_relaxed"]} rotamer-relaxed]' if r["rotamer_relaxed"] else ""
    print(f'  {mark}{r["kinase"]:7s} {r["ligand"]:10s} z={r["z"]:6.2f}  '
          f'{r["best"] or "no hinge H-bond at any rotamer":38s}'
          f' phob={r["n_hydrophobic"]:2d} pi-cat={r["n_pication"]} pi-pi={r["n_pipi"]}'
          f' X={r["n_halogen"]}{extra}'
          + (f'  sidechain: {r["sidechain"]}' if r["sidechain"] else ''))

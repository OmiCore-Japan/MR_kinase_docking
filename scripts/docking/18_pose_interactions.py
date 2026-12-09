#!/usr/bin/env python3
"""Interaction fingerprints and rendered pose images for the top predictions.

This is the step that decides whether a high score means INHIBITION or merely
binding somewhere inside the box. A kinase ATP-site inhibitor is recognised by
where it touches:

  hinge (KLIFS 46-48)   the backbone donor/acceptor pair that ATP's adenine
                        reads. A pose with no hinge contact is not a classical
                        ATP-competitive inhibitor, whatever it scores.
  gatekeeper (KLIFS 45) controls access to the back pocket; a contact here is
                        the signature of a type-I-1/2 or type-II binder
  DFG (KLIFS 81-83)     contact implies the back pocket is occupied, i.e.
                        type-II-like binding in a DFG-out structure
  catalytic Lys (17) / alphaC Glu (24)   the salt-bridge pair; engagement here
                        usually means allosteric or back-pocket binding
  G-loop (g.l 4-9)      the roof; contacts are common and uninformative alone

Those KLIFS pocket positions are fetched per structure from the KLIFS API and
mapped onto the PDB numbering of the actual receptor file, so the region label
on each contact is canonical rather than guessed from sequence.

Interactions are detected with ProLIF (hydrogen bonds, hydrophobic, pi-stacking,
pi-cation, salt bridges, halogen bonds) on the real docked pose, after the
PDBQT is converted back to a chemically correct RDKit molecule with Meeko, so
bond orders and aromaticity are right - detecting pi-stacking on a molecule
whose aromatic rings were lost in a file conversion would silently report none.

Images are rendered with PyMOL (ray traced, 600 dpi) from the crc-viz
environment, since PyMOL is not installed alongside ProLIF.

Outputs (results/poses_analysis/)
  interactions.tsv        one row per (complex, residue, interaction type)
  complex_summary.tsv     one row per complex: hinge/GK/DFG contacts, counts
  images/<complex>.png    ray-traced pose image
  pml/<complex>.pml       the PyMOL script, so any figure can be re-rendered

Usage
-----
  python scripts/18_pose_interactions.py              # top 8 by z
  python scripts/18_pose_interactions.py --top 12
  python scripts/18_pose_interactions.py --complexes MR2_open@AURKA_6vpm_...
  python scripts/18_pose_interactions.py --no-render  # fingerprints only
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
import urllib.request
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
OUT = f"{ROOT}/results/poses_analysis"
IMG = f"{OUT}/images"
PML = f"{OUT}/pml"
WORK = f"{OUT}/work"
PYMOL = os.path.expanduser("~/miniconda3/envs/crc-viz/bin/pymol")
OBABEL = os.path.expanduser("~/miniconda3/envs/crc/bin/obabel")
KLIFS_CACHE = f"{ROOT}/receptors/klifs_pocket_numbering.json"

# KLIFS pocket position -> functional region. The numbering is the 85-residue
# KLIFS alignment, identical across every kinase, which is what makes these
# labels comparable between targets.
REGION_BY_POS = {}
for lo, hi, name in [(1, 3, "beta1"), (4, 9, "G-loop"), (10, 13, "beta2"),
                     (14, 19, "beta3"), (20, 24, "alphaC"), (25, 27, "b.l"),
                     (28, 37, "alphaC-beta4 loop"), (38, 44, "beta5"),
                     (45, 45, "gatekeeper"), (46, 48, "hinge"),
                     (49, 52, "linker"), (53, 59, "alphaD"),
                     (60, 67, "alphaE"), (68, 70, "beta6"),
                     (71, 75, "catalytic loop"), (76, 78, "beta7"),
                     (79, 80, "beta8"), (81, 83, "DFG"),
                     (84, 85, "activation loop")]:
    for p in range(lo, hi + 1):
        REGION_BY_POS[p] = name
KEY_POS = {17: "catalytic Lys", 24: "alphaC Glu", 45: "gatekeeper",
           46: "hinge-1", 47: "hinge", 48: "hinge+1", 81: "DFG-Asp",
           82: "DFG-Phe", 83: "DFG-Gly"}


def klifs_numbering(structure_ids: list[int]) -> dict:
    """{structure_ID: {pdb_resnum: klifs_position}}, cached on disk."""
    cache = {}
    if os.path.exists(KLIFS_CACHE):
        cache = json.load(open(KLIFS_CACHE))
    missing = [s for s in structure_ids if str(s) not in cache]
    for i, sid in enumerate(missing, 1):
        try:
            req = urllib.request.Request(
                f"https://klifs.net/api/interactions_match_residues?"
                f"structure_ID={sid}", headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                rows = json.load(r)
            m = {}
            for rec in rows:
                xp = str(rec.get("Xray_position", "")).strip()
                kp = str(rec.get("KLIFS_position", "")).strip()
                if xp and xp != "_" and kp:
                    m[xp] = kp
            cache[str(sid)] = m
        except Exception as exc:                            # noqa: BLE001
            print(f"  KLIFS numbering failed for {sid}: {exc}",
                  file=sys.stderr)
            cache[str(sid)] = {}
        if i % 5 == 0:
            time.sleep(0.3)
    json.dump(cache, open(KLIFS_CACHE, "w"))
    return cache


def klifs_index(kp: str) -> int | None:
    """'hinge.47' / 'I.1' / 'g.l.4' -> the integer KLIFS position."""
    try:
        return int(str(kp).rsplit(".", 1)[-1])
    except (ValueError, AttributeError):
        return None


def pdbqt_to_xray_numbering(tag: str) -> dict:
    """{sequential residue number in the PDBQT -> original PDB residue number}

    This mapping is load-bearing and was wrong on the first run, in a way that
    produced a confident, plausible, completely false result: the receptor
    preparation renumbered every chain 1..N, while KLIFS reports its pocket
    positions against the ORIGINAL PDB numbering (BMX residue 421, not 1).
    Joining the two directly matched nothing, every contact came back with an
    empty region, and the script concluded that none of the top poses touches
    the hinge - which would have been reported as evidence that the hits are
    scoring artefacts.

    The KLIFS protein mol2 keeps the original number inside its residue name
    (GLY410) while listing residues in the same order the PDBQT numbers them,
    so the two numbering schemes can be reconciled exactly rather than guessed
    at by sequence alignment.
    """
    src = f"{ROOT}/receptors/raw/protein/{tag}.mol2"
    if not os.path.exists(src):
        return {}
    out, in_atoms = {}, False
    for line in open(src):
        if line.startswith("@<TRIPOS>ATOM"):
            in_atoms = True
            continue
        if in_atoms and line.startswith("@<TRIPOS>"):
            break
        if not in_atoms:
            continue
        f = line.split()
        if len(f) < 8:
            continue
        seq = f[6]                      # mol2 substructure index == PDBQT resi
        name = f[7]                     # e.g. GLY410
        digits = "".join(c for c in name if c.isdigit())
        if digits and seq not in out:
            out[seq] = digits
    return out


def receptor_pdb(tag: str) -> str:
    """PDBQT -> PDB once per receptor, cached; ProLIF and PyMOL both read it."""
    os.makedirs(WORK, exist_ok=True)
    out = f"{WORK}/{tag}.pdb"
    if not os.path.exists(out):
        r = subprocess.run(
            [OBABEL, "-ipdbqt", f"{ROOT}/receptors/pdbqt/{tag}.pdbqt",
             "-opdb", "-O", out], capture_output=True, text=True)
        if not os.path.exists(out):
            raise RuntimeError(f"obabel failed for {tag}: {r.stderr[:200]}")
    return out


def pose_sdf(tag: str, lig: str, mode: int = 0) -> tuple[str, object]:
    """Best pose of a docking, as a chemically correct molecule.

    Meeko rebuilds bond orders and aromaticity from the PDBQT's SMILES remark.
    Reading the PDBQT as a bare coordinate file instead would lose aromatic
    rings, and ProLIF would then report no pi-stacking anywhere - a silent
    false negative on the interaction that matters most for a flat scaffold.
    """
    from meeko import PDBQTMolecule, RDKitMolCreate
    from rdkit import Chem
    src = f"{ROOT}/results/poses/{tag}__{lig}.pdbqt"
    if not os.path.exists(src):
        raise FileNotFoundError(src)
    pm = PDBQTMolecule.from_file(src, skip_typing=True)
    mol = RDKitMolCreate.from_pdbqt_mol(pm)[0]
    one = Chem.Mol(mol)
    one.RemoveAllConformers()
    one.AddConformer(mol.GetConformer(mode), assignId=True)
    os.makedirs(WORK, exist_ok=True)
    out = f"{WORK}/{tag}__{lig}__m{mode}.sdf"
    w = Chem.SDWriter(out)
    w.write(one)
    w.close()
    return out, one


def fingerprint(tag: str, lig: str, mol) -> pd.DataFrame:
    import MDAnalysis as mda
    import prolif
    # A handful of residues in some KLIFS structures come through the PDBQT
    # round trip with a gap that MDAnalysis does not bond across (alternate
    # locations, or a side chain modelled at partial occupancy). ProLIF raises
    # on those by default, which would drop the whole complex. Warn and carry
    # on instead: losing one fragmented surface residue is not worth losing the
    # pose, and the affected residues are printed so they can be checked.
    prolif.exceptions.FragmentedResidueError.on_error = "warn"
    u = mda.Universe(receptor_pdb(tag))
    prot = prolif.Molecule.from_mda(u.select_atoms("protein"),
                                    NoImplicit=False)
    fp = prolif.Fingerprint(["Hydrophobic", "HBAcceptor", "HBDonor",
                             "PiStacking", "PiCation", "CationPi", "Anionic",
                             "Cationic", "XBAcceptor", "XBDonor"])
    fp.run_from_iterable([prolif.Molecule.from_rdkit(mol)], prot,
                         progress=False)
    df = fp.to_dataframe()
    rows = []
    for (_lig_res, res, itype), val in df.iloc[0].items():
        if not val:
            continue
        resname = str(res)[:3]
        rest = str(res)[3:].split(".")[0]
        rows.append({"receptor": tag, "ligand": lig, "residue": str(res),
                     "resname": resname, "resnum": rest,
                     "interaction": itype})
    return pd.DataFrame(rows)


PML_TEMPLATE = """# {name}
# Regenerate:  pymol -cq {pml}
reinitialize
set ray_opaque_background, 1
bg_color white
load {rec}, prot
load {sdf}, lig

hide everything
show cartoon, prot
color grey80, prot
set cartoon_transparency, 0.45, prot
set cartoon_fancy_helices, 1
set cartoon_side_chain_helper, 1

show sticks, lig
color {ligcolor}, lig and elem C
util.cnc("lig and not elem C")
set stick_radius, 0.17, lig
# nonpolar hydrogens carry no information in a pose figure and hide the
# scaffold behind a haze of white sticks; polar ones stay, because they are
# what the hydrogen bonds are drawn to
hide (lig and hydro and not (neighbor (elem N+O+S)))
hide (contacts and hydro and not (neighbor (elem N+O+S)))

# residues this pose actually interacts with, as detected by ProLIF
select contacts, prot and ({contact_sel}) and not (name C+N+O)
show sticks, contacts
color {reccolor}, contacts and elem C
util.cnc("contacts and not elem C")
set stick_radius, 0.11, contacts

# the functional landmarks of a kinase ATP site, always drawn so a reader can
# see whether the pose reaches them even when it does not contact them
select hinge_res, prot and ({hinge_sel})
show sticks, hinge_res
color {hingecolor}, hinge_res and elem C
set stick_radius, 0.1, hinge_res

# polar contacts: PyMOL's own geometry, shown as dashes
distance hbonds, lig, prot, 3.5, mode=2
color {hbcolor}, hbonds
set dash_width, 2.2
set dash_gap, 0.35
set dash_radius, 0.035
hide labels, hbonds

{labels}

# frame the pocket, not just the ligand: a pose image that crops the protein
# away tells the reader nothing about where in the site the molecule sits
orient lig or (contacts and sidechain) or hinge_res
zoom lig or hinge_res, 4.5
turn x, -10
turn y, 6
clip slab, 70

set ray_trace_mode, 1
set ray_trace_gain, 0.08
set ray_trace_color, grey30
set antialias, 2
set specular, 0.2
set ambient, 0.28
set direct, 0.45
set reflect, 0.35
set depth_cue, 0
set ray_shadow, 0
set opaque_background, 1
set label_size, 15
set label_color, black
set label_outline_color, white
set label_position, (0, 1.8, 1.0)
set label_font_id, 7
set label_shadow_mode, 0

png {png}, width={w}, height={h}, dpi=600, ray=1
"""


def render(name: str, tag: str, sdf: str, contacts: pd.DataFrame,
           hinge_resnums: list[str], label_resnums: list[str],
           width=1500, height=1200) -> str | None:
    os.makedirs(IMG, exist_ok=True)
    os.makedirs(PML, exist_ok=True)
    rec = receptor_pdb(tag)
    png = f"{IMG}/{name}.png"
    pml = f"{PML}/{name}.pml"
    nums = sorted({str(r) for r in contacts["resnum"] if str(r).strip()})
    contact_sel = (" or ".join(f"resi {n}" for n in nums)
                   if nums else "none")
    hinge_sel = (" or ".join(f"resi {n}" for n in hinge_resnums)
                 if hinge_resnums else "none")
    # Label only the residues that make a hydrogen bond or sit on a landmark,
    # and cap the number: a pose image with fifteen labels is unreadable at
    # journal column width.
    labels = "\n".join(
        f'label prot and resi {n} and name CA, "%s%s" % (resn, resi)'
        for n in label_resnums[:6])
    body = PML_TEMPLATE.format(
        name=name, pml=pml, rec=rec, sdf=sdf, png=png, w=width, h=height,
        contact_sel=contact_sel, hinge_sel=hinge_sel, labels=labels,
        ligcolor="marine", reccolor="wheat", hingecolor="salmon",
        hbcolor="firebrick")
    with open(pml, "w") as fh:
        fh.write(body)
    r = subprocess.run(["nice", "-n", "15", PYMOL, "-cq", pml],
                       capture_output=True, text=True, timeout=900)
    if not os.path.exists(png):
        print(f"  PyMOL did not produce {png}\n   {r.stderr[-400:]}",
              file=sys.stderr)
        return None
    return png


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=8,
                    help="how many top complexes to analyse (default 8)")
    ap.add_argument("--complexes", nargs="*", default=None,
                    help="explicit ligand@receptor_tag entries")
    ap.add_argument("--no-render", action="store_true")
    ap.add_argument("--mr-only", action="store_true",
                    help="restrict the automatic selection to MR compounds")
    args = ap.parse_args()

    os.makedirs(OUT, exist_ok=True)
    f_norm = f"{ROOT}/results/analysis/scores_normalised.tsv"
    if not os.path.exists(f_norm):
        sys.exit("ABORT: run scripts/14_zscore.py first.")
    norm = pd.read_csv(f_norm, sep="\t", comment="#")
    sel = pd.read_csv(f"{ROOT}/receptors/receptor_selection.tsv", sep="\t")
    sel["alt"] = sel["alt"].fillna("").astype(str).str.strip()
    sel["tag"] = (sel["kinase_name"] + "_" + sel["pdb"] + "_alt"
                  + sel["alt"].where(sel["alt"] != "", "X") + "_ch"
                  + sel["chain"] + "_" + sel["role"])
    sid_by_tag = dict(zip(sel["tag"], sel["structure_ID"]))

    if args.complexes:
        picks = []
        for c in args.complexes:
            lig, tag = c.split("@", 1)
            picks.append({"ligand": lig, "receptor": tag})
        # look the statistics back up, so an explicitly requested complex gets
        # the same annotated output as an automatically selected one rather
        # than empty score/z columns in the figures
        picks = (pd.DataFrame(picks)
                 .merge(norm[["ligand", "receptor", "kinase_name", "z",
                              "score"]],
                        on=["ligand", "receptor"], how="left"))
    else:
        cand = norm[norm["null_usable"]].dropna(subset=["z"])
        if args.mr_only:
            cand = cand[cand["parent"].astype(str).str.startswith("MR")]
        # one complex per kinase, so the figure shows eight different targets
        # rather than eight views of the same pocket
        cand = (cand.sort_values("z", ascending=False)
                    .drop_duplicates("kinase_name")
                    .head(args.top))
        picks = cand[["ligand", "receptor", "kinase_name", "z", "score"]]

    print(f"complexes to analyse: {len(picks)}")
    numbering = klifs_numbering(
        [int(sid_by_tag[t]) for t in picks["receptor"] if t in sid_by_tag])

    all_int, summary = [], []
    for row in picks.itertuples():
        tag, lig = row.receptor, row.ligand
        kinase = tag.split("_")[0]
        name = f"{lig}__{kinase}_{tag.split('_')[1]}"
        print(f"  {name}", flush=True)
        try:
            sdf, mol = pose_sdf(tag, lig)
            ints = fingerprint(tag, lig, mol)
        except Exception as exc:                            # noqa: BLE001
            print(f"    FAILED: {exc}", file=sys.stderr)
            continue

        # map each contacted residue onto its KLIFS pocket position
        numb = numbering.get(str(sid_by_tag.get(tag, "")), {})
        seq2xray = pdbqt_to_xray_numbering(tag)
        if not seq2xray:
            print(f"    WARNING: no mol2 numbering for {tag}; KLIFS region "
                  "labels will be empty for this complex", file=sys.stderr)
        pos, region, key = [], [], []
        for rn in ints["resnum"]:
            kp = numb.get(seq2xray.get(str(rn), "\x00"), "")
            idx = klifs_index(kp) if kp else None
            pos.append(idx if idx is not None else np.nan)
            region.append(REGION_BY_POS.get(idx, "") if idx else "")
            key.append(KEY_POS.get(idx, "") if idx else "")
        ints["klifs_position"] = pos
        ints["klifs_region"] = region
        ints["klifs_landmark"] = key
        ints["complex"] = name
        ints["kinase"] = kinase
        all_int.append(ints)

        hb = ints[ints["interaction"].isin(["HBAcceptor", "HBDonor"])]
        hinge_hb = hb[hb["klifs_region"] == "hinge"]
        hinge_any = ints[ints["klifs_region"] == "hinge"]
        summary.append({
            "complex": name, "ligand": lig, "kinase": kinase,
            "receptor": tag,
            "z": float(getattr(row, "z", np.nan))
            if hasattr(row, "z") else np.nan,
            "score": float(getattr(row, "score", np.nan))
            if hasattr(row, "score") else np.nan,
            "n_contacts": len(ints),
            "n_residues": ints["residue"].nunique(),
            "n_hbond": len(hb),
            "n_hydrophobic": int((ints["interaction"] == "Hydrophobic").sum()),
            "n_pistacking": int((ints["interaction"] == "PiStacking").sum()),
            "hinge_hbond": bool(len(hinge_hb)),
            "hinge_contact": bool(len(hinge_any)),
            "gatekeeper_contact": bool((ints["klifs_position"] == 45).any()),
            "DFG_contact": bool(ints["klifs_region"].eq("DFG").any()),
            "catLys_contact": bool((ints["klifs_position"] == 17).any()),
            "alphaC_Glu_contact": bool((ints["klifs_position"] == 24).any()),
            "regions": ";".join(sorted({r for r in ints["klifs_region"] if r})),
            "hbond_residues": ";".join(sorted(set(hb["residue"]))),
            # The call a reviewer is really asking for.
            "binding_mode": ("ATP-competitive (hinge H-bond)" if len(hinge_hb)
                             else "ATP-site, no hinge H-bond"
                             if len(hinge_any)
                             else "no hinge contact - not a classical "
                                  "type-I inhibitor"),
        })

        if not args.no_render:
            xray2seq = {v: k for k, v in seq2xray.items()}
            hinge_nums = [xray2seq[rn] for rn, kp in numb.items()
                          if klifs_index(kp) in (46, 47, 48)
                          and rn in xray2seq]
            label_nums = sorted(
                {str(r.resnum) for r in ints.itertuples()
                 if r.klifs_landmark or r.interaction in ("HBAcceptor",
                                                          "HBDonor")})[:8]
            render(name, tag, sdf, ints, hinge_nums, label_nums)

    if not all_int:
        sys.exit("ABORT: no complex could be analysed.")
    I = pd.concat(all_int, ignore_index=True)
    S = pd.DataFrame(summary)
    I.to_csv(f"{OUT}/interactions.tsv", sep="\t", index=False)
    S.to_csv(f"{OUT}/complex_summary.tsv", sep="\t", index=False)

    print("\n" + "=" * 74)
    print("BINDING MODE OF THE TOP PREDICTIONS")
    print("=" * 74)
    print(f"{'complex':<26}{'HB':>4}{'phob':>6}{'pi':>4}  "
          f"{'hinge':>6}{'GK':>4}{'DFG':>5}  mode")
    for r in S.itertuples():
        print(f"{r.complex:<26}{r.n_hbond:>4}{r.n_hydrophobic:>6}"
              f"{r.n_pistacking:>4}  {'yes' if r.hinge_hbond else 'no':>6}"
              f"{'y' if r.gatekeeper_contact else '-':>4}"
              f"{'y' if r.DFG_contact else '-':>5}  {r.binding_mode}")
    n_hinge = int(S["hinge_hbond"].sum())
    print(f"\n{n_hinge} of {len(S)} top poses make a hinge hydrogen bond.")
    if n_hinge == 0:
        print("NONE of them do. A high docking score without a hinge contact "
              "is the classic signature of a\nscoring-function artefact in an "
              "inverse-docking screen: the molecule is filling the pocket, "
              "not\nreading it. Do not report these as kinase inhibitors "
              "without orthogonal evidence.")
    print(f"\nwrote {OUT}/interactions.tsv, {OUT}/complex_summary.tsv")
    if not args.no_render:
        print(f"      {IMG}/*.png  ({len(os.listdir(IMG))} images)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

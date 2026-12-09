#!/usr/bin/env python3
"""Binding-mode fingerprints for MR1-MR4 in the KLIFS structural frame.

KLIFS aligns every kinase onto the same 85-residue pocket, so a position index
means the same structural element in all kinases: 1-8 G-rich loop, 17 catalytic
Lys, 19-30 aC-helix, 45 gatekeeper, 46-48 hinge, 81-83 DFG. That makes binding
mode comparable across the kinome with no per-kinase curation.

IMPORTANT: 101 of 332 pocket files hold only 80-84 residues - residues not
resolved in the crystal - and the KLIFS pocket SEQUENCE does not mark which
positions are absent. Assuming residue order equals KLIFS position therefore
silently drops 30% of the kinome (an earlier version of this script did exactly
that, losing LRRK2, EPHA7 and CSNK1E among others). Instead, each observed
residue sequence is ALIGNED to the 85-character reference by dynamic programming
with deletions allowed in the observed sequence only, which recovers the true
position of every resolved residue.

Derived criteria, chosen because a pocket-volume artefact tends to fail them:
  hinge_hbond  polar ligand atom within 3.4 A of a hinge BACKBONE N/O (46-48)
               - the hallmark of ATP-competitive kinase binding
  gatekeeper   contact <= 4.5 A with position 45
  dfg_contact  contact <= 4.5 A with positions 81-83
"""
import os, glob, csv, math, json, collections, sys

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.join(HERE, ".."))

POLAR = {"N", "O", "F", "S", "Cl", "Br"}
THREE2ONE = {
 "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
 "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
 "THR":"T","TRP":"W","TYR":"Y","VAL":"V","SEC":"U","PYL":"O","MSE":"M","HID":"H",
 "HIE":"H","HIP":"H","CYX":"C","ASH":"D","GLH":"E","LYN":"K","TYM":"Y","CSO":"C",
 "PTR":"Y","SEP":"S","TPO":"T","HSD":"H","HSE":"H","MLY":"K","KCX":"K","CME":"C",
}

def read_pocket(path):
    """-> [(resname, [(atomname, elem, x, y, z), ...]), ...] in file order."""
    res, order, on = {}, [], False
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"):
            on = True; continue
        if line.startswith("@<TRIPOS>BOND"):
            break
        if not on:
            continue
        p = line.split()
        if len(p) < 9:
            continue
        key = p[6]
        if key not in res:
            res[key] = (p[7], []); order.append(key)
        res[key][1].append((p[1], p[5].split(".")[0],
                            float(p[2]), float(p[3]), float(p[4])))
    return [res[k] for k in order]

def align_to_reference(obs_seq, ref_seq):
    """Map each observed residue to a KLIFS position (1-based).

    Order is preserved and only deletions from the reference occur, so a simple
    global DP with gaps allowed in the observed sequence only is exact enough.
    Returns a list the same length as obs_seq, holding the 1-based position.
    """
    n, m = len(obs_seq), len(ref_seq)
    NEG = -1e9
    # dp[i][j] = best score aligning first i observed to first j reference
    dp = [[NEG]*(m+1) for _ in range(n+1)]
    bt = [[None]*(m+1) for _ in range(n+1)]
    dp[0][0] = 0
    for j in range(1, m+1):              # skipping reference positions is free-ish
        dp[0][j] = -0.1*j; bt[0][j] = "skip"
    for i in range(1, n+1):
        for j in range(1, m+1):
            # consume one observed against reference position j
            sc = 2.0 if obs_seq[i-1] == ref_seq[j-1] else -1.0
            best, how = dp[i-1][j-1] + sc, "match"
            if dp[i][j-1] - 0.1 > best:
                best, how = dp[i][j-1] - 0.1, "skip"
            dp[i][j], bt[i][j] = best, how
    i, j, out = n, m, [None]*n
    while i > 0 and j > 0:
        if bt[i][j] == "match":
            out[i-1] = j; i -= 1; j -= 1
        else:
            j -= 1
    return out

def read_pose(path):
    out = []
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM", "HETATM")):
            t = line[77:].strip()
            if t in ("HD", "H", "HS"):
                continue
            elem = t if t in ("Cl", "Br") else t[:1]
            out.append((elem, float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out

klifs = {}
for s in json.load(open("receptors/klifs_all_structures.json")):
    key = f"{s['_kinase_name']}_{s['pdb']}_alt{s.get('alt') or 'X'}_ch{s.get('chain') or 'X'}"
    klifs.setdefault(key, s["pocket"])

meta = {}
for r in csv.DictReader(open("receptors/receptor_selection.tsv"), delimiter="\t"):
    tag = f"{r['kinase_name']}_{r['pdb']}_alt{r['alt'] or 'X'}_ch{r['chain'] or 'X'}_{r['role']}"
    meta[tag] = r

MR = ["MR1", "MR2", "MR3", "MR4", "MR1_open", "MR2_open", "MR3_open", "MR4_open"]
HINGE, GATE, DFG = {46, 47, 48}, {45}, {81, 82, 83}
BACK = set(range(19, 31)) | {17}
ADEN = {15, 16, 77, 78, 79, 80}
GRICH = set(range(1, 9))

rows, skipped, aln_stats = [], [], []
done = 0
for tag in sorted(meta):
    pf = f"receptors/raw/pocket/{tag}.mol2"
    if not os.path.exists(pf):
        skipped.append((tag, "no pocket file")); continue
    base = "_".join(tag.split("_")[:-1])
    ref = klifs.get(base)
    if not ref or len(ref) != 85:
        skipped.append((tag, "no 85-char reference")); continue
    pocket = read_pocket(pf)
    obs = []
    for rname, _ in pocket:
        three = "".join(c for c in rname if c.isalpha())[:3].upper()
        obs.append(THREE2ONE.get(three, "X"))
    pos = align_to_reference(obs, ref)
    nmatch = sum(1 for k, p in zip(obs, pos) if p and ref[p-1] == k)
    aln_stats.append((tag, len(pocket), nmatch, 100.0*nmatch/len(pocket)))
    if nmatch < 0.80 * len(pocket):
        skipped.append((tag, f"poor alignment {nmatch}/{len(pocket)}")); continue

    for lig in MR:
        pose = f"results/poses/{tag}__{lig}.pdbqt"
        if not os.path.exists(pose):
            continue
        atoms = read_pose(pose)
        if not atoms:
            continue
        prof = {}
        hb = False
        feats = collections.Counter()
        for (rname, ratoms), p in zip(pocket, pos):
            if p is None:
                continue
            best = 999.0
            for an, ae, x, y, z in ratoms:
                for le, lx, ly, lz in atoms:
                    dist = math.sqrt((x-lx)**2 + (y-ly)**2 + (z-lz)**2)
                    if dist < best:
                        best = dist
                    if p in HINGE and an in ("N", "O") and le in POLAR and dist <= 3.4:
                        hb = True
            prof[p] = best
            if best <= 4.5:
                if p in GATE:  feats["gatekeeper"] = 1
                if p in DFG:   feats["dfg"] = 1
                if p in HINGE: feats["hinge_contact"] = 1
                if p in BACK:  feats["back"] += 1
                if p in ADEN:  feats["adenine"] += 1
                if p in GRICH: feats["grich"] += 1
        rows.append(dict(
            receptor=tag, kinase=meta[tag]["kinase_name"], role=meta[tag]["role"],
            ligand=lig, form="open" if lig.endswith("_open") else "closed",
            hinge_hbond=int(hb), hinge_contact=feats.get("hinge_contact", 0),
            gatekeeper=feats.get("gatekeeper", 0), dfg=feats.get("dfg", 0),
            back_pocket_n=feats.get("back", 0), adenine_n=feats.get("adenine", 0),
            grich_n=feats.get("grich", 0),
            n_contacts=sum(1 for v in prof.values() if v <= 4.5),
            n_positions=len(prof), min_dist=round(min(prof.values()), 2),
            profile=";".join(f"{p}:{prof[p]:.1f}" for p in sorted(prof))))
    done += 1
    if done % 60 == 0:
        print(f"  {done} receptors", flush=True)

with open("results/binding_mode.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)

nrec = len({r["receptor"] for r in rows})
print(f"\nreceptors analysed: {nrec} / {len(meta)}   rows: {len(rows)}")
print(f"skipped: {len(skipped)}")
for t, why in skipped[:8]:
    print(f"   {t}: {why}")
al = [a[3] for a in aln_stats]
import statistics as st
print(f"\nalignment identity to KLIFS reference: median {st.median(al):.1f}%  "
      f"min {min(al):.1f}%")
print(f"pockets with <85 resolved residues now included: "
      f"{sum(1 for a in aln_stats if a[1] < 85)}")
print(f"\nhinge H-bond: {sum(r['hinge_hbond'] for r in rows)}/{len(rows)} "
      f"({100*sum(r['hinge_hbond'] for r in rows)/len(rows):.1f}%)")
for f in ("closed", "open"):
    s = [r for r in rows if r["form"] == f]
    print(f"  {f:7s} hinge-HB {100*sum(r['hinge_hbond'] for r in s)/len(s):5.1f}%  "
          f"gatekeeper {100*sum(r['gatekeeper'] for r in s)/len(s):5.1f}%  "
          f"DFG {100*sum(r['dfg'] for r in s)/len(s):5.1f}%  "
          f"contacts {sum(r['n_contacts'] for r in s)/len(s):.1f}")

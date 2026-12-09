#!/usr/bin/env python3
"""Boltzmann-averaged free energy of each CREST ensemble, at GFN2-xTB/ALPB(water).

For every conformer within the energy window: tight re-optimisation, then a
Hessian for the mRRHO thermal correction, giving G_i. The ensemble free energy is

    G = -RT ln SUM_i exp(-(G_i - G_min)/RT)  + G_min

which carries the conformational entropy explicitly. That term matters here: the
open quinoid has 2 more rotatable bonds than the closed spirolactam and finds
2-3x the conformers, so comparing single lowest-energy structures would bias the
isomerisation free energy by roughly RT ln(n_open/n_closed).

Conformers with an imaginary frequency are dropped and counted, not silently kept.
"""
import os, sys, subprocess, math, json, glob, shutil, tempfile
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.join(HERE, ".."))
XTB = os.path.expanduser("~/miniconda3/envs/crc/bin/xtb")
HARTREE = 627.5094740631  # kcal/mol
RT = 0.0019872041 * 298.15  # kcal/mol
EWIN = 6.0  # kcal/mol, conformers kept for thermochemistry
SCRATCH = os.path.join(os.environ.get("SCRATCH") or tempfile.gettempdir(), "thermo")

def read_ensemble(path):
    """CREST multi-xyz -> [(energy_Eh, [(elem,x,y,z), ...]), ...]"""
    lines = open(path).read().splitlines()
    out, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1; continue
        na = int(lines[i].split()[0])
        e = float(lines[i+1].split()[0])
        atoms = []
        for j in range(i+2, i+2+na):
            p = lines[j].split()
            atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
        out.append((e, atoms)); i += 2 + na
    return out

def write_xyz(path, atoms, comment=""):
    with open(path, "w") as fh:
        fh.write(f"{len(atoms)}\n{comment}\n")
        for s, x, y, z in atoms:
            fh.write(f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}\n")

def one_conformer(args):
    """tight opt + hessian -> (G_total_Eh, n_imag, ok)"""
    species, idx, atoms, charge = args
    d = f"{SCRATCH}/{species}/c{idx:05d}"
    os.makedirs(d, exist_ok=True)
    xyz = f"{d}/in.xyz"; write_xyz(xyz, atoms)
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    try:
        r = subprocess.run(
            [XTB, "in.xyz", "--ohess", "tight", "--gfn", "2", "--alpb", "water",
             "--chrg", str(charge), "-P", "1"],
            cwd=d, capture_output=True, text=True, timeout=1800, env=env)
        txt = r.stdout
        G = None; nimag = 0
        for line in txt.splitlines():
            if "TOTAL FREE ENERGY" in line:
                for tok in line.split():
                    try: G = float(tok); break
                    except ValueError: pass
            if "imaginary freq." in line or "# imaginary freq" in line:
                for tok in line.replace(":", " ").split():
                    if tok.isdigit(): nimag = int(tok); break
        shutil.rmtree(d, ignore_errors=True)
        if G is None:
            return (species, idx, None, nimag, "no-G")
        return (species, idx, G, nimag, "ok")
    except subprocess.TimeoutExpired:
        shutil.rmtree(d, ignore_errors=True)
        return (species, idx, None, 0, "timeout")
    except Exception as e:
        shutil.rmtree(d, ignore_errors=True)
        return (species, idx, None, 0, f"err:{type(e).__name__}")

def main():
    want = sys.argv[1:] if len(sys.argv) > 1 else None
    species = sorted(os.path.basename(os.path.dirname(p))
                     for p in glob.glob("crest/*/crest_conformers.xyz"))
    if want: species = [s for s in species if s in want]
    jobs, meta = [], {}
    for sp in species:
        charge = int(open(f"structures/{sp}.charge").read().strip())
        ens = read_ensemble(f"crest/{sp}/crest_conformers.xyz")
        emin = min(e for e, _ in ens)
        keep = [(e, a) for e, a in ens if (e - emin)*HARTREE <= EWIN]
        meta[sp] = dict(charge=charge, n_total=len(ens), n_kept=len(keep))
        for i, (e, a) in enumerate(keep):
            jobs.append((sp, i, a, charge))
        print(f"  {sp:16s} {len(ens):5d} conformers -> {len(keep):4d} within {EWIN} kcal/mol",
              flush=True)
    print(f"\ntotal xtb ohess jobs: {len(jobs)}", flush=True)
    os.makedirs(SCRATCH, exist_ok=True)
    NP = int(os.environ.get("SCREEN_NCORE", "96"))
    res = {}
    done = 0
    with ProcessPoolExecutor(NP) as ex:
        for sp, idx, G, nimag, status in ex.map(one_conformer, jobs, chunksize=1):
            res.setdefault(sp, []).append((idx, G, nimag, status))
            done += 1
            if done % 200 == 0:
                print(f"    {done}/{len(jobs)}", flush=True)

    out = {}
    print()
    for sp in species:
        rows = res.get(sp, [])
        good = [(G, n) for _, G, n, s in rows if s == "ok" and G is not None and n == 0]
        bad_imag = sum(1 for _, G, n, s in rows if s == "ok" and G is not None and n > 0)
        failed = sum(1 for _, G, n, s in rows if s != "ok" or G is None)
        if not good:
            print(f"  {sp:16s} NO USABLE CONFORMERS"); continue
        Gs = sorted(G for G, _ in good)
        gmin = Gs[0]
        rel = [(G - gmin)*HARTREE for G in Gs]
        Z = sum(math.exp(-r/RT) for r in rel)
        G_ens = gmin*HARTREE - RT*math.log(Z)      # kcal/mol
        S_conf = RT*math.log(Z)                    # conformational term, kcal/mol
        out[sp] = dict(G_ensemble_kcal=G_ens, G_min_kcal=gmin*HARTREE,
                       conf_term_kcal=-S_conf, n_used=len(good),
                       n_imag_dropped=bad_imag, n_failed=failed,
                       **meta[sp])
        print(f"  {sp:16s} G_ens {G_ens:14.3f} kcal/mol   used {len(good):4d}"
              f"  imag-dropped {bad_imag:3d}  failed {failed:3d}"
              f"  conf.term {-S_conf:6.3f}")
    json.dump(out, open("thermo/ensemble_G.json", "w"), indent=1)
    print(f"\nwrote thermo/ensemble_G.json  ({len(out)} species)")

if __name__ == "__main__":
    main()

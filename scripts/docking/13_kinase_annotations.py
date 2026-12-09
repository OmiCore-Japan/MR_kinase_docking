#!/usr/bin/env python3
"""Kinase group / family / UniProt for every kinase in the receptor set.

KLIFS `structures_list` (script 01) carries no group or family, so the kinome
tree position of each target is fetched once from `kinase_information` and
cached. Needed by the z-scoring report and by every kinome-level figure.

Cached: re-running does not re-fetch unless --refresh is given. Network-bound,
no CPU cost worth throttling.

Writes receptors/kinase_annotations.tsv
"""
import argparse
import csv
import json
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

API = "https://klifs.net/api"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
SEL = f"{ROOT}/receptors/receptor_selection.tsv"
OUT = f"{ROOT}/receptors/kinase_annotations.tsv"
COLS = ["kinase_name", "kinase_ID", "HGNC", "group", "family",
        "kinase_class", "uniprot", "full_name", "n_structures"]


def get(path, tries=4):
    last = None
    for attempt in range(tries):
        try:
            req = urllib.request.Request(f"{API}/{path}",
                                         headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except Exception as exc:                      # noqa: BLE001
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise last


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true",
                    help="re-fetch even if the cache file exists")
    args = ap.parse_args()

    if os.path.exists(OUT) and not args.refresh:
        n = sum(1 for _ in open(OUT)) - 1
        print(f"cached: {OUT} ({n} kinases). --refresh to re-fetch.")
        return 0

    with open(SEL) as fh:
        sel = list(csv.DictReader(fh, delimiter="\t"))
    # one record per kinase; count how many structures each contributed
    kinases = {}
    for row in sel:
        k = kinases.setdefault(row["kinase_name"],
                               {"kinase_ID": row["kinase_ID"],
                                "full_name": row["kinase_full"],
                                "n_structures": 0})
        k["n_structures"] += 1
    print(f"kinases to annotate: {len(kinases)} "
          f"(from {len(sel)} structures)", flush=True)

    def one(item):
        name, meta = item
        try:
            rec = get(f"kinase_information?kinase_ID={meta['kinase_ID']}"
                      f"&species=HUMAN")
            rec = rec[0] if isinstance(rec, list) and rec else {}
            return name, meta, rec, None
        except Exception as exc:                      # noqa: BLE001
            return name, meta, {}, str(exc)[:120]

    rows, failed = [], []
    with ThreadPoolExecutor(max_workers=8) as pool:
        for i, (name, meta, rec, err) in enumerate(
                pool.map(one, sorted(kinases.items())), 1):
            if err:
                failed.append((name, err))
            rows.append({
                "kinase_name": name,
                "kinase_ID": meta["kinase_ID"],
                "HGNC": rec.get("HGNC", "") or name,
                "group": rec.get("group", "") or "unknown",
                "family": rec.get("family", "") or "unknown",
                "kinase_class": rec.get("kinase_class", ""),
                "uniprot": rec.get("uniprot", ""),
                "full_name": rec.get("full_name", "") or meta["full_name"],
                "n_structures": meta["n_structures"],
            })
            if i % 50 == 0:
                print(f"  {i}/{len(kinases)}", flush=True)

    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    groups = {}
    for r in rows:
        groups[r["group"]] = groups.get(r["group"], 0) + 1
    print(f"\nwrote {OUT}  ({len(rows)} kinases)")
    print("groups: " + ", ".join(f"{g} {n}" for g, n in
                                 sorted(groups.items(), key=lambda x: -x[1])))
    # Fail loud: an unannotated kinase must not silently become its own group.
    if failed:
        print(f"\nFAILED to annotate {len(failed)} kinases "
              f"(written as group=unknown):", file=sys.stderr)
        for name, err in failed[:10]:
            print(f"  {name}: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

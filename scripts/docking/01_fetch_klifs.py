#!/usr/bin/env python3
"""Fetch every human kinase structure record from KLIFS, one kinase at a time.

The batched `structures_list?kinase_ID=..&kinase_ID=..` form silently returns a
truncated set, so each kinase is requested on its own. Network-bound, so a small
thread pool is used; no CPU cost worth throttling.
"""
import json, os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

API = "https://klifs.net/api"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "receptors")

def get(path, tries=4):
    last = None
    for a in range(tries):
        try:
            req = urllib.request.Request(f"{API}/{path}",
                                         headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.load(r)
        except Exception as e:
            last = e
            time.sleep(1.5 * (a + 1))
    raise last

kinases = get("kinase_names?species=HUMAN")
print(f"human kinases: {len(kinases)}", flush=True)
json.dump(kinases, open(f"{OUT}/klifs_human_kinases.json", "w"), indent=1)

def one(k):
    try:
        s = get(f"structures_list?kinase_ID={k['kinase_ID']}")
        if not isinstance(s, list):
            return k, []
        return k, s
    except Exception as e:
        print(f"  FAIL {k['name']}: {e}", file=sys.stderr, flush=True)
        return k, None

rows, failed, done = [], [], 0
with ThreadPoolExecutor(max_workers=8) as ex:
    for k, s in ex.map(one, kinases):
        done += 1
        if s is None:
            failed.append(k["name"])
        else:
            for r in s:
                r["_kinase_name"] = k["name"]
                r["_kinase_full"] = k.get("full_name", "")
            rows.extend(s)
        if done % 50 == 0:
            print(f"  {done}/{len(kinases)} kinases -> {len(rows)} structures", flush=True)

json.dump(rows, open(f"{OUT}/klifs_all_structures.json", "w"))
print(f"\nstructures: {len(rows)}")
print(f"kinases with >=1 structure: {len({r['_kinase_name'] for r in rows})}")
print(f"failed: {len(failed)} {failed[:10]}")

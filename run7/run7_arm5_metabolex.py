"""Run 7, arm 5 — MetabolEx (ProfhEX server) on the expanded set.

Reuses run5/mxclient.py UNCHANGED. That module holds the thing that matters here: the
server pushes results once per /start-polling call and never resends, so a lost frame
looks exactly like an empty answer. mxclient distinguishes the two
(`answered_empty_network` vs `no_frame_received`) and retries the whole
connect/subscribe/trigger cycle. In Run 5 that distinction was what stopped a false 0%
being reported. Do not reimplement the client inline.

Level 2 only, as in Run 5, where coverage saturated at level 2.
Writes incrementally so the run is resumable; an empty graph after every retry is recorded
as a failed read and must not be scored as a miss.
"""
import csv
import json
import os
import sys
import time

sys.path.insert(0, "/mnt/project-files/adme/run5")
import mxclient as mx  # noqa: E402

STRUCT = "/mnt/project-files/adme/run7/run7_structures.csv"
TAG = sys.argv[1] if len(sys.argv) > 1 else "a"
OUT = f"/mnt/project-files/adme/run7/run7_arm5_raw_{TAG}.json"
LEVELS = [2]

rows = list(csv.DictReader(open(STRUCT, newline="")))
store = json.load(open(OUT)) if os.path.exists(OUT) else {}


def save():
    json.dump(store, open(OUT, "w"), indent=1)


for lvl in LEVELS:
    for i, row in enumerate(rows):
        key = f"{i}|{lvl}"
        if key in store and store[key].get("ok"):
            continue
        smi = row["parent_smiles"].strip()
        uid, err = mx.submit(smi, lvl)
        rec = {"idx": i, "drug": row["drug_name"], "species": row["toxic_species_name"],
               "cohort": row["cohort"], "measured": row["measured"],
               "level": lvl, "parent_smiles": smi, "userid": uid,
               "submit_error": err, "ok": False}
        if uid:
            try:
                got, attempts = mx.fetch(uid, wait=60, attempts=6)
                nodes = mx.nodes_of(got)
                rec["n_nodes"] = len(nodes)
                rec["nodes"] = nodes
                rec["attempts"] = attempts
                rec["frame_class"] = mx.classify(got)
                rec["ok"] = len(nodes) > 0
                if not rec["ok"]:
                    rec["fetch_error"] = "empty_graph_after_retries"
            except Exception as e:
                rec["fetch_error"] = f"{type(e).__name__}: {e}"[:200]
        store[key] = rec
        save()
        print(f"L{lvl} [{i:2d}] {row['drug_name']:<34} uid={uid} "
              f"nodes={rec.get('n_nodes')} att={rec.get('attempts')} "
              f"class={rec.get('frame_class','-')} "
              f"err={rec.get('submit_error') or rec.get('fetch_error') or '-'}", flush=True)
        time.sleep(3)   # be polite to a public academic server
print("DONE", TAG)

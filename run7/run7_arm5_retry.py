"""Run 7, arm 5 — targeted retry of the rows whose frame never arrived.

WHY THIS EXISTS. The first pass left 13 of 36 rows without a graph, in two classes that
mxclient separates and that must not be conflated:

  answered_empty_network (5 rows: methanol, the three benzene entries, arsenite)
      A well-formed graph with no nodes at all, not even the parent. The server echoes the
      parent for every substrate it does process, so this means the substrate was never
      processed. This is the Run 5 exclusion class and it reproduces exactly.

  no_frame_received (8 rows)
      No frame arrived at all within six attempts. That is a TRANSPORT failure, and the
      first pass contains its own proof: row 11 and row 12 submit the IDENTICAL parent
      SMILES "OCCO" (ethylene glycol, two toxic species), and row 11 returned a 7-node
      graph while row 12 returned no frame. One input cannot be both processable and not,
      so the difference is the channel, not the chemistry.

Retrying only the second class, harder: longer settle, longer wait, more attempts. A row
that still yields nothing stays a failed read and is excluded from the denominator — it is
never scored as a miss. Results are merged into the same store, so run7_analysis.py needs
no change.
"""
import json
import os
import sys
import time

sys.path.insert(0, "/mnt/project-files/adme/run5")
import mxclient as mx  # noqa: E402

STORE = "/mnt/project-files/adme/run7/run7_arm5_raw_a.json"
RETRY_CLASS = "no_frame_received"
LEVEL = 2

store = json.load(open(STORE))
targets = sorted(
    (k for k, v in store.items()
     if not v.get("ok") and v.get("frame_class") == RETRY_CLASS),
    key=lambda k: store[k]["idx"],
)
print(f"{len(targets)} rows to retry (class {RETRY_CLASS})", flush=True)

# Parents that succeeded somewhere in the first pass: if one of these still fails, the
# channel is the only possible explanation, and that is worth recording per row.
proven = {v["parent_smiles"] for v in store.values() if v.get("ok")}

for k in targets:
    rec = store[k]
    smi = rec["parent_smiles"]
    prior = rec.get("attempts", 0)
    uid, err = mx.submit(smi, LEVEL)
    rec["retry_userid"] = uid
    rec["retry_submit_error"] = err
    rec["parent_proven_processable"] = smi in proven
    if uid:
        try:
            got, attempts = mx.fetch(uid, wait=120, attempts=10)
            nodes = mx.nodes_of(got)
            rec["n_nodes"] = len(nodes)
            rec["nodes"] = nodes
            rec["attempts"] = prior + attempts
            rec["retry_attempts"] = attempts
            rec["frame_class"] = mx.classify(got)
            rec["ok"] = len(nodes) > 0
            rec["fetch_error"] = None if rec["ok"] else "empty_graph_after_retries"
        except Exception as e:
            rec["fetch_error"] = f"{type(e).__name__}: {e}"[:200]
    store[k] = rec
    json.dump(store, open(STORE, "w"), indent=1)
    print(f"L{LEVEL} [{rec['idx']:2d}] {rec['drug']:<34} uid={uid} "
          f"nodes={rec.get('n_nodes')} att={rec.get('retry_attempts')} "
          f"class={rec.get('frame_class')} "
          f"proven_parent={rec['parent_proven_processable']} "
          f"{'OK' if rec['ok'] else 'still failed'}", flush=True)
    time.sleep(5)

ok = sum(1 for v in store.values() if v.get("ok"))
print(f"\nstore now {ok}/{len(store)} rows with a graph")
left = {c: sum(1 for v in store.values()
               if not v.get("ok") and v.get("frame_class") == c)
        for c in ("no_frame_received", "answered_empty_network")}
print("still failing:", left)
print("DONE retry")

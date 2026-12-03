"""Run 5: MetabolEx (ProfhEX server) vs mechanism-established toxic species.
All 8 reaction classes, maximum_level 1/2/3, all 22 gold-set structures.
Conventions identical to Runs 1/2/4: parent stays in the bag; full-InChIKey and
skeleton matching computed by RDKit from the returned SMILES (the server's own id
field is not trusted); a tool error is NOT a miss.
Writes incrementally to run5_raw_<tag>.json so the run is resumable."""
import csv, json, os, sys, time
import mxclient as mx

GOLD="/mnt/project-files/adme/deposit/metabotox-bench/run1/gold_set_structures_v0.1.csv"
TAG=sys.argv[1] if len(sys.argv)>1 else "a"
OUT=f"run5_raw_{TAG}.json"
LEVELS=[2]

rows=list(csv.DictReader(open(GOLD)))
store=json.load(open(OUT)) if os.path.exists(OUT) else {}

def save(): json.dump(store, open(OUT,"w"), indent=1)

for lvl in LEVELS:
    for i,row in enumerate(rows):
        key=f"{i}|{lvl}"
        if key in store and store[key].get("ok"):
            continue
        smi=row["parent_smiles"].strip()
        uid,err=mx.submit(smi, lvl)
        rec={"idx":i,"drug":row["drug_name"],"level":lvl,"parent_smiles":smi,
             "userid":uid,"submit_error":err,"ok":False}
        if uid:
            try:
                got,attempts=mx.fetch(uid, wait=60, attempts=6)
                nodes=mx.nodes_of(got)
                rec["n_nodes"]=len(nodes)
                rec["nodes"]=nodes
                rec["attempts"]=attempts
                rec["ok"]= len(nodes)>0
                # an empty graph after every retry is a FAILED READ, not a measured zero
                if not rec["ok"]: rec["fetch_error"]="empty_graph_after_retries"
            except Exception as e:
                rec["fetch_error"]=f"{type(e).__name__}: {e}"[:200]
        store[key]=rec; save()
        print(f"L{lvl} [{i:2d}] {row['drug_name']:<20} uid={uid} nodes={rec.get('n_nodes')} att={rec.get('attempts')} "
              f"err={rec.get('submit_error') or rec.get('fetch_error') or '-'}", flush=True)
        time.sleep(3)   # be polite to a public academic server
print("DONE", TAG)

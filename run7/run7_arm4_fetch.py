"""Run 7, arm 4 — fetch the completed NERDD GLORYx job's paginated results.

Same pagination pattern as run4/repro.py. Writes the raw records untouched; all matching
happens later, in run7_analysis.py, from the SMILES the server returned — the server's own
id fields are not trusted, exactly as in Runs 4 and 5.
"""
import json
import sys
import time

import requests

BASE = "https://nerdd.univie.ac.at/api"
JOB = "/mnt/project-files/adme/run7/run7_arm4_job.json"
OUT = "/mnt/project-files/adme/run7/run7_arm4_raw_results.json"

jid = json.load(open(JOB))["job_id"]

t0 = time.time()
while time.time() - t0 < 5400:
    s = requests.get(f"{BASE}/jobs/{jid}", timeout=60).json()
    if s.get("status") == "completed":
        break
    print("status", s.get("status"), s.get("num_entries_processed"), flush=True)
    time.sleep(20)

if s.get("status") != "completed":
    sys.exit(f"job not completed: {s.get('status')}")

print("job completed;", s.get("num_entries_total"), "entries,",
      s.get("num_pages_total"), "pages", flush=True)

recs, page = [], 1
while True:
    rr = requests.get(f"{BASE}/jobs/{jid}/results?page={page}", timeout=120)
    if rr.status_code == 404:
        break
    j = rr.json()
    recs.extend(j.get("data", []))
    tot = (j.get("job") or {}).get("num_pages_total") or j.get("num_pages_total")
    if not tot or page >= tot:
        break
    page += 1

json.dump(recs, open(OUT, "w"))
mols = sorted({r.get("mol_id") for r in recs})
probs = {r.get("mol_id"): r.get("problems") for r in recs if r.get("problems")}
print(f"records: {len(recs)}  distinct mol_id: {len(mols)}")
print(f"mol_ids with server problems: {sorted(probs)}")
for k, v in sorted(probs.items()):
    print("  ", k, json.dumps(v)[:120])

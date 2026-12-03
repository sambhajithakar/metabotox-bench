import csv, json, requests, sys
BASE="https://nerdd.univie.ac.at/api"
GOLD="/mnt/project-files/adme/deposit/metabotox-bench/run1/gold_set_structures_v0.1.csv"
rows=list(csv.DictReader(open(GOLD)))
inputs=[r["parent_smiles"].strip() for r in rows]
assert len(inputs)==len(rows), "row/input mismatch"
print("submitting", len(inputs), "parents", file=sys.stderr)
r=requests.post(f"{BASE}/gloryx/jobs",
                data={"inputs":inputs,"metabolism_phase":"phase_1_and_2"},
                timeout=120).json()
json.dump({"job_id":r["id"],"n_inputs":len(inputs),
           "drugs":[r2["drug_name"] for r2 in rows],
           "inputs":inputs,"submit_response":r},
          open("run4_job.json","w"), indent=1)
print("JOB", r["id"], "n=", len(inputs))

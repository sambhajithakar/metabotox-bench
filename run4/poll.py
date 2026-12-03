import json, requests, sys
BASE="https://nerdd.univie.ac.at/api"
jid=json.load(open("run4_job.json"))["job_id"]
s=requests.get(f"{BASE}/jobs/{jid}", timeout=60).json()
print(json.dumps({k:s.get(k) for k in
      ("status","num_entries_processed","num_entries_total",
       "num_pages_processed","num_pages_total","job_type")}, indent=1))

"""Run 7, arm 4 — submit the expanded parent list to GLORYx as deployed on the authors'
public NERDD server.

Identical conventions to run4/submit.py: one input per ROW of the structure table, so a
parent with two toxic species is submitted twice and `mol_id` indexes the row, not the
compound. Duplicates are deliberate — removing them would break the row alignment that the
analysis depends on.

phase_1_and_2 as in Run 4, so the deployed arm is configured the same way at both n.
"""
import csv
import json
import sys

import requests

BASE = "https://nerdd.univie.ac.at/api"
STRUCT = "/mnt/project-files/adme/run7/run7_structures.csv"

rows = list(csv.DictReader(open(STRUCT, newline="")))
inputs = [r["parent_smiles"].strip() for r in rows]
assert len(inputs) == len(rows), "row/input mismatch"
assert all(inputs), "a row has an empty parent SMILES"

print(f"submitting {len(inputs)} parents (one per row)", file=sys.stderr)
resp = requests.post(
    f"{BASE}/gloryx/jobs",
    data={"inputs": inputs, "metabolism_phase": "phase_1_and_2"},
    timeout=180,
).json()

json.dump(
    {
        "job_id": resp["id"],
        "n_inputs": len(inputs),
        "drugs": [r["drug_name"] for r in rows],
        "species": [r["toxic_species_name"] for r in rows],
        "cohort": [r["cohort"] for r in rows],
        "measured": [r["measured"] for r in rows],
        "inputs": inputs,
        "submit_response": resp,
    },
    open("/mnt/project-files/adme/run7/run7_arm4_job.json", "w"),
    indent=1,
)
print("JOB", resp["id"], "n=", len(inputs))

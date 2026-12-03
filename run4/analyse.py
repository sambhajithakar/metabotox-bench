"""Run 4: real GLORYx (NERDD server) vs mechanism-established toxic species.
Same matching rules as run2: full InChIKey and skeleton (first block)."""
import csv, json, sys, requests
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

BASE="https://nerdd.univie.ac.at/api"
GOLD="/mnt/project-files/adme/deposit/metabotox-bench/run1/gold_set_structures_v0.1.csv"

def keys(smi):
    m=Chem.MolFromSmiles(smi)
    if m is None: return None,None
    k=Chem.MolToInchiKey(m)
    if not k: return None,None
    return k, k.split("-")[0]

def fetch_all(jid):
    pages=[]; page=1
    while True:
        r=requests.get(f"{BASE}/jobs/{jid}/results?page={page}", timeout=120)
        if r.status_code==404: break
        j=r.json(); d=j.get("data",[])
        pages.extend(d)
        tot=(j.get("job") or {}).get("num_pages_total") or j.get("num_pages_total")
        if not tot or page>=tot: break
        page+=1
    return pages

def main():
    meta=json.load(open("run4_job.json")); jid=meta["job_id"]
    st=requests.get(f"{BASE}/jobs/{jid}", timeout=60).json()
    if st.get("status")!="completed":
        print("NOT COMPLETE:", st.get("status"),
              st.get("num_entries_processed"),"/",st.get("num_entries_total")); return 2
    recs=fetch_all(jid)
    json.dump(recs, open("run4_raw_results.json","w"))
    print("raw records:", len(recs))
    if recs: print("fields:", sorted(recs[0].keys()))

    # group predicted structures by input index
    by_idx={}
    smi_field=None; idx_field=None
    for cand in ("smiles","metabolite_smiles","structure","input_smiles"):
        if recs and cand in recs[0]: smi_field=cand; break
    for cand in ("mol_id","input_id","input_index","parent_id","id"):
        if recs and cand in recs[0]: idx_field=cand; break
    print("using smi_field=",smi_field," idx_field=",idx_field)
    if smi_field is None or idx_field is None:
        print("SCHEMA UNRECOGNISED - inspect run4_raw_results.json"); return 3
    for r in recs:
        by_idx.setdefault(r[idx_field], []).append(r)

    rows=list(csv.DictReader(open(GOLD)))
    out=[]; hits=0; real=0
    for i,row in enumerate(rows):
        bag=by_idx.get(i, by_idx.get(str(i), []))
        tk,ts=keys(row["toxic_species_smiles"])
        pk=set(); ps=set()
        for b in bag:
            k,s=keys(b.get(smi_field) or "")
            if k: pk.add(k); ps.add(s)
        hit_full = tk in pk if tk else None
        hit_skel = ts in ps if ts else None
        is_control = "control" in (row.get("notes","")+row.get("drug_name","")).lower()
        out.append({"drug":row["drug_name"],"toxic_species":row["toxic_species_name"],
                    "bag_size":len(bag),"hit_full":hit_full,"hit_skeleton":hit_skel,
                    "toxic_inchikey":tk})
        if hit_full: hits+=1
    with open("run4_results.csv","w",newline="") as f:
        w=csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
    # sanity gate: paracetamol must return NAPQI
    para=[o for o in out if o["drug"].lower().startswith("acetaminophen")]
    gate = bool(para and para[0]["hit_full"])
    print("\nSANITY GATE (paracetamol -> NAPQI):", "PASS" if gate else "FAIL")
    print("mean bag size:", round(sum(o['bag_size'] for o in out)/len(out),1))
    print("hits (full InChIKey) over all %d rows: %d" % (len(out), hits))
    if not gate:
        print("\n*** COVERAGE NOT REPORTED: sanity gate failed, see run2 trap 1. ***")
    for o in out: print(f"  {o['drug']:<22} bag={o['bag_size']:<6} full={o['hit_full']} skel={o['hit_skeleton']}")
    return 0

sys.exit(main())

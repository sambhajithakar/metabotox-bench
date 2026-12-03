import csv, json, requests, time, collections
BASE="https://nerdd.univie.ac.at/api"
GOLD="/mnt/project-files/adme/deposit/metabotox-bench/run1/gold_set_structures_v0.1.csv"
rows=list(csv.DictReader(open(GOLD)))
inputs=[r["parent_smiles"].strip() for r in rows]
r=requests.post(f"{BASE}/gloryx/jobs", data={"inputs":inputs,"metabolism_phase":"phase_1_and_2"}, timeout=120).json()
jid=r["id"]; print("repro job", jid, flush=True)
t0=time.time()
while time.time()-t0 < 5400:
    s=requests.get(f"{BASE}/jobs/{jid}", timeout=60).json()
    if s.get("status")=="completed": break
    time.sleep(20)
print("status", s.get("status"), s.get("num_entries_processed"),"/",s.get("num_entries_total"), flush=True)
if s.get("status")!="completed":
    print("REPRO INCOMPLETE"); raise SystemExit(1)
recs=[]; page=1
while True:
    rr=requests.get(f"{BASE}/jobs/{jid}/results?page={page}", timeout=120)
    if rr.status_code==404: break
    j=rr.json(); recs.extend(j.get("data",[]))
    tot=(j.get("job") or {}).get("num_pages_total") or j.get("num_pages_total")
    if not tot or page>=tot: break
    page+=1
json.dump(recs, open("run4_repro_results.json","w"))
def sig(rs):
    d=collections.defaultdict(set)
    for x in rs:
        if x.get("metabolite_smiles"): d[x["mol_id"]].add(x["metabolite_smiles"])
    return {k:sorted(v) for k,v in sorted(d.items())}
a=sig(json.load(open("run4_raw_results.json"))); b=sig(recs)
print("repro records:", len(recs))
print("IDENTICAL bags:", a==b)
if a!=b:
    for k in sorted(set(a)|set(b)):
        if a.get(k)!=b.get(k):
            print(" differs mol_id", k, "run1 n=",len(a.get(k,[])), "run2 n=",len(b.get(k,[])))
# methanol alone, persistence of the error
m=requests.post(f"{BASE}/gloryx/jobs", data={"inputs":["CO"],"metabolism_phase":"phase_1_and_2"}, timeout=120).json()
mid=m["id"]; t0=time.time()
while time.time()-t0 < 2400:
    s2=requests.get(f"{BASE}/jobs/{mid}", timeout=60).json()
    if s2.get("status")=="completed": break
    time.sleep(20)
print("\nmethanol-alone job status:", s2.get("status"))
if s2.get("status")=="completed":
    mr=requests.get(f"{BASE}/jobs/{mid}/results?page=1", timeout=120).json().get("data",[])
    print("methanol records:", len(mr))
    for x in mr: print("  problems:", x.get("problems"), "| metabolite:", x.get("metabolite_smiles"))

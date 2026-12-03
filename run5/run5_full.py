"""Run 5 analysis: MetabolEx vs mechanism-established toxic species.
Same conventions as Runs 1/2/4."""
import csv, json, sys, glob
from math import comb
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
GOLD="/mnt/project-files/adme/deposit/metabotox-bench/run1/gold_set_structures_v0.1.csv"
RUN2="/mnt/project-files/adme/deposit/metabotox-bench/run2/run2_results_d2.csv"
RUN4="/mnt/project-files/adme/run4/run4_results.csv"
TAG=sys.argv[1] if len(sys.argv)>1 else "a"

def keys(smi):
    m=Chem.MolFromSmiles(smi or "")
    if m is None: return None,None
    k=Chem.MolToInchiKey(m) or ""
    return (k or None), (k.split("-")[0] if k else None)

rows=list(csv.DictReader(open(GOLD)))
r2={(r["drug_name"],r["toxic_species_name"]):r for r in csv.DictReader(open(RUN2))}
r4={(r["drug_name"],r["toxic_species_name"]):r for r in csv.DictReader(open(RUN4))}
store=json.load(open(f"run5_raw_{TAG}.json"))

LEVELS=[1,2,3]
out=[]
for i,row in enumerate(rows):
    tk,ts=keys(row["toxic_species_smiles"])
    k2=(row["drug_name"],row["toxic_species_name"])
    rec={"drug_name":row["drug_name"],"toxic_species_name":row["toxic_species_name"],
         "parent_is_toxic_species":r2[k2]["parent_is_toxic_species"],
         "toxic_inchikey":tk}
    for lvl in LEVELS:
        e=store.get(f"{i}|{lvl}")
        if not e or not e.get("ok"):
            rec[f"L{lvl}_status"]="tool_error"
            rec[f"L{lvl}_hit_full"]=None; rec[f"L{lvl}_hit_skeleton"]=None
            rec[f"L{lvl}_bag_size"]=0
            rec[f"L{lvl}_error"]=(e or {}).get("submit_error") or (e or {}).get("fetch_error") or "missing"
            continue
        bag={n.get("smiles") for n in e["nodes"] if n.get("smiles")} | {row["parent_smiles"]}
        pk=set(); ps=set()
        for s in bag:
            k,sk=keys(s)
            if k: pk.add(k); ps.add(sk)
        rec[f"L{lvl}_status"]="evaluated"
        rec[f"L{lvl}_hit_full"]= tk in pk
        rec[f"L{lvl}_hit_skeleton"]= ts in ps
        rec[f"L{lvl}_bag_size"]=len(bag)
        rec[f"L{lvl}_error"]=""
    rec["gloryx_rules_d2_hit_full"]=r2[k2]["gloryx_rules_hit_full"]
    rec["gloryx_deployed_hit_full"]=r4[k2]["gloryx_deployed_hit_full"]
    out.append(rec)

with open(f"run5_results_{TAG}.csv","w",newline="") as f:
    w=csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

print("=== SANITY GATES ===")
g=[o for o in out if o["drug_name"]=="Acetaminophen"][0]
for lvl in LEVELS:
    print(f" paracetamol -> NAPQI at L{lvl}:", "PASS" if g[f"L{lvl}_hit_full"] else
          ("FAIL" if g[f"L{lvl}_status"]=="evaluated" else "ERROR"))
ctrl=[o for o in out if o["parent_is_toxic_species"]=="True"]
for lvl in LEVELS:
    print(f" parent-driven controls at L{lvl}:",
          sum(1 for o in ctrl if o[f"L{lvl}_hit_full"]), "/", len(ctrl))

print("\n=== TOOL ERRORS (not misses) ===")
real=[o for o in out if o["parent_is_toxic_species"]=="False"]
for lvl in LEVELS:
    e=[o["drug_name"]+" -> "+o["toxic_species_name"]+" ("+str(o[f"L{lvl}_error"])+")"
       for o in real if o[f"L{lvl}_status"]!="evaluated"]
    print(f" L{lvl}: {len(e)}", ("; ".join(e)[:220] if e else ""))

print("\n=== COVERAGE (toxic species, excluding tool errors) ===")
for lvl in LEVELS:
    ev=[o for o in real if o[f"L{lvl}_status"]=="evaluated"]
    if not ev: print(f" L{lvl}: nothing evaluable"); continue
    h=sum(1 for o in ev if o[f"L{lvl}_hit_full"])
    hs=sum(1 for o in ev if o[f"L{lvl}_hit_skeleton"])
    print(f" MetabolEx L{lvl}: {h}/{len(ev)} = {100*h/len(ev):.1f}%  (skeleton {hs})  "
          f"mean candidate set {sum(o[f'L{lvl}_bag_size'] for o in ev)/len(ev):.1f}")

print("\n=== vs GLORYx, on the species MetabolEx could evaluate ===")
for lvl in LEVELS:
    ev=[o for o in real if o[f"L{lvl}_status"]=="evaluated"]
    if not ev: continue
    mx=sum(1 for o in ev if o[f"L{lvl}_hit_full"])
    gd=sum(1 for o in ev if o["gloryx_deployed_hit_full"]=="True")
    gr=sum(1 for o in ev if o["gloryx_rules_d2_hit_full"]=="True")
    print(f" n={len(ev)}  MetabolEx L{lvl} {mx}  | GLORYx deployed {gd}  | GLORYx rules d2 {gr}")
    a=[o for o in ev if o["gloryx_rules_d2_hit_full"]=="True" and not o[f"L{lvl}_hit_full"]]
    b=[o for o in ev if o[f"L{lvl}_hit_full"] and o["gloryx_rules_d2_hit_full"]!="True"]
    n=len(a)+len(b)
    p=(2*sum(comb(n,k) for k in range(0,min(len(a),len(b))+1))/2**n) if n else float('nan')
    print(f"   vs rules: discordant {len(a)} rules-only / {len(b)} MetabolEx-only, exact p={p:.5f}")

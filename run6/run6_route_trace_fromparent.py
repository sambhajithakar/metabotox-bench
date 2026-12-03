import importlib.util, os
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
ADME='/mnt/project-files/adme'
spec=importlib.util.spec_from_file_location("r2",os.path.join(ADME,"run2/run2_gloryx_rules_recall.py"))
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
rx,_=m.load_rules(os.path.join(ADME,"run2/gloryx_reactionrules.csv"))
def step(smi):
    mol=Chem.MolFromSmiles(smi)
    if mol is None: return {}
    molh=Chem.AddHs(mol); out={}
    for name,subset,prio,rxn in rx:
        try: ps=rxn.RunReactants((molh,))
        except Exception: continue
        for prods in ps:
            for p in prods:
                try:
                    p.UpdatePropertyCache(strict=False); Chem.SanitizeMol(p)
                    clean=Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RemoveHs(p)))
                except Exception: continue
                if clean is None: continue
                for f in Chem.GetMolFrags(clean,asMols=True):
                    k=m.inchikey_from_mol(f)
                    if k: out.setdefault(k,[Chem.MolToSmiles(f),set()])[1].add(f"{name} [{prio}]")
    return out

def routes(start,target,maxd=3,limit=4):
    tk=m.inchikey(target); res=[]
    def walk(smi,path,d):
        if len(res)>=limit: return
        g=step(smi)
        if tk in g:
            res.append(path+[(g[tk][0],sorted(g[tk][1]))]); return
        if d>=maxd: return
        for k,(s,rl) in g.items():
            if any(s==p[0] for p in path) or s==start: continue
            walk(s,path+[(s,sorted(rl))],d+1)
            if len(res)>=limit: return
    walk(start,[],1)
    return res

for label,start,tname,tsmi in [
  ("cyclophosphamide","O=P1(N(CCCl)CCCl)NCCCO1","acrolein","C=CC=O"),
  ("felbamate","NC(=O)OCC(COC(N)=O)c1ccccc1","atropaldehyde","C=C(C=O)c1ccccc1")]:
    print(f"\n### {label} -> {tname}  (shortest routes, <=3 steps)")
    for i,r in enumerate(routes(start,tsmi),1):
        print(f" route {i}:")
        for j,(s,rl) in enumerate(r,1):
            print(f"   step{j}: {s}   <- {'; '.join(rl)}")
# is aldophosphamide reachable from CPA at all within 3?
tk=m.inchikey("O=P(N(CCCl)CCCl)(N)OCCC=O")
bag,capped,g=m.enumerate_gloryx_rules("O=P1(N(CCCl)CCCl)NCCCO1",rx,3,20000)
print("\naldophosphamide in CPA depth-3 bag?",tk in bag,"bagsize",len(bag),"capped",capped)

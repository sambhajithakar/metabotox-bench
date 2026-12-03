import requests, mxclient as mx, time
BASE="https://metabolex.exscalate.eu"
for name,smi in [("benzene","c1ccccc1"),("methanol","CO"),("ethylene glycol","OCCO")]:
    uid,err=mx.submit(smi, 2)
    if not uid: print(f"{name}: submit failed {err}"); continue
    # long single wait, many retries
    got,a=mx.fetch(uid, wait=120, attempts=3)
    n=len(mx.nodes_of(got))
    # what does the server's own result page say?
    h=requests.get(f"{BASE}/build-graph?userid={uid}", timeout=60).text
    empty_state = "did not return any results" in h
    print(f"{name:16} uid={uid} nodes={n} attempts={a} table={'TABLE_DATA' in got} "
          f"page_says_empty={empty_state}", flush=True)
    time.sleep(2)

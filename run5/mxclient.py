"""Client for the MetabolEx / ProfhEX server (metabolex.exscalate.eu).
Plain form POST to /submit-smiles returns a 302 to /build-graph?userid=N;
results are then pushed over a WebSocket after POST /start-polling."""
import json, re, time, asyncio, requests, websockets

BASE="https://metabolex.exscalate.eu"
WS="wss://metabolex.exscalate.eu"
RXNS=["Dealkylation","Glucuronidation","GlutathioneConjugation","Hydrolysis",
      "Methylation","Oxidation","Reduction","Sulfonation"]
# the form no longer collects an email (hidden empty field, by the site owner's
# own note in the page source); 'name' is free text, so nothing identifying is sent.
SUBMITTER="research-benchmark"

def submit(smiles, level, rxns=RXNS, timeout=240):
    data=[("name",SUBMITTER),("email",""),("smiles",smiles),
          ("maximum_level",str(level)),("requestId","")]
    data+=[("reactions_to_apply",r) for r in rxns]
    r=requests.post(f"{BASE}/submit-smiles", data=data, timeout=timeout,
                    allow_redirects=False)
    if r.status_code!=302:
        return None, f"http_{r.status_code}"
    loc=r.headers.get("Location","")
    m=re.search(r"userid=(\d+)", loc)
    if not m: return None, f"no_userid:{loc[:60]}"
    return m.group(1), None

async def _collect(uid, wait):
    """One attempt: connect, subscribe, let the subscription register, then trigger
    the push. The server pushes once per /start-polling call, so if the subscribe has
    not registered server-side the frame is missed and never resent — hence the
    settle delay here and the retry loop in fetch()."""
    got={}
    async with websockets.connect(WS, open_timeout=60, close_timeout=10) as ws:
        await ws.send(json.dumps({"type": "subscribe", "requestId": uid}))
        await asyncio.sleep(1.5)                      # let the subscription register
        requests.post(f"{BASE}/start-polling", json={"userId": uid}, timeout=120)
        t0 = time.time()
        while time.time() - t0 < wait:
            try:
                msg = await asyncio.wait_for(ws.recv(), timeout=wait - (time.time() - t0))
            except asyncio.TimeoutError:
                break
            d = json.loads(msg)
            # strict: only our own requestId, never another submission's
            if d.get("requestId") not in (None, uid):
                continue
            el = d.get("elements") or {}
            if "GRAPH_DATA" in el: got["GRAPH_DATA"] = el["GRAPH_DATA"]
            if "TABLE_DATA" in el: got["TABLE_DATA"] = el["TABLE_DATA"]
            if "GRAPH_DATA" in got:                   # the graph is what we need
                break
    return got

def nodes_of(got):
    gd = (got or {}).get("GRAPH_DATA")
    if isinstance(gd, dict):  return gd.get("nodes") or []
    if isinstance(gd, list):  return gd
    return []

def classify(got):
    """Distinguish a genuine empty answer from a frame that never arrived.
    The server echoes the parent as a node for every substrate it actually
    processes, so a well-formed GRAPH_DATA with zero nodes is the server
    answering 'no network', while GRAPH_DATA None means we received nothing."""
    gd=(got or {}).get("GRAPH_DATA")
    if nodes_of(got):                      return "answered_with_network"
    if isinstance(gd, dict):               return "answered_empty_network"
    return "no_frame_received"

def fetch(uid, wait=60, attempts=4):
    """Retry the whole connect/subscribe/trigger cycle: a missed push is not resent.
    Returns (got, n_attempts). An empty graph after every attempt is reported as such
    and must NOT be read as a measured zero."""
    last={}
    for a in range(1, attempts+1):
        try:
            got = asyncio.run(_collect(uid, wait))
        except Exception:
            got = {}
        if nodes_of(got):
            return got, a
        last = got or last
        time.sleep(2)
    return last, attempts

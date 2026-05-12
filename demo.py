"""
demo.py  —  quick feature walkthrough for the Protein Interaction Network Analyzer
Run: python3 demo.py
"""

import json
import app as a

client = a.app.test_client()

SEP = "=" * 60

def header(title):
    print(f"\n{SEP}")
    print(f"  {title}")
    print(SEP)

def get(url):
    return client.get(url).get_json()

def post(url, payload):
    return client.post(url, json=payload).get_json()


# ── 1. Load dataset ───────────────────────────────────────────
header("1. LOAD DATASET — Protein-Ligand (ATPMurE / ATP)")
r = post("/api/load-dataset", {"name": "pen"})
print(f"  {r['message']}")
print(f"  Nodes : {r['nodes']}")
print(f"  Edges : {r['edges']}")


# ── 2. Network stats ──────────────────────────────────────────
header("2. NETWORK STATISTICS")
r = get("/api/network")
s = r["stats"]
print(f"  Nodes              : {s['nodes']}")
print(f"  Edges              : {s['edges']}")
print(f"  Density            : {s['density']}")
print(f"  Avg Degree         : {s['avg_degree']}")
print(f"  Connected Components: {s['connected_components']}")


# ── 3. Centrality — top 10 hubs ───────────────────────────────
header("3. CENTRALITY ANALYSIS — Top 10 Hub Residues")
r = get("/api/centrality")
print(f"  Hub threshold (degree): {r['hub_threshold']}")
print(f"\n  {'Residue':<20} {'Degree':>6} {'Betweenness':>12} {'PageRank':>10}")
print(f"  {'-'*20} {'-'*6} {'-'*12} {'-'*10}")
for p in r["proteins"][:10]:
    hub = " ★" if p["degree"] >= r["hub_threshold"] else ""
    print(f"  {p['protein']:<20} {p['degree']:>6} {p['betweenness_centrality']:>12} {p['pagerank']:>10}{hub}")


# ── 4. Shortest path ──────────────────────────────────────────
header("4. SHORTEST PATH — GLU_206 → UNK_519 (ligand ATP)")
r = get("/api/shortest-path?source=GLU_206&target=UNK_519")
if "error" in r:
    print(f"  Error: {r['error']}")
else:
    print(f"  Hops : {r['length']}")
    print(f"  Path : {' → '.join(r['path'])}")
    print()
    print(f"  {'Edge':<35} {'Weight':>8} {'Freq':>8} {'Dist (Å)':>10}")
    print(f"  {'-'*35} {'-'*8} {'-'*8} {'-'*10}")
    for e in r["edges"]:
        label = f"{e['from']} → {e['to']}"
        print(f"  {label:<35} {e['weight']:>8} {str(e['contact_freq']):>8} {str(e['mean_min_dist_ang']):>10}")


# ── 5. Community detection ────────────────────────────────────
header("5. COMMUNITY DETECTION — Louvain")
r = get("/api/communities?method=louvain")
print(f"  Method      : {r['method']}")
print(f"  Communities : {r['num_communities']}")
print(f"  Modularity  : {r['modularity']}")
print()
for c in r["communities"][:5]:
    print(f"  Module {c['id']+1:>2} ({c['size']:>3} residues) — {', '.join(c['proteins'][:6])}{'…' if c['size'] > 6 else ''}")


# ── 6. Switch dataset ─────────────────────────────────────────
header("6. SWITCH DATASET — Protein-Lipid (TSPAN / POPC)")
r = post("/api/load-dataset", {"name": "pl"})
print(f"  {r['message']}")
print(f"  Nodes : {r['nodes']}")
print(f"  Edges : {r['edges']}")
r = get("/api/centrality")
print(f"\n  Top 5 residues:")
for p in r["proteins"][:5]:
    print(f"    {p['protein']:<20}  degree={p['degree']}")


# ── Done ──────────────────────────────────────────────────────
print(f"\n{SEP}")
print("  Demo complete. Run  python3 app.py  to open the web app.")
print(f"{SEP}\n")

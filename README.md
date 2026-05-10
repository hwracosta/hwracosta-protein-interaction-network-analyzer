# Protein Interaction Network Analyzer

A web-based tool for visualizing and analyzing molecular interaction networks extracted from MD simulations.

## Features
- Interactive network graph (zoom, pan, click nodes)
- Node coloring by type (protein, lipid, ligand, cofactor, carbohydrate), community, degree, or PageRank
- Centrality analysis — ranks residues by degree, betweenness, closeness, and PageRank; flags hub nodes
- Shortest path finder — finds the route between any two residues
- Community detection — groups residues into functional modules (Louvain or Girvan-Newman)

## Datasets
Three real MD simulation networks are bundled:
- **Protein-Ligand** — ATPMurE / ATP (511 nodes, 4,214 edges)
- **Protein-Lipid** — TSPAN / POPC (559 nodes, 10,351 edges)
- **Protein-Carbohydrate** — backbone network (filtered, 1,346 nodes)

You can also upload your own nodes + edges CSV files.

## Setup

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
python3 app.py
```

Open [http://localhost:5050](http://localhost:5050) in your browser.

## Data Format
To upload a custom network, provide two CSVs:

**nodes.csv**
```
node_label,resname,resid,node_type,n_heavy_atoms
GLU_206,GLU,206,protein,9
```

**edges.csv**
```
source,target,weight,contact_freq,mean_min_dist_ang,n_contact_frames
GLU_206,MG_520,0.545,1.0,1.83,1001
```

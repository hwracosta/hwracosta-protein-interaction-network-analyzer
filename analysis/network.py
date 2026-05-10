from __future__ import annotations
import networkx as nx
import pandas as pd
import io
from typing import Optional

PROTEIN_AA = {
    'ALA','ARG','ASH','ASN','ASP','CSER','CYS','GLN','GLU','GLY',
    'HIS','ILE','LEU','LYN','LYS','MET','NGLN','NLN','NSER','PHE',
    'PRO','SER','THR','TRP','TYR','VAL',
}
CARB_RESNAMES = {'0LB','0YB','0fA','2MA','4YB','UYB','VMB'}
LIPID_RESNAMES = {'POPC','POPE','POPG','POPS','CHOL'}
LIGAND_RESNAMES = {'UNK','ATP','ADP','AMP','GTP','GDP','NAD','FAD','HEM'}
COFACTOR_RESNAMES = {'MG','ZN','CA','FE','MN','CU','NA','K','CL'}


def _guess_node_type(resname: str) -> str:
    if resname in PROTEIN_AA:
        return 'protein'
    if resname in CARB_RESNAMES:
        return 'carbohydrate'
    if resname in LIPID_RESNAMES:
        return 'lipid'
    if resname in COFACTOR_RESNAMES:
        return 'cofactor'
    if resname in LIGAND_RESNAMES:
        return 'ligand'
    return 'other'


def build_graph_from_pair(nodes_content: str, edges_content: str) -> nx.Graph:
    """Build graph from two-file MD format (nodes CSV + edges CSV)."""
    nodes_df = pd.read_csv(io.StringIO(nodes_content))
    nodes_df.columns = [c.strip().lower() for c in nodes_df.columns]

    edges_df = pd.read_csv(io.StringIO(edges_content))
    edges_df.columns = [c.strip().lower() for c in edges_df.columns]

    label_col = 'node_label' if 'node_label' in nodes_df.columns else nodes_df.columns[0]

    G = nx.Graph()

    for _, row in nodes_df.iterrows():
        label = str(row[label_col]).strip()
        resname = str(row.get('resname', '')).strip()
        node_type = str(row.get('node_type', _guess_node_type(resname))).strip()
        attrs = {
            'resname': resname,
            'resid': row.get('resid', ''),
            'node_type': node_type,
            'n_heavy_atoms': row.get('n_heavy_atoms', ''),
            'chain': row.get('chain', ''),
        }
        G.add_node(label, **attrs)

    for _, row in edges_df.iterrows():
        src = str(row.get('source', '')).strip()
        tgt = str(row.get('target', '')).strip()
        if not src or not tgt:
            continue
        weight = float(row['weight']) if 'weight' in edges_df.columns and str(row['weight']) not in ('', 'nan') else 1.0
        attrs = {
            'weight': weight,
            'contact_freq': row.get('contact_freq', ''),
            'mean_min_dist_ang': row.get('mean_min_dist_ang', ''),
            'n_contact_frames': row.get('n_contact_frames', ''),
            'edge_type': row.get('type', 'contact'),
        }
        if src in G and tgt in G:
            G.add_edge(src, tgt, **attrs)

    return G


def build_graph_from_tsv(tsv_content: str) -> nx.Graph:
    """Build graph from simple TSV format: protein_a, protein_b, score."""
    df = pd.read_csv(io.StringIO(tsv_content), sep='\t')
    df.columns = [c.strip().lower() for c in df.columns]

    if not {'protein_a', 'protein_b'}.issubset(df.columns):
        raise ValueError(f"TSV must have columns: protein_a, protein_b (and optionally score). Got: {list(df.columns)}")

    G = nx.Graph()
    for _, row in df.iterrows():
        a, b = str(row['protein_a']).strip(), str(row['protein_b']).strip()
        weight = float(row['score']) / 1000.0 if 'score' in df.columns else 1.0
        for p in (a, b):
            if p not in G:
                G.add_node(p, resname=p, resid='', node_type='protein', n_heavy_atoms='', chain='')
        G.add_edge(a, b, weight=weight, contact_freq='', mean_min_dist_ang='',
                   n_contact_frames='', edge_type='interaction')
    return G


def build_graph(tsv_content: str) -> nx.Graph:
    return build_graph_from_tsv(tsv_content)


def graph_to_cytoscape(
    G: nx.Graph,
    centrality: Optional[dict] = None,
    communities: Optional[list] = None,
) -> list:
    node_community = {}
    if communities:
        for i, community in enumerate(communities):
            for node in community:
                node_community[node] = i

    elements = []
    for node, attrs in G.nodes(data=True):
        data = {
            'id': node,
            'label': node,
            'degree': G.degree(node),
            'centrality': round(centrality.get(node, 0), 6) if centrality else 0,
            'community': node_community.get(node, 0),
            'node_type': attrs.get('node_type', 'protein'),
            'resname': attrs.get('resname', node),
            'resid': attrs.get('resid', ''),
            'n_heavy_atoms': attrs.get('n_heavy_atoms', ''),
            'chain': attrs.get('chain', ''),
        }
        elements.append({'data': data})

    for u, v, attrs in G.edges(data=True):
        elements.append({
            'data': {
                'id': f'{u}--{v}',
                'source': u,
                'target': v,
                'weight': round(float(attrs.get('weight', 1.0)), 4),
                'contact_freq': attrs.get('contact_freq', ''),
                'mean_min_dist_ang': attrs.get('mean_min_dist_ang', ''),
                'n_contact_frames': attrs.get('n_contact_frames', ''),
                'edge_type': attrs.get('edge_type', 'contact'),
            }
        })

    return elements

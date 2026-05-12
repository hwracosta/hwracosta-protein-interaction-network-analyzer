"""
analysis/converter.py
Extracts a residue interaction network from MD simulation files (.pdb + .xtc).

Validated against original pen_extract.py outputs to produce identical CSVs.
All four discrepancies found by diffing original CSVs are fixed here:

  FIX 1 — Node labels are always RESNAME_RESID, never include segid.
           Original pen_extract.py uses make_node_label(resname, resid) with
           no segid. Adding segid would produce labels that don't match originals.

  FIX 2 — Node selection is protein + auto-detected non-protein non-solvent.
           NOT "all non-solvent". The original scripts explicitly select:
             pen: protein + resname UNK + resname MG
             pl:  protein + resname POPC
           We auto-detect which non-solvent non-protein resnames are present
           and include them, which reproduces this behaviour for any system.

  FIX 3 — prot_resids (used for adjacency skip) must contain ONLY protein
           amino-acid residues (checked against PROTEIN_AA), not everything
           that is not solvent/ligand/cofactor.

  FIX 4 — SOLVENT_RESNAMES expanded to cover CHARMM36 conventions found in
           the actual PDB files: TP3, Cl-, K+, etc.
"""

from __future__ import annotations

import io
import warnings
import pathlib
import numpy as np
import pandas as pd
import networkx as nx

warnings.filterwarnings("ignore")

try:
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import capped_distance
except ImportError:
    raise ImportError("MDAnalysis is required: pip install MDAnalysis")


# ── Constants ─────────────────────────────────────────────────────────────────

DEFAULT_CUTOFF_ANG  = 6.5
DEFAULT_MIN_FREQ    = 0.10
DEFAULT_STRIDE      = 1

# Water models and bulk ions — excluded from the network entirely.
# Covers AMBER, CHARMM, GROMACS, and CHARMM36 explicit-charge naming.
SOLVENT_RESNAMES = {
    # Water variants
    "TIP3", "TP3", "TIP", "TIP4", "TIP5",
    "WAT", "HOH", "SPC", "SPCE",
    # CHARMM ion names
    "SOD", "CLA", "POT", "CAL", "ZN2",
    # Generic / AMBER names
    "NA", "CL", "K",
    # CHARMM36 explicit-charge names (written with symbols in PDB)
    "Cl-", "K+", "Na+", "Ca2+",
}

# All protein amino-acid residue names including protonation/disulfide variants.
# This set is the authoritative list for:
#   (a) classifying a residue as node_type="protein"
#   (b) building prot_resids for the adjacency-skip filter
PROTEIN_AA = {
    "ALA", "ARG", "ASH", "ASN", "ASP",
    "CSER", "CYS", "CYX",
    "GLN", "GLU", "GLY",
    "HIS", "HID", "HIE", "HIP",
    "HSD", "HSE", "HSP",
    "ILE", "LEU", "LYN", "LYS", "MET",
    "NGLN", "NLN", "NSER",
    "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

CARB_RESNAMES     = {"0LB", "0YB", "0fA", "2MA", "4YB", "UYB", "VMB"}
LIPID_RESNAMES    = {"POPC", "POPE", "POPG", "POPS", "CHOL"}
COFACTOR_RESNAMES = {"MG", "ZN", "FE", "MN", "CU"}
LIGAND_RESNAMES   = {"UNK", "ATP", "ADP", "AMP", "GTP", "GDP", "NAD", "FAD", "HEM"}


# ── Helpers ───────────────────────────────────────────────────────────────────

def _make_label(resname: str, resid: int) -> str:
    """
    FIX 1: Always RESNAME_RESID — no segid appended.
    Matches pen_extract.py's make_node_label() exactly.
    """
    return f"{resname}_{resid}"


def _node_type(resname: str) -> str:
    r = resname.upper()
    if r in PROTEIN_AA:        return "protein"
    if r in CARB_RESNAMES:     return "carbohydrate"
    if r in LIPID_RESNAMES:    return "lipid"
    if r in COFACTOR_RESNAMES: return "cofactor"
    if r in LIGAND_RESNAMES:   return "ligand"
    return "other"


def _get_heavy(ag):
    heavy = ag.select_atoms("not name H* and not name [0-9]H*")
    return heavy if len(heavy) > 0 else ag


# ── Step 1 — Load Universe ────────────────────────────────────────────────────

def _build_universe(pdb_path: str, xtc_path: str | None) -> mda.Universe:
    if xtc_path:
        return mda.Universe(pdb_path, xtc_path)
    return mda.Universe(pdb_path)


# ── Step 2 — Build node list ──────────────────────────────────────────────────

def _build_node_list(u: mda.Universe) -> tuple[list, dict]:
    """
    FIX 2: Select protein residues + any non-protein non-solvent residues
    that actually appear in the system (auto-detection).

    This reproduces the original scripts' explicit selections:
      pen PDB  →  protein + UNK + MG    (auto-detected from file)
      pl  PDB  →  protein + POPC        (auto-detected from file)
      pc  PDB  →  protein + carbs       (auto-detected from file)

    Labels are always RESNAME_RESID (no segid) per FIX 1.
    """
    # Protein residues
    prot_residues = list(u.select_atoms("protein").residues)
    prot_resids_set = {res.resid for res in prot_residues}

    # All non-solvent non-protein residues present in the file
    exclude   = " or ".join(f"resname {r}" for r in SOLVENT_RESNAMES)
    all_nonsolvent = u.select_atoms(f"not ({exclude}) and not protein").residues
    extra_residues = list(all_nonsolvent)

    all_residues = prot_residues + extra_residues

    label_to_res: dict = {}
    seen_labels:  set  = set()
    for res in all_residues:
        label = _make_label(res.resname, res.resid)
        if label in seen_labels:
            # Duplicate resid (rare) — append resindex to force uniqueness
            label = f"{res.resname}_{res.resid}_{res.resindex}"
        seen_labels.add(label)
        label_to_res[label] = res

    return all_residues, label_to_res


# ── Step 3 — Trajectory analysis (vectorized) ─────────────────────────────────

def _should_skip_pair(res_i, res_j, prot_resids: set) -> bool:
    """Skip self-pairs and sequentially adjacent protein-protein pairs."""
    if res_i.resid == res_j.resid and res_i.resname == res_j.resname:
        return True
    both_protein = (res_i.resid in prot_resids) and (res_j.resid in prot_resids)
    if both_protein and abs(res_i.resid - res_j.resid) <= 1:
        return True
    return False


def _run_analysis(
    u: mda.Universe,
    all_residues: list,
    cutoff: float,
    stride: int,
    progress_cb=None,
) -> tuple[dict, dict, int, set]:
    """
    Scan trajectory and accumulate per-pair contact counts and distance sums.
    Uses vectorized numpy reduceat — no Python loop over individual atom pairs.

    FIX 3: prot_resids built from PROTEIN_AA membership, not from
    NON_SOLVENT_EXCLUSIONS, to exactly match pen_extract.py's logic.
    """
    n_residues = len(all_residues)

    # Build heavy-atom global index array and fast local→residue lookup
    heavy_global: list[int] = []
    atom_to_res:  dict[int, int] = {}
    for res_idx, res in enumerate(all_residues):
        for atom in _get_heavy(res.atoms):
            heavy_global.append(atom.index)
            atom_to_res[atom.index] = res_idx

    heavy_idx_arr = np.array(heavy_global, dtype=np.int64)
    n_heavy       = len(heavy_idx_arr)

    local_to_res = np.array(
        [atom_to_res[heavy_idx_arr[i]] for i in range(n_heavy)],
        dtype=np.int32,
    )

    # FIX 3: prot_resids contains ONLY true protein amino-acid residues
    prot_resids = {
        res.resid for res in all_residues
        if res.resname.upper() in PROTEIN_AA
    }

    contact_count: dict[int, int]   = {}
    dist_sum:      dict[int, float] = {}
    n_frames = 0
    frames   = u.trajectory[::stride]
    total    = len(frames)

    for ts in frames:
        n_frames += 1

        if progress_cb:
            progress_cb(int(n_frames / total * 100))

        heavy_pos = u.atoms.positions[heavy_idx_arr]
        box       = ts.dimensions

        pairs, dists = capped_distance(
            heavy_pos, heavy_pos,
            cutoff,
            box=box,
            return_distances=True,
        )

        if len(pairs) == 0:
            continue

        # Upper triangle only
        mask = pairs[:, 0] < pairs[:, 1]
        p, d = pairs[mask], dists[mask]
        if len(p) == 0:
            continue

        # Map local atom indices → residue indices
        ri = local_to_res[p[:, 0]]
        rj = local_to_res[p[:, 1]]

        # Remove intra-residue pairs
        diff = ri != rj
        ri, rj, d = ri[diff], rj[diff], d[diff]
        if len(ri) == 0:
            continue

        # Canonical order ri <= rj
        swap     = ri > rj
        ri_final = np.where(swap, rj, ri)
        rj_final = np.where(swap, ri, rj)

        # Encode pair as single int64 key
        keys = ri_final.astype(np.int64) * n_residues + rj_final.astype(np.int64)

        # Per-frame min distance per pair via reduceat
        sort_idx     = np.argsort(keys, kind="stable")
        sorted_keys  = keys[sort_idx]
        sorted_dists = d[sort_idx]
        unique_keys, first_idx = np.unique(sorted_keys, return_index=True)
        group_min = np.minimum.reduceat(sorted_dists, first_idx)

        # Accumulate into running sums (avoids storing per-frame distance lists)
        for key, min_d in zip(unique_keys.tolist(), group_min.tolist()):
            contact_count[key] = contact_count.get(key, 0) + 1
            dist_sum[key]      = dist_sum.get(key, 0.0) + min_d

    return contact_count, dist_sum, n_frames, prot_resids


# ── Step 4 — Build NetworkX graph ─────────────────────────────────────────────

def _build_graph(
    all_residues: list,
    label_to_res: dict,
    contact_count: dict,
    dist_sum: dict,
    prot_resids: set,
    n_residues: int,
    n_frames: int,
    min_freq: float,
) -> tuple[nx.Graph, dict]:
    """
    Decode int keys, apply filters, compute weights, build graph.
    weight = contact_freq / mean_min_dist  (pen_extract.py formula)
    """
    G = nx.Graph()

    for label, res in label_to_res.items():
        G.add_node(
            label,
            resname=res.resname,
            resid=int(res.resid),
            node_type=_node_type(res.resname),
            n_heavy_atoms=len(_get_heavy(res.atoms)),
        )

    stats = {"edges_added": 0, "skipped_adjacent": 0, "skipped_low_freq": 0}

    for key, cnt in contact_count.items():
        ri = int(key // n_residues)
        rj = int(key % n_residues)

        res_i = all_residues[ri]
        res_j = all_residues[rj]

        if _should_skip_pair(res_i, res_j, prot_resids):
            stats["skipped_adjacent"] += 1
            continue

        freq = cnt / n_frames
        if freq < min_freq:
            stats["skipped_low_freq"] += 1
            continue

        mean_dist = dist_sum[key] / cnt
        weight    = freq / mean_dist

        # FIX 1 applied here too — labels never include segid
        label_i = _make_label(res_i.resname, res_i.resid)
        label_j = _make_label(res_j.resname, res_j.resid)

        G.add_edge(
            label_i, label_j,
            weight=round(weight, 6),
            contact_freq=round(freq, 4),
            mean_min_dist_ang=round(mean_dist, 4),
            n_contact_frames=cnt,
        )
        stats["edges_added"] += 1

    return G, stats


# ── Step 5 — Serialise ────────────────────────────────────────────────────────

def _graph_to_csv(G: nx.Graph) -> tuple[str, str]:
    """
    Exact column order matching original extraction outputs:
      nodes: node_label, resname, resid, node_type, n_heavy_atoms
      edges: source, target, weight, contact_freq, mean_min_dist_ang, n_contact_frames
    """
    node_rows = [
        {
            "node_label":    node,
            "resname":       d.get("resname", ""),
            "resid":         d.get("resid", ""),
            "node_type":     d.get("node_type", "other"),
            "n_heavy_atoms": d.get("n_heavy_atoms", ""),
        }
        for node, d in G.nodes(data=True)
    ]
    nodes_csv = pd.DataFrame(
        node_rows,
        columns=["node_label", "resname", "resid", "node_type", "n_heavy_atoms"],
    ).to_csv(index=False)

    edge_rows = [
        {
            "source":            u,
            "target":            v,
            "weight":            d.get("weight", ""),
            "contact_freq":      d.get("contact_freq", ""),
            "mean_min_dist_ang": d.get("mean_min_dist_ang", ""),
            "n_contact_frames":  d.get("n_contact_frames", ""),
        }
        for u, v, d in G.edges(data=True)
    ]
    if edge_rows:
        edges_df = pd.DataFrame(
            edge_rows,
            columns=["source", "target", "weight", "contact_freq",
                     "mean_min_dist_ang", "n_contact_frames"],
        ).sort_values("weight", ascending=False)
    else:
        edges_df = pd.DataFrame(
            columns=["source", "target", "weight", "contact_freq",
                     "mean_min_dist_ang", "n_contact_frames"]
        )
    return nodes_csv, edges_df.to_csv(index=False)


def _graph_to_graphml(G: nx.Graph) -> str:
    buf = io.BytesIO()
    nx.write_graphml(G, buf)
    return buf.getvalue().decode("utf-8")


# ── Public API ────────────────────────────────────────────────────────────────

def extract_network(
    pdb_path: str | pathlib.Path,
    xtc_path: str | pathlib.Path | None = None,
    cutoff_ang: float       = DEFAULT_CUTOFF_ANG,
    min_contact_freq: float = DEFAULT_MIN_FREQ,
    stride: int             = DEFAULT_STRIDE,
    progress_cb             = None,
) -> tuple[str, str, str, dict]:
    """
    Extract a residue interaction network from PDB (+XTC) files.

    progress_cb receives a single integer 0-100 each frame.
    Returns nodes_csv, edges_csv, graphml_str, summary.
    """
    pdb_path = str(pdb_path)
    xtc_path = str(xtc_path) if xtc_path else None

    u = _build_universe(pdb_path, xtc_path)
    all_residues, label_to_res = _build_node_list(u)

    if not all_residues:
        raise ValueError(
            "No residues found after excluding solvent. "
            "Check that the PDB contains protein/ligand/lipid atoms."
        )

    contact_count, dist_sum, n_frames, prot_resids = _run_analysis(
        u, all_residues, cutoff_ang, stride, progress_cb
    )

    # Release file handles before temp-dir cleanup (critical on Windows)
    u.trajectory.close()
    del u

    if n_frames == 0:
        raise ValueError("No frames were processed. Check your XTC file.")

    n_res = len(all_residues)
    G, edge_stats = _build_graph(
        all_residues, label_to_res,
        contact_count, dist_sum,
        prot_resids, n_res,
        n_frames, min_contact_freq,
    )

    nodes_csv, edges_csv = _graph_to_csv(G)
    graphml_str          = _graph_to_graphml(G)

    type_counts: dict = {}
    for _, data in G.nodes(data=True):
        t = data.get("node_type", "other")
        type_counts[t] = type_counts.get(t, 0) + 1

    summary = {
        "n_nodes":          G.number_of_nodes(),
        "n_edges":          G.number_of_edges(),
        "n_frames":         n_frames,
        "cutoff_ang":       cutoff_ang,
        "min_contact_freq": min_contact_freq,
        "stride":           stride,
        **edge_stats,
        **{f"n_{k}": v for k, v in type_counts.items()},
    }

    return nodes_csv, edges_csv, graphml_str, summary
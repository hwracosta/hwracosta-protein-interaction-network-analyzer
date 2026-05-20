import os
import uuid
import pathlib
import tempfile
import threading
from flask import Flask, render_template, request, jsonify
from analysis.network import build_graph_from_pair, build_graph_from_tsv, graph_to_cytoscape
from analysis.centrality import compute_all
from analysis.paths import shortest_path
from analysis.community import detect_communities
from analysis.converter import extract_network

app = Flask(__name__)
app.secret_key = os.urandom(24)

DATA_DIR     = pathlib.Path(__file__).parent / 'data'
NETWORKS_DIR = pathlib.Path(__file__).parent / 'New Networks'
NETWORKS_DIR.mkdir(exist_ok=True)

DATASETS = {
    'pen': {
        'label': 'Protein-Ligand (ATPMurE / ATP)',
        'nodes': DATA_DIR / 'pen_nodes.csv',
        'edges': DATA_DIR / 'pen_edges.csv',
    },
    'pl': {
        'label': 'Protein-Lipid (TSPAN / POPC)',
        'nodes': DATA_DIR / 'pl_nodes.csv',
        'edges': DATA_DIR / 'pl_edges.csv',
    },
    'pc': {
        'label': 'Protein-Carbohydrate (backbone)',
        'nodes': DATA_DIR / 'pc_filtered_nodes.csv',
        'edges': DATA_DIR / 'pc_filtered_edges.csv',
    },
    'sample': {
        'label': 'Sample PPI (demo)',
        'tsv': DATA_DIR / 'sample_ppi.tsv',
    },
}

_graph_store: dict = {}

# ── Conversion job store ──────────────────────────────────────────────────────
# Each job: { status, progress, message, result, error }
_jobs: dict = {}
_jobs_lock  = threading.Lock()


def _set_job(job_id: str, **kwargs):
    with _jobs_lock:
        if job_id not in _jobs:
            _jobs[job_id] = {}
        _jobs[job_id].update(kwargs)


def _get_job(job_id: str) -> dict:
    with _jobs_lock:
        return dict(_jobs.get(job_id, {}))


# ── Graph helpers ─────────────────────────────────────────────────────────────

def _get_graph():
    if 'graph' in _graph_store:
        return _graph_store['graph']
    _load_dataset_by_name('pen')
    return _graph_store['graph']


def _load_dataset_by_name(name: str):
    if name not in DATASETS:
        raise ValueError(f'Unknown dataset: {name}')
    ds = DATASETS[name]
    if 'tsv' in ds:
        G = build_graph_from_tsv(ds['tsv'].read_text())
    else:
        G = build_graph_from_pair(
            ds['nodes'].read_text(),
            ds['edges'].read_text(),
        )
    _graph_store['graph']   = G
    _graph_store['dataset'] = name


# ── Existing routes ───────────────────────────────────────────────────────────

@app.route('/')
def index():
    return render_template('index.html', datasets={k: v['label'] for k, v in DATASETS.items()})


@app.route('/api/load-dataset', methods=['POST'])
def load_dataset():
    name = request.json.get('name', 'pen') if request.is_json else request.form.get('name', 'pen')
    try:
        _load_dataset_by_name(name)
        G = _graph_store['graph']
        return jsonify({
            'message': f'Loaded: {DATASETS[name]["label"]}',
            'nodes':   G.number_of_nodes(),
            'edges':   G.number_of_edges(),
            'dataset': name,
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 400


@app.route('/api/upload-pair', methods=['POST'])
def upload_pair():
    if 'nodes' not in request.files or 'edges' not in request.files:
        return jsonify({'error': 'Provide both nodes and edges files'}), 400
    try:
        nodes_content = request.files['nodes'].read().decode('utf-8')
        edges_content = request.files['edges'].read().decode('utf-8')
        G = build_graph_from_pair(nodes_content, edges_content)
        _graph_store['graph']   = G
        _graph_store['dataset'] = 'custom'
        return jsonify({'message': 'Custom network loaded',
                        'nodes': G.number_of_nodes(), 'edges': G.number_of_edges()})
    except Exception as e:
        return jsonify({'error': str(e)}), 400


@app.route('/api/upload', methods=['POST'])
def upload():
    if 'file' not in request.files:
        return jsonify({'error': 'No file provided'}), 400
    try:
        content = request.files['file'].read().decode('utf-8')
        G = build_graph_from_tsv(content)
        _graph_store['graph']   = G
        _graph_store['dataset'] = 'custom'
        return jsonify({'message': 'Network loaded',
                        'nodes': G.number_of_nodes(), 'edges': G.number_of_edges()})
    except Exception as e:
        return jsonify({'error': str(e)}), 400


@app.route('/api/network')
def network():
    try:
        G               = _get_graph()
        centrality_data = compute_all(G)
        pagerank        = centrality_data['pagerank']
        communities_data = detect_communities(G)
        community_lists  = [c['proteins'] for c in communities_data['communities']]
        elements        = graph_to_cytoscape(G, centrality=pagerank, communities=community_lists)
        import networkx as nx
        return jsonify({
            'elements': elements,
            'stats': {
                'nodes':               G.number_of_nodes(),
                'edges':               G.number_of_edges(),
                'density':             round(nx.density(G), 6),
                'avg_degree':          round(sum(d for _, d in G.degree()) / G.number_of_nodes(), 2),
                'connected_components': nx.number_connected_components(G),
            },
            'dataset': _graph_store.get('dataset', ''),
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/centrality')
def centrality():
    try:
        G    = _get_graph()
        data = compute_all(G)
        return jsonify({'proteins': data['proteins'], 'hub_threshold': data['hub_threshold']})
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/shortest-path')
def path():
    source = request.args.get('source', '').strip()
    target = request.args.get('target', '').strip()
    if not source or not target:
        return jsonify({'error': 'source and target are required'}), 400
    try:
        G        = _get_graph()
        node_map = {n.upper(): n for n in G.nodes()}
        source   = node_map.get(source.upper(), source)
        target   = node_map.get(target.upper(), target)
        return jsonify(shortest_path(G, source, target))
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/communities')
def communities():
    method = request.args.get('method', 'louvain')
    try:
        G = _get_graph()
        return jsonify(detect_communities(G, method=method))
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/proteins')
def proteins():
    try:
        G = _get_graph()
        return jsonify({'proteins': sorted(G.nodes())})
    except Exception as e:
        return jsonify({'error': str(e)}), 500


# ── Convert routes ────────────────────────────────────────────────────────────

def _run_conversion_job(job_id: str, pdb_path: str, xtc_path: str,
                         safe_name: str, net_dir: pathlib.Path):
    """
    Runs in a background thread. Updates _jobs[job_id] with progress (0-100),
    then writes CSVs/GraphML and loads the graph on completion.
    """
    def on_progress(pct: int):
        _set_job(job_id, progress=pct,
                 message=f"Analysing trajectory… {pct}%")

    try:
        _set_job(job_id, status='running', progress=0,
                 message='Loading topology and trajectory…')

        nodes_csv, edges_csv, graphml_str, summary = extract_network(
            pdb_path, xtc_path,
            cutoff_ang=6.5,
            min_contact_freq=0.10,
            stride=1,
            progress_cb=on_progress,
        )

        _set_job(job_id, progress=100, message='Saving files…')

        # Save CSVs → New Networks/<name>/
        net_dir.mkdir(parents=True, exist_ok=True)
        (net_dir / f'{safe_name}_nodes.csv').write_text(nodes_csv)
        (net_dir / f'{safe_name}_edges.csv').write_text(edges_csv)

        # Save GraphML → data/
        (DATA_DIR / f'{safe_name}_network.graphml').write_text(graphml_str, encoding='utf-8')

        # Load into graph store
        G = build_graph_from_pair(nodes_csv, edges_csv)
        _graph_store['graph']   = G
        _graph_store['dataset'] = safe_name

        _set_job(job_id,
                 status='done',
                 progress=100,
                 message='Conversion complete.',
                 result={
                     'network_name': safe_name,
                     'nodes_file':   str(net_dir / f'{safe_name}_nodes.csv'),
                     'edges_file':   str(net_dir / f'{safe_name}_edges.csv'),
                     'graphml_file': str(DATA_DIR / f'{safe_name}_network.graphml'),
                     'summary':      summary,
                     'nodes':        summary['n_nodes'],
                     'edges':        summary['n_edges'],
                 })

    except Exception as e:
        _set_job(job_id, status='error', message=str(e))


@app.route('/api/convert', methods=['POST'])
def convert_network():
    """
    Starts conversion in a background thread and immediately returns a job_id.
    Poll /api/convert/status/<job_id> for progress updates.
    """
    if 'pdb' not in request.files or 'xtc' not in request.files:
        return jsonify({'error': 'Both a .pdb and a .xtc file are required.'}), 400

    network_name = request.form.get('network_name', '').strip() or 'Network'
    safe_name    = "".join(
        c if c.isalnum() or c in " _-" else "_" for c in network_name
    ).strip()
    net_dir  = NETWORKS_DIR / safe_name
    job_id   = str(uuid.uuid4())

    # Save uploads to a persistent temp directory (thread will read from here)
    tmp_dir  = pathlib.Path(tempfile.mkdtemp())
    pdb_path = str(tmp_dir / 'input.pdb')
    xtc_path = str(tmp_dir / 'input.xtc')
    request.files['pdb'].save(pdb_path)
    request.files['xtc'].save(xtc_path)

    _set_job(job_id, status='queued', progress=0, message='Job queued.')

    t = threading.Thread(
        target=_run_conversion_job,
        args=(job_id, pdb_path, xtc_path, safe_name, net_dir),
        daemon=True,
    )
    t.start()

    return jsonify({'job_id': job_id})


@app.route('/api/convert/status/<job_id>')
def convert_status(job_id: str):
    """Poll this endpoint to get conversion progress."""
    job = _get_job(job_id)
    if not job:
        return jsonify({'error': 'Job not found.'}), 404
    return jsonify(job)


@app.route('/api/saved-networks')
def saved_networks():
    nets = []
    if NETWORKS_DIR.exists():
        for folder in sorted(NETWORKS_DIR.iterdir()):
            if folder.is_dir():
                nets.append({
                    'name':  folder.name,
                    'files': [f.name for f in folder.glob('*.csv')],
                })
    return jsonify({'networks': nets})


@app.route('/api/load-saved-network', methods=['POST'])
def load_saved_network():
    name    = request.json.get('name', '').strip()
    net_dir = NETWORKS_DIR / name
    if not net_dir.exists():
        return jsonify({'error': f'Network "{name}" not found.'}), 404

    nodes_files = list(net_dir.glob('*_nodes.csv'))
    edges_files = list(net_dir.glob('*_edges.csv'))
    if not nodes_files or not edges_files:
        return jsonify({'error': 'Missing nodes or edges CSV.'}), 400

    G = build_graph_from_pair(nodes_files[0].read_text(), edges_files[0].read_text())
    _graph_store['graph']   = G
    _graph_store['dataset'] = name

    return jsonify({'message': f'Loaded: {name}',
                    'nodes': G.number_of_nodes(), 'edges': G.number_of_edges()})


if __name__ == '__main__':
    port = int(os.environ.get('PORT', 5050))
    app.run(debug=False, host='0.0.0.0', port=port)
import os
import pathlib
from flask import Flask, render_template, request, jsonify
from analysis.network import build_graph_from_pair, build_graph_from_tsv, graph_to_cytoscape
from analysis.centrality import compute_all
from analysis.paths import shortest_path
from analysis.community import detect_communities

app = Flask(__name__)
app.secret_key = os.urandom(24)

DATA_DIR = pathlib.Path(__file__).parent / 'data'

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


def _get_graph():
    if 'graph' in _graph_store:
        return _graph_store['graph']
    # default to protein-ligand dataset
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
    _graph_store['graph'] = G
    _graph_store['dataset'] = name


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
            'nodes': G.number_of_nodes(),
            'edges': G.number_of_edges(),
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
        _graph_store['graph'] = G
        _graph_store['dataset'] = 'custom'
        return jsonify({
            'message': 'Custom network loaded',
            'nodes': G.number_of_nodes(),
            'edges': G.number_of_edges(),
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 400


@app.route('/api/upload', methods=['POST'])
def upload():
    if 'file' not in request.files:
        return jsonify({'error': 'No file provided'}), 400
    try:
        content = request.files['file'].read().decode('utf-8')
        G = build_graph_from_tsv(content)
        _graph_store['graph'] = G
        _graph_store['dataset'] = 'custom'
        return jsonify({
            'message': 'Network loaded',
            'nodes': G.number_of_nodes(),
            'edges': G.number_of_edges(),
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 400


@app.route('/api/network')
def network():
    try:
        G = _get_graph()
        centrality_data = compute_all(G)
        pagerank = centrality_data['pagerank']
        communities_data = detect_communities(G)
        community_lists = [c['proteins'] for c in communities_data['communities']]
        elements = graph_to_cytoscape(G, centrality=pagerank, communities=community_lists)

        import networkx as nx
        return jsonify({
            'elements': elements,
            'stats': {
                'nodes': G.number_of_nodes(),
                'edges': G.number_of_edges(),
                'density': round(nx.density(G), 6),
                'avg_degree': round(sum(d for _, d in G.degree()) / G.number_of_nodes(), 2),
                'connected_components': nx.number_connected_components(G),
            },
            'dataset': _graph_store.get('dataset', ''),
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/centrality')
def centrality():
    try:
        G = _get_graph()
        data = compute_all(G)
        return jsonify({
            'proteins': data['proteins'],
            'hub_threshold': data['hub_threshold'],
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/shortest-path')
def path():
    source = request.args.get('source', '').strip()
    target = request.args.get('target', '').strip()
    if not source or not target:
        return jsonify({'error': 'source and target are required'}), 400
    try:
        G = _get_graph()
        node_map = {n.upper(): n for n in G.nodes()}
        source = node_map.get(source.upper(), source)
        target = node_map.get(target.upper(), target)
        result = shortest_path(G, source, target)
        return jsonify(result)
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/communities')
def communities():
    method = request.args.get('method', 'louvain')
    try:
        G = _get_graph()
        result = detect_communities(G, method=method)
        return jsonify(result)
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/proteins')
def proteins():
    try:
        G = _get_graph()
        return jsonify({'proteins': sorted(G.nodes())})
    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5050)

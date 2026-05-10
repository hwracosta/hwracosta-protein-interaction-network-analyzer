import networkx as nx


def shortest_path(G: nx.Graph, source: str, target: str) -> dict:
    if source not in G:
        return {'error': f'Protein "{source}" not found in network'}
    if target not in G:
        return {'error': f'Protein "{target}" not found in network'}
    if not nx.has_path(G, source, target):
        return {'error': f'No path exists between "{source}" and "{target}"'}

    path = nx.shortest_path(G, source, target)
    length = nx.shortest_path_length(G, source, target)

    edges = []
    for i in range(len(path) - 1):
        u, v = path[i], path[i + 1]
        attrs = G[u][v]
        edges.append({
            'from': u,
            'to': v,
            'weight': round(float(attrs.get('weight', 1.0)), 4),
            'contact_freq': attrs.get('contact_freq', ''),
            'mean_min_dist_ang': attrs.get('mean_min_dist_ang', ''),
        })

    return {
        'path': path,
        'length': length,
        'edges': edges,
    }


def all_shortest_paths(G: nx.Graph, source: str, target: str) -> dict:
    try:
        paths = list(nx.all_shortest_paths(G, source, target))
        return {'paths': paths, 'count': len(paths)}
    except (nx.NetworkXNoPath, nx.NodeNotFound) as e:
        return {'error': str(e)}

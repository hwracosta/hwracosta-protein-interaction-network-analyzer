import networkx as nx


def detect_communities(G: nx.Graph, method: str = 'louvain') -> dict:
    if method == 'louvain':
        return _louvain(G)
    elif method == 'girvan_newman':
        return _girvan_newman(G)
    return _louvain(G)


def _louvain(G: nx.Graph) -> dict:
    try:
        import community as community_louvain
        partition = community_louvain.best_partition(G, weight='weight')
        communities = _partition_to_list(partition)
        modularity = community_louvain.modularity(partition, G, weight='weight')
    except ImportError:
        communities, modularity = _fallback_communities(G)

    return _format_result(communities, modularity, 'Louvain')


def _girvan_newman(G: nx.Graph) -> dict:
    comp = nx.community.girvan_newman(G)
    communities = [list(c) for c in next(comp)]
    modularity = nx.community.modularity(G, [set(c) for c in communities])
    return _format_result(communities, modularity, 'Girvan-Newman')


def _fallback_communities(G: nx.Graph):
    result = nx.community.greedy_modularity_communities(G, weight='weight')
    communities = [list(c) for c in result]
    modularity = nx.community.modularity(G, result)
    return communities, modularity


def _partition_to_list(partition: dict) -> list:
    groups: dict[int, list] = {}
    for node, cid in partition.items():
        groups.setdefault(cid, []).append(node)
    return list(groups.values())


def _format_result(communities: list, modularity: float, method: str) -> dict:
    communities_sorted = sorted(communities, key=len, reverse=True)
    return {
        'method': method,
        'num_communities': len(communities_sorted),
        'modularity': round(modularity, 4),
        'communities': [
            {
                'id': i,
                'size': len(c),
                'proteins': sorted(c),
            }
            for i, c in enumerate(communities_sorted)
        ],
    }

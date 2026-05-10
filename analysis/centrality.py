import networkx as nx


def compute_all(G: nx.Graph) -> dict:
    degree = nx.degree_centrality(G)
    betweenness = nx.betweenness_centrality(G, weight='weight')
    closeness = nx.closeness_centrality(G)
    pagerank = nx.pagerank(G, weight='weight')

    proteins = sorted(G.nodes())
    results = []
    for p in proteins:
        results.append({
            'protein': p,
            'degree': G.degree(p),
            'degree_centrality': round(degree[p], 4),
            'betweenness_centrality': round(betweenness[p], 4),
            'closeness_centrality': round(closeness[p], 4),
            'pagerank': round(pagerank[p], 6),
        })

    results.sort(key=lambda x: x['degree'], reverse=True)
    return {
        'proteins': results,
        'hub_threshold': _hub_threshold(G),
        'pagerank': pagerank,
        'betweenness': betweenness,
    }


def _hub_threshold(G: nx.Graph) -> int:
    degrees = [d for _, d in G.degree()]
    if not degrees:
        return 0
    avg = sum(degrees) / len(degrees)
    return int(avg * 2)

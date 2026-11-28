import networkx as nx

from scripts.refine_shared_crt_chains import connected_cover


def test_connected_cover_returns_checked_short_path_and_rejects_disconnected_cover():
    graph = nx.path_graph(6)
    required = [{0, 1}, {4, 5}]
    chosen, _ = connected_cover(graph, set(graph), required, 4, 2)
    assert chosen == [1, 2, 3, 4]
    impossible, _ = connected_cover(graph, set(graph), required, 3, 2)
    assert impossible is None

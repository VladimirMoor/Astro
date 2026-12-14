"""Полная топология ячеек Вороного (по Лазару и др., PRL 2012): канонический код Вайнберга, порядок симметрии, p-вектор.

Копия нужных функций из GEOTILES research/tissue/topology.py (без воксельной части). Ячейка задаётся «графом граней»:
вершины — соседние ячейки, рёбра — пары граней с общим ребром; для простого многогранника это планарная триангуляция.
Код Вайнберга — минимум по всем стартам (ориентированное ребро, ориентация); число стартов с минимальным кодом —
порядок группы автоморфизмов (вместе с отражениями).
"""
from collections import Counter

import networkx as nx
from scipy.spatial import Delaunay


def face_graphs_from_delaunay(P, inner):
    tri = Delaunay(P)
    G = {i: nx.Graph() for i in inner}
    for s in tri.simplices:
        for a in range(4):
            i = s[a]
            if i in G:
                o = [s[b] for b in range(4) if b != a]
                G[i].add_edges_from(((o[0], o[1]), (o[0], o[2]), (o[1], o[2])))
    return G


def weinberg(g):
    """(канонический код, порядок симметрии, p-вектор) для 3-связной планарной триангуляции, иначе None."""
    n, m = g.number_of_nodes(), g.number_of_edges()
    if n < 4 or m != 3 * n - 6 or min(d for _, d in g.degree()) < 3:
        return None
    ok, emb = nx.check_planarity(g)
    if not ok or nx.node_connectivity(g) < 3:
        return None
    rot = {v: list(emb.neighbors_cw_order(v)) for v in g}
    pos = {v: {u: k for k, u in enumerate(rot[v])} for v in g}
    deg = dict(g.degree())
    dmin = min(deg.values())
    best, mult = None, 0
    for u in g:
        if deg[u] != dmin:
            continue
        for v in rot[u]:
            for sgn in (1, -1):
                lab, code, used = {u: 1}, [1], set()
                a, b = u, v
                while True:
                    used.add((a, b))
                    if b not in lab:
                        lab[b] = len(lab) + 1
                        code.append(lab[b])
                        nxt = rot[b][(pos[b][a] + sgn) % deg[b]]
                    else:
                        code.append(lab[b])
                        if (b, a) not in used:
                            nxt = a
                        else:
                            k = pos[b][a]
                            nxt = None
                            for s in range(1, deg[b] + 1):
                                c = rot[b][(k + sgn * s) % deg[b]]
                                if (b, c) not in used:
                                    nxt = c
                                    break
                            if nxt is None:
                                break
                    a, b = b, nxt
                    if best is not None and tuple(code) > best[:len(code)]:
                        break
                t = tuple(code)
                if best is None or t < best:
                    best, mult = t, 1
                elif t == best:
                    mult += 1
    pv = Counter(deg.values())
    pvec = tuple(pv.get(k, 0) for k in range(3, max(pv) + 1))
    return best, mult, pvec


def classify(graphs):
    out = []
    for i, g in graphs.items():
        r = weinberg(g)
        out.append(None if r is None else {"F": g.number_of_nodes(), "code": ",".join(map(str, r[0])), "sym": r[1], "p": list(r[2])})
    return out

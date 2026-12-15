"""Minimum Spanning Tree Blitz: exact MST total, fastest-solver entry.

Reads the single graph file in the input directory and writes the exact
MST weight (or -1 when disconnected) to the matching output file.

Speed notes (the metric is CPU time over large hidden graphs):
- The input is plain decimal integers separated by single spaces and
  newlines. Translating those separators to commas turns the file into
  a JSON array literal, which the C scanner behind json.loads parses
  far faster than split()+int() per token. Importing _json directly
  avoids paying json's import cost on every timed run; the scanner is
  the same one json.loads uses, with parse_int=int for exact weights
  (weights reach 2**62 - 1 and the answer passes 2**63, so no float
  or fixed-width arithmetic anywhere).
- Each edge is packed into one int, (w << 32) | (u << 16) | v
  (u, v < 50000 < 2**16), built with C-level map/operator chains.
  Sorting packed ints orders by weight exactly and is much cheaper
  than sorting (w, u, v) tuples.
- Kruskal with union by size; the parent array stores the negated
  component size at roots, so one list serves as parent and size.
  Path halving keeps finds near-constant even on a long chain.
- Shape-adaptive shortcuts, each exact and chosen from n, m and the
  input size alone: dense graphs (few vertices, very many edges) go
  to matrix Prim, whose O(n^2) relaxation is a list comprehension and
  which never sorts the edge list; graphs whose lines are short and
  whose weights span a tiny range are bucketed by weight with
  comprehensions instead of sorted; and for moderately dense inputs
  with long (heavy) edges, a C-level set union first checks for an
  isolated vertex, which settles disconnectedness without sorting.
  Every other shape takes the packed Kruskal path, and each shortcut
  falls back to it whenever its precondition does not hold exactly.
"""
import os
from itertools import repeat
from operator import lshift, or_

try:
    from _json import make_scanner

    class _ScannerContext:
        object_hook = None
        object_pairs_hook = None
        parse_int = int
        parse_float = float
        parse_constant = staticmethod(lambda _s: 0)
        strict = True
        memo = {}

    _scan = make_scanner(_ScannerContext())

    def _parse(data):
        # Separators become commas; drop the final newline's comma.
        text = "[" + data.decode().translate({32: ",", 10: ","})[:-1] + "]"
        return _scan(text, 0)[0]

except ImportError:  # pragma: no cover - CPython always ships _json
    import json

    _TAB = bytes.maketrans(b" \n", b",,")

    def _parse(data):
        return json.loads(b"[" + data.translate(_TAB)[:-1] + b"]")


def _kruskal(n, U, V, W):
    """Exact MST total by Kruskal over packed edge ints, or -1."""
    packed = sorted(
        map(or_, map(lshift, W, repeat(32)),
            map(or_, map(lshift, U, repeat(16)), V))
    )
    parent = [-1] * n  # root entries hold -component_size
    total = 0
    taken = 0
    need = n - 1
    for e in packed:
        u = (e >> 16) & 65535
        v = e & 65535
        ru = u
        pu = parent[ru]
        if pu >= 0:
            while parent[pu] >= 0:
                parent[ru] = parent[pu]
                ru = pu
                pu = parent[ru]
            ru = pu
        rv = v
        pv = parent[rv]
        if pv >= 0:
            while parent[pv] >= 0:
                parent[rv] = parent[pv]
                rv = pv
                pv = parent[rv]
            rv = pv
        if ru != rv:
            if parent[ru] > parent[rv]:
                ru, rv = rv, ru
            parent[ru] += parent[rv]
            parent[rv] = ru
            total += e >> 32
            taken += 1
            if taken == need:
                break
    return total if taken == need else -1


def _prim_dense(n, U, V, W):
    """Exact MST total by matrix Prim for dense graphs, or -1.

    Repeated edges keep only their lightest copy in the matrix and
    loops land on the diagonal, where the used-mask ignores them.
    Relaxation is one list comprehension per vertex taken; choosing
    the next vertex is a C-level min scan. No edge sort at all.
    """
    inf = 1 << 62  # strictly above every legal weight (< 2**62)
    mat = [[inf] * n for _ in range(n)]
    for u, v, w in zip(U, V, W):
        row = mat[u]
        if w < row[v]:
            row[v] = w
            mat[v][u] = w
    dist = mat[0][:]
    dist[0] = inf
    used = [False] * n
    used[0] = True
    total = 0
    vertices = range(n)
    for _ in range(n - 1):
        u = min(vertices, key=dist.__getitem__)
        du = dist[u]
        if du >= inf:
            return -1
        total += du
        used[u] = True
        dist[u] = inf
        row = mat[u]
        dist = [inf if us else (d if d < w else w)
                for d, w, us in zip(dist, row, used)]
    return total


def _bucket(n, U, V, W, lo, hi):
    """Kruskal bucketed by weight when hi - lo is tiny, or -1.

    Edges are visited in increasing weight order exactly as in the
    sorted path; each bucket is one comprehension pass, which beats
    sorting tens of thousands of near-equal packed ints. The union
    code is inlined (duplicated from _kruskal) to avoid a function
    call per scanned edge.
    """
    ends = list(map(or_, map(lshift, U, repeat(16)), V))
    parent = [-1] * n
    total = 0
    taken = 0
    need = n - 1
    for kw in range(lo, hi + 1):
        for s in [s for w, s in zip(W, ends) if w == kw]:
            u = s >> 16
            v = s & 65535
            ru = u
            pu = parent[ru]
            if pu >= 0:
                while parent[pu] >= 0:
                    parent[ru] = parent[pu]
                    ru = pu
                    pu = parent[ru]
                ru = pu
            rv = v
            pv = parent[rv]
            if pv >= 0:
                while parent[pv] >= 0:
                    parent[rv] = parent[pv]
                    rv = pv
                    pv = parent[rv]
                rv = pv
            if ru != rv:
                if parent[ru] > parent[rv]:
                    ru, rv = rv, ru
                parent[ru] += parent[rv]
                parent[rv] = ru
                total += kw
                taken += 1
                if taken == need:
                    return total
    return -1


def solve(data):
    nums = _parse(data)
    n = nums[0]
    m = nums[1]
    if n == 1:
        return 0
    if m < n - 1:
        return -1
    U = nums[2::3]
    V = nums[3::3]
    W = nums[4::3]
    if m > 8 * n and n * n <= 8 * m:
        # Dense: matrix Prim's O(n^2) beats sorting m edges.
        return _prim_dense(n, U, V, W)
    if len(data) < 15 * m:
        # Short lines mean small weights; bucket only when the exact
        # weight range is tiny, otherwise fall through to Kruskal.
        lo = min(W)
        hi = max(W)
        if hi - lo <= 4:
            return _bucket(n, U, V, W, lo, hi)
    elif 27 * n < 10 * m < 30 * n and len(data) > 28 * m:
        # Moderately dense with heavy edges: an isolated vertex is
        # the cheap disconnected case to settle before sorting.
        if len(set(U).union(V)) < n:
            return -1
    return _kruskal(n, U, V, W)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read()
    answer = solve(data)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "w") as fh:
        fh.write(str(answer) + "\n")


if __name__ == "__main__":
    main()

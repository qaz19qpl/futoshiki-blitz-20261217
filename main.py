#!/usr/bin/env python3
"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles from /input/<id>.in and writes the
solved grids to /output/<id>.out.  When no /input file exists (local
runs), reads standard input and writes standard output instead.

Method: bitmask domains per cell with queue-driven constraint
propagation -- singleton elimination along rows/columns, hidden
singles, and inequality bound pruning carried through empty cells --
plus minimum-remaining-values branching.
"""
import os
import sys

# Per-size static tables, built once and reused across puzzles.
_TABLES = {}


def tables(n):
    t = _TABLES.get(n)
    if t is not None:
        return t
    nn = n * n
    peers = []
    rows = []
    cols = []
    for r in range(n):
        rows.append(tuple(range(r * n, r * n + n)))
    for c in range(n):
        cols.append(tuple(range(c, nn, n)))
    for i in range(nn):
        r, c = divmod(i, n)
        ps = [j for j in rows[r] if j != i]
        ps += [j for j in cols[c] if j != i]
        peers.append(tuple(ps))
    full = (1 << n) - 1
    # LT[v]: bits for values < v ; GT[v]: bits for values > v (v is 1..n)
    lt = [0] * (n + 2)
    gt = [0] * (n + 2)
    for v in range(1, n + 1):
        lt[v] = (1 << (v - 1)) - 1
        gt[v] = full & ~((1 << v) - 1)
    t = (peers, rows, cols, full, lt, gt)
    _TABLES[n] = t
    return t


def solve(n, givens, ineq):
    """givens: list of nn ints (0 = empty). ineq: list of (a, b), a < b.
    Returns list of nn ints, the unique solution."""
    peers, rows, cols, full, LT, GT = tables(n)
    nn = n * n
    less = [[] for _ in range(nn)]   # less[a] = cells that must exceed a
    more = [[] for _ in range(nn)]   # more[b] = cells that must be below b
    for a, b in ineq:
        less[a].append(b)
        more[b].append(a)
    row_of = [i // n for i in range(nn)]
    col_of = [i % n for i in range(nn)]

    def propagate(dom, stack):
        # stack: cells whose domain just shrank (or was just assigned).
        # Returns False on contradiction.
        while stack:
            i = stack.pop()
            d = dom[i]
            if d == 0:
                return False
            if d & (d - 1) == 0:
                # Singleton: remove its value from every peer.
                for p in peers[i]:
                    dp = dom[p]
                    if dp & d:
                        if dp == d:
                            return False
                        nd = dp & ~d
                        if nd == 0:
                            return False
                        dom[p] = nd
                        stack.append(p)
                        # Hidden single: the removed value may now fit
                        # in only one cell of p's row or column.
                        if not hidden(dom, stack, rows[row_of[p]], d):
                            return False
                        if not hidden(dom, stack, cols[col_of[p]], d):
                            return False
            # Inequality bounds through this cell, filled or not.
            lo = (d & -d).bit_length()      # smallest possible value
            hi = d.bit_length()             # largest possible value
            for b in less[i]:               # i < b  =>  b > lo, i < max(b)
                db = dom[b]
                nd = db & GT[lo]
                if nd != db:
                    if nd == 0:
                        return False
                    dom[b] = nd
                    stack.append(b)
                    if not removed_hidden(dom, stack, b, db & ~nd):
                        return False
                # i must stay below b's largest possible value.
                cap = LT[dom[b].bit_length()]
                if d & ~cap:
                    d &= cap
                    if d == 0:
                        return False
                    dom[i] = d
                    stack.append(i)
                    lo = (d & -d).bit_length()
                    hi = d.bit_length()
            for a in more[i]:               # a < i  =>  a < hi, i > min(a)
                da = dom[a]
                nd = da & LT[hi]
                if nd != da:
                    if nd == 0:
                        return False
                    dom[a] = nd
                    stack.append(a)
                    if not removed_hidden(dom, stack, a, da & ~nd):
                        return False
                floor = GT[(dom[a] & -dom[a]).bit_length()]
                if d & ~floor:
                    d &= floor
                    if d == 0:
                        return False
                    dom[i] = d
                    stack.append(i)
                    lo = (d & -d).bit_length()
                    hi = d.bit_length()
        return True

    def hidden(dom, stack, unit, bit):
        # If `bit` fits in exactly one cell of unit, assign it there.
        place = -1
        for j in unit:
            if dom[j] & bit:
                if place >= 0:
                    return True
                place = j
        if place < 0:
            return False
        if dom[place] != bit:
            dom[place] = bit
            stack.append(place)
        return True

    def removed_hidden(dom, stack, cell, removed):
        # For each value just removed from `cell`, check hidden singles
        # in its row and column.
        r = rows[row_of[cell]]
        c = cols[col_of[cell]]
        m = removed
        while m:
            bit = m & -m
            m ^= bit
            if not hidden(dom, stack, r, bit):
                return False
            if not hidden(dom, stack, c, bit):
                return False
        return True

    degree = [len(less[i]) + len(more[i]) for i in range(nn)]

    def search(dom):
        # Pick the open cell with fewest candidates (MRV); break ties
        # toward the cell tied into the most inequalities, since fixing
        # it prunes the most neighbours.
        best = -1
        best_d = 0
        best_key = (n + 1, 0)
        for i in range(nn):
            d = dom[i]
            if d & (d - 1):
                key = (d.bit_count(), -degree[i])
                if key < best_key:
                    best_key = key
                    best = i
                    best_d = d
        if best < 0:
            return dom
        m = best_d
        while m:
            bit = m & -m
            m ^= bit
            child = dom[:]
            child[best] = bit
            if propagate(child, [best]):
                got = search(child)
                if got is not None:
                    return got
        return None

    dom = [full] * nn
    stack = []
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
            stack.append(i)
    # Seed inequality pruning even where no given touches a cell.
    for a, b in ineq:
        stack.append(a)
        stack.append(b)
    if not propagate(dom, stack):
        return None
    solved = search(dom)
    if solved is None:
        return None
    return [d.bit_length() for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, givens, ineq)
        for r in range(n):
            out_lines.append(" ".join(map(str, sol[r * n:r * n + n])))
    return ("\n".join(out_lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    if os.path.isdir(in_dir):
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = run(data)
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "wb") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(run(data))


if __name__ == "__main__":
    main()

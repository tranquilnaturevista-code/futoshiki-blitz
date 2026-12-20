"""Futoshiki Blitz solver.

Reads one batch file from $MAKEFUN_INPUT_DIR (fallback /input) and writes
the solved grids to $MAKEFUN_OUTPUT_DIR (fallback /output), same stem,
.out extension. With no input file present it falls back to stdin/stdout
for local checking.

Method: each cell keeps a bitmask of its possible values. A work queue
drives propagation to a fixed point:

* a cell reduced to one value removes that value from its row and column;
* an inequality a < b trims a below b's largest remaining value and b
  above a's smallest remaining value, so bounds travel through empty
  cells and along inequality chains;
* a value that fits in only one cell of a row or column (hidden single)
  is placed there.

Search then branches on the open cell with the fewest remaining values
(ties broken by inequality degree), copying the small domain list.
"""

import os
import sys

sys.setrecursionlimit(10000)

# Popcount for every mask a domain can hold (values 1..8 -> bits 0..7).
POP = [bin(i).count("1") for i in range(256)]
LO = [(i & -i).bit_length() - 1 if i else 0 for i in range(256)]
HI = [i.bit_length() - 1 if i else 0 for i in range(256)]
VAL = [str(i.bit_length()) for i in range(256)]  # singleton mask -> digit

_GEOMETRY = {}


def geometry(n):
    """Peers (row+column mates) and units (rows and columns) for size n."""
    g = _GEOMETRY.get(n)
    if g is None:
        peers = []
        for r in range(n):
            for c in range(n):
                peers.append(tuple(
                    [r * n + cc for cc in range(n) if cc != c]
                    + [rr * n + c for rr in range(n) if rr != r]
                ))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        # Cache the per-cell unit indices too: rebuilding them for every
        # puzzle in a batch is pure overhead, they only depend on n.
        row_unit = [c // n for c in range(n * n)]
        col_unit = [n + c % n for c in range(n * n)]
        g = (peers, units, row_unit, col_unit)
        _GEOMETRY[n] = g
    return g


def solve(n, givens, inequalities):
    """Return the solved domains (each a single bit), row-major."""
    peers, units, row_unit, col_unit = geometry(n)
    ncells = n * n
    full = (1 << n) - 1
    gt = [[] for _ in range(ncells)]  # gt[a]: cells that must exceed a
    lt = [[] for _ in range(ncells)]  # lt[b]: cells that must be below b
    for a, b in inequalities:
        gt[a].append(b)
        lt[b].append(a)
    deg = [len(gt[c]) + len(lt[c]) for c in range(ncells)]
    pop = POP
    lo_tab = LO
    hi_tab = HI
    nunits = 2 * n

    def propagate(dom, stack, dirty):
        # Bind closure tables to locals: propagate is the hot loop, and
        # local lookups beat closure (LOAD_DEREF) lookups on every cell.
        peers_l = peers
        gt_l = gt
        lt_l = lt
        row_l = row_unit
        col_l = col_unit
        units_l = units
        full_l = full
        inq = bytearray(ncells)
        sing_done = bytearray(ncells)
        lo_done = [-1] * ncells
        hi_done = [n] * ncells
        for c in stack:
            inq[c] = 1
        while True:
            while stack:
                c = stack.pop()
                inq[c] = 0
                d = dom[c]
                if not d:
                    return False
                if not d & (d - 1) and not sing_done[c]:  # singleton
                    sing_done[c] = 1
                    keep = ~d
                    for p in peers_l[c]:
                        pd = dom[p]
                        if pd & d:
                            pd &= keep
                            dom[p] = pd
                            dirty[row_l[p]] = 1
                            dirty[col_l[p]] = 1
                            if not pd:
                                return False
                            if not inq[p]:
                                inq[p] = 1
                                stack.append(p)
                lo = lo_tab[d]  # smallest remaining value-1
                if lo > lo_done[c]:
                    lo_done[c] = lo
                    keep = ~((1 << (lo + 1)) - 1)  # keep values above lo
                    for g in gt_l[c]:
                        gd = dom[g]
                        ng = gd & keep
                        if ng != gd:
                            dom[g] = ng
                            dirty[row_l[g]] = 1
                            dirty[col_l[g]] = 1
                            if not ng:
                                return False
                            if not inq[g]:
                                inq[g] = 1
                                stack.append(g)
                hi = hi_tab[d]  # largest remaining value-1
                if hi < hi_done[c]:
                    hi_done[c] = hi
                    keep = (1 << hi) - 1  # keep values below hi
                    for l in lt_l[c]:
                        ld = dom[l]
                        nl = ld & keep
                        if nl != ld:
                            dom[l] = nl
                            dirty[row_l[l]] = 1
                            dirty[col_l[l]] = 1
                            if not nl:
                                return False
                            if not inq[l]:
                                inq[l] = 1
                                stack.append(l)
            # Hidden singles: a value fitting one cell of a unit goes there.
            for ui in range(nunits):
                if not dirty[ui]:
                    continue
                dirty[ui] = 0
                unit = units_l[ui]
                once = 0
                twice = 0
                sing = 0
                for c in unit:
                    d = dom[c]
                    twice |= once & d
                    once |= d
                    if not d & (d - 1):
                        sing |= d
                if once != full_l:
                    return False  # some value has no cell left in this unit
                hidden = once & ~twice & ~sing
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for c in unit:
                        if dom[c] & bit:
                            # No placed-dict needed: dom[c] is set to bit
                            # at once, so a conflicting hidden single for
                            # the same cell cannot match it again here;
                            # the re-dirtied unit then fails the once!=full
                            # check above on the next pass.
                            if dom[c] != bit:
                                dom[c] = bit
                                dirty[row_l[c]] = 1
                                dirty[col_l[c]] = 1
                                if not inq[c]:
                                    inq[c] = 1
                                    stack.append(c)
                            break
            if not stack:
                return True

    def search(dom):
        best = -1
        best_pc = 99
        best_deg = -1
        for c, d in enumerate(dom):
            if d & (d - 1):
                pc = pop[d]
                if pc < best_pc or (pc == best_pc and deg[c] > best_deg):
                    best = c
                    best_pc = pc
                    best_deg = deg[c]
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = 1 << (d.bit_length() - 1)  # largest first: fewer dead ends
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            dirty = bytearray(2 * n)
            dirty[row_unit[best]] = 1
            dirty[col_unit[best]] = 1
            if propagate(nd, [best], dirty):
                r = search(nd)
                if r is not None:
                    return r
        return None

    dom = [full] * ncells
    stack = []
    for c, v in enumerate(givens):
        if v:
            dom[c] = 1 << (v - 1)
            stack.append(c)
        elif gt[c] or lt[c]:
            stack.append(c)
    if not propagate(dom, stack, bytearray(b'\x01') * (2 * n)):
        return dom  # cannot happen on valid input
    return search(dom)


def run_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out = []
    append = out.append
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        ncells = n * n
        givens = nums[pos:pos + ncells]
        pos += ncells
        inequalities = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            inequalities.append((r1 * n + c1, r2 * n + c2))
        dom = solve(n, givens, inequalities)
        for r in range(n):
            base = r * n
            # map over a slice with the C-level __getitem__ beats a
            # generator expression for building each output row.
            append(" ".join(map(VAL.__getitem__, dom[base:base + n])))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if not names:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(run_batch(data))
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            result = run_batch(fh.read())
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(result)


if __name__ == "__main__":
    main()

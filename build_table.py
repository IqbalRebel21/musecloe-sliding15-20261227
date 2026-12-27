"""Regenerate table.txt for the sliding 15-puzzle solver.

Two kinds of additive (disjoint) pattern-database tables are built:

* One 6-tile table for tiles {1,2,3,5,6,7}, minimised over the blank's
  starting cell.  In the abstract space a move slides one of the group's
  tiles into the blank (cost 1) while the blank otherwise moves for free
  through cells holding other groups' tiles (cost 0), so an abstract
  state is the group's tile positions plus the connected component of
  the blank among the remaining cells.  Breadth-first search over those
  folded states from the goal (tiles home, blank in the component of
  cell 15) gives, for every folded state, the fewest group-tile moves
  that bring the group and the blank home.  Keeping, for each tile
  arrangement, the minimum over blank components yields a table indexed
  by the permutation rank of the six tile positions.  The same table
  serves every 6-tile group that is a rotation or mirror image of
  {1,2,3,5,6,7}: the solver transforms tile positions accordingly
  before lookup.  What is stored per entry is half the excess of the
  table value over the group's Manhattan-distance sum (the excess is
  always even), which compresses far better than the raw value.

* Small exact tables for each 3-tile group, indexed by the permutation
  rank of the three tile positions plus the blank position, built by
  0-1 BFS (group tile move costs 1, blank move through another tile
  costs 0).

Each table value lower-bounds the number of moves its group's tiles
must make in any solution, and the groups of a division are disjoint,
so a division's table sum never overshoots the true optimum.

Running this script rewrites table.txt (base64 of zlib-compressed
table bytes, one labelled section per table).  It takes a few minutes;
the solver itself only reads table.txt.
"""

import base64
import os
import zlib
from array import array
from collections import deque

ADJ = []
for _p in range(16):
    _r, _c = divmod(_p, 4)
    ADJ.append(tuple(
        (_r + dr) * 4 + (_c + dc)
        for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1))
        if 0 <= _r + dr < 4 and 0 <= _c + dc < 4
    ))
ADJMASK = [0] * 16
for _p in range(16):
    for _q in ADJ[_p]:
        ADJMASK[_p] |= 1 << _q

# 3-tile groups used by the solver's divisions (see main.py).
C_GROUPS = [(4, 8, 12), (1, 2, 15)]


def rank_weights(n):
    """Factorial-number-system weights for ranking n distinct cells."""
    weights = []
    for i in range(n):
        v = 1
        for j in range(n - 1 - i):
            v *= 15 - i - j
        weights.append(v)
    return weights


_comp_cache = {}


def comp_info(mask):
    """Blank-component data for a set of occupied cells.

    Returns (rep, masks): rep[cell] is the smallest cell of the
    connected component of `cell` among unoccupied cells (-1 if the
    cell is occupied), and masks[rep] is that component's bitmask.
    """
    info = _comp_cache.get(mask)
    if info is not None:
        return info
    rep = [-1] * 16
    masks = {}
    for cell in range(16):
        if mask >> cell & 1 or rep[cell] >= 0:
            continue
        stack = [cell]
        rep[cell] = cell
        cells = []
        while stack:
            x = stack.pop()
            cells.append(x)
            for y in ADJ[x]:
                if not (mask >> y & 1) and rep[y] < 0:
                    rep[y] = cell
                    stack.append(y)
        r = min(cells)
        m = 0
        for x in cells:
            rep[x] = r
            m |= 1 << x
        masks[r] = m
    info = (tuple(rep), masks)
    _comp_cache[mask] = info
    return info


def build_six_table(tiles=(1, 2, 3, 5, 6, 7)):
    """Min-over-blank pattern table for a 6-tile group, by folded BFS."""
    k = len(tiles)
    weights = rank_weights(k + 1)
    tile_weights = rank_weights(k)
    total = 1
    for i in range(k + 1):
        total *= 16 - i
    dist = bytearray(b"\xff" * total)

    def rank_of(ps):
        r = 0
        seen = 0
        for i, p in enumerate(ps):
            r += (p - (seen & ((1 << p) - 1)).bit_count()) * weights[i]
            seen |= 1 << p
        return r

    mask = 0
    code = 0
    pos = []
    for i, t in enumerate(tiles):
        p = t - 1
        pos.append(p)
        mask |= 1 << p
        code |= p << (4 * i)
    rep = comp_info(mask)[0][15]
    code |= rep << (4 * k)
    dist[rank_of(pos + [rep])] = 0

    queue = array("I", [code])
    levels = [0, 1]
    head = 0
    depth = 0
    while head < len(queue):
        if head == levels[-1]:
            depth += 1
            levels.append(len(queue))
            print(f"  depth {depth}: {len(queue)} folded states", flush=True)
        code = queue[head]
        head += 1
        ps = [0] * k
        mask = 0
        cc = code
        for i in range(k):
            p = cc & 15
            ps[i] = p
            mask |= 1 << p
            cc >>= 4
        comp_mask = comp_info(mask)[1][cc & 15]
        nd = depth + 1
        for i in range(k):
            p = ps[i]
            cand = ADJMASK[p] & comp_mask
            while cand:
                lsb = cand & -cand
                q = lsb.bit_length() - 1
                cand ^= lsb
                nrep = comp_info(mask ^ (1 << p) ^ (1 << q))[0][p]
                nps = ps.copy()
                nps[i] = q
                r = rank_of(nps + [nrep])
                if dist[r] == 255:
                    dist[r] = nd
                    queue.append(
                        (code & ~(15 << (4 * i)) & ~(15 << (4 * k)))
                        | (q << (4 * i)) | (nrep << (4 * k))
                    )
    print(f"6-tile group {tiles}: {len(queue)} folded states, "
          f"max distance {depth}")

    size = 1
    for i in range(k):
        size *= 16 - i
    table = bytearray(b"\xff" * size)
    for d in range(len(levels) - 1):
        for j in range(levels[d], levels[d + 1]):
            r = 0
            seen = 0
            cc = queue[j]
            for i in range(k):
                p = cc & 15
                cc >>= 4
                r += (p - (seen & ((1 << p) - 1)).bit_count()) * tile_weights[i]
                seen |= 1 << p
            if d < table[r]:
                table[r] = d

    # Store (value - Manhattan sum) / 2 instead of the value itself:
    # every group-tile slide changes the group's Manhattan sum by one,
    # so the difference is always even, and the halved difference is a
    # small, highly compressible number.  The solver adds the Manhattan
    # sum back at lookup time.
    from itertools import permutations

    md = [[abs((t - 1) // 4 - p // 4) + abs((t - 1) % 4 - p % 4)
           for p in range(16)] for t in tiles]
    extra = bytearray(len(table))
    for idx, ps in enumerate(permutations(range(16), k)):
        manhattan = sum(md[i][ps[i]] for i in range(k))
        diff = table[idx] - manhattan
        assert diff >= 0 and diff % 2 == 0
        extra[idx] = diff // 2
    print(f"6-tile extra table: {len(extra)} entries, max {max(extra)}")
    return bytes(extra)


def build_three_table(tiles):
    """Exact pattern table for a 3-tile group plus blank, by 0-1 BFS."""
    k = len(tiles)
    weights = rank_weights(k + 1)
    dist = bytearray(b"\xff" * (1 << (4 * (k + 1))))
    goal = 15 << (4 * k)
    for i, t in enumerate(tiles):
        goal |= (t - 1) << (4 * i)
    dist[goal] = 0
    queue = deque([goal])
    while queue:
        code = queue.popleft()
        d = dist[code]
        occ = {}
        cc = code
        for i in range(k):
            occ[cc & 15] = i
            cc >>= 4
        blank = cc & 15
        for nb in ADJ[blank]:
            if nb in occ:
                i = occ[nb]
                ncode = (code - (nb << (4 * i)) + (blank << (4 * i))
                         - (blank << (4 * k)) + (nb << (4 * k)))
                if d + 1 < dist[ncode]:
                    dist[ncode] = d + 1
                    queue.append(ncode)
            else:
                ncode = code - (blank << (4 * k)) + (nb << (4 * k))
                if d < dist[ncode]:
                    dist[ncode] = d
                    queue.appendleft(ncode)

    # Reorder from encoded positions into permutation-rank order.
    from itertools import permutations

    table = bytearray()
    for ps in permutations(range(16), k + 1):
        code = 0
        for i, p in enumerate(ps):
            code |= p << (4 * i)
        table.append(dist[code])
    print(f"3-tile group {tiles}: {len(table)} entries, max {max(table)}")
    return bytes(table)


def main():
    sections = [("six", build_six_table())]
    for tiles in C_GROUPS:
        sections.append(("-".join(map(str, tiles)), build_three_table(tiles)))
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "table.txt")
    with open(path, "w") as f:
        f.write("sliding15 pattern tables v1: base64 of zlib-compressed "
                "table bytes, one section per table\n")
        for name, table in sections:
            f.write(f"[{name}] {len(table)}\n")
            encoded = base64.b64encode(zlib.compress(table, 9)).decode()
            for i in range(0, len(encoded), 1000):
                f.write(encoded[i:i + 1000] + "\n")
    print("wrote", path, os.path.getsize(path), "bytes")


if __name__ == "__main__":
    main()

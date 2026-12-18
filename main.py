# Futoshiki Blitz solver by lolsjjj (crisp-badger) -- bitmask domains,
# queue-driven propagation (singleton elimination, inequality bounds,
# hidden singles and naked pairs on dirty rows/columns), MRV branching
# with degree tie-break. Standard library only.
import os
import sys

# Per-N caches: peers (row+column cells), units (rows then columns),
# and the unit-bitmask of each cell.
_CACHE = {}


def structures(n):
    got = _CACHE.get(n)
    if got is None:
        peers = []
        unit_bits = []
        for r in range(n):
            for c in range(n):
                peers.append(tuple(
                    [r * n + cc for cc in range(n) if cc != c] +
                    [rr * n + c for rr in range(n) if rr != r]))
                unit_bits.append((1 << r) | (1 << (n + c)))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        got = (peers, units, unit_bits)
        _CACHE[n] = got
    return got


def solve(n, givens, ineq):
    """givens: list of N*N ints (0 = empty). ineq: list of (lo, hi) cell
    index pairs meaning value[lo] < value[hi]. Returns list of values."""
    nn = n * n
    full = (1 << (n + 1)) - 2  # bits 1..n
    peers, units, unit_bits = structures(n)
    greater = [[] for _ in range(nn)]  # cells that must exceed i
    smaller = [[] for _ in range(nn)]  # cells that must be below i
    for lo, hi in ineq:
        greater[lo].append(hi)
        smaller[hi].append(lo)
    deg = [len(greater[i]) + len(smaller[i]) for i in range(nn)]

    dom0 = [full] * nn
    stack0 = []
    for i, v in enumerate(givens):
        if v:
            dom0[i] = 1 << v
            stack0.append(i)
    for lo, hi in ineq:
        stack0.append(lo)
        stack0.append(hi)

    # Naked pairs pay off only on hard puzzles; switch them on once the
    # search proves this puzzle needs real branching.
    use_pairs = [False]
    nodes = [0]

    def propagate(dom, stack, dirty):
        # Drain the work queue; whenever it empties, sweep the rows and
        # columns that changed (dirty unit bitmask) for hidden singles
        # (and naked pairs once enabled), which may refill the queue.
        while stack or dirty:
            while stack:
                i = stack.pop()
                d = dom[i]
                if d == 0:
                    return False
                dirty |= unit_bits[i]
                if d & (d - 1) == 0:  # singleton: eliminate from peers
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            pd &= ~d
                            if pd == 0:
                                return False
                            dom[p] = pd
                            stack.append(p)
                # Inequality bounds through empty cells: every cell
                # below i stays under max(i), every cell above i stays
                # over min(i). Iterated along chains by the queue.
                hi_mask = (1 << (d.bit_length() - 1)) - 2
                for s in smaller[i]:
                    sd = dom[s]
                    nsd = sd & hi_mask
                    if nsd != sd:
                        if nsd == 0:
                            return False
                        dom[s] = nsd
                        stack.append(s)
                lo_mask = full ^ ((1 << (d & -d).bit_length()) - 2)
                for g in greater[i]:
                    gd = dom[g]
                    ngd = gd & lo_mask
                    if ngd != gd:
                        if ngd == 0:
                            return False
                        dom[g] = ngd
                        stack.append(g)
            while dirty:
                bit = dirty & -dirty
                dirty ^= bit
                unit = units[bit.bit_length() - 1]
                once = twice = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                if once != full:  # some value has no home in this unit
                    return False
                hs = once & ~twice  # values with exactly one home
                while hs:
                    b = hs & -hs
                    hs ^= b
                    for i in unit:
                        if dom[i] & b:
                            if dom[i] != b:
                                dom[i] = b
                                stack.append(i)
                            break
                if use_pairs[0]:
                    seen = {}
                    for i in unit:
                        d = dom[i]
                        if d.bit_count() == 2:
                            j = seen.get(d)
                            if j is None:
                                seen[d] = i
                            else:
                                # Two cells locked to the same pair of
                                # values: remove them from the rest.
                                for k in unit:
                                    if k != i and k != j and dom[k] & d:
                                        nd = dom[k] & ~d
                                        if nd == 0:
                                            return False
                                        dom[k] = nd
                                        stack.append(k)
                if stack:
                    break  # drain the queue before sweeping more units
        return True

    def search(dom):
        nodes[0] += 1
        if nodes[0] == 40:
            use_pairs[0] = True
        # MRV: fewest candidates, tie-break on inequality degree.
        best = -1
        best_cnt = n + 1
        best_deg = -1
        for i, d in enumerate(dom):
            cnt = d.bit_count()
            if 1 < cnt < best_cnt or (cnt == best_cnt and deg[i] > best_deg):
                best = i
                best_cnt = cnt
                best_deg = deg[i]
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best], 0):
                res = search(nd)
                if res is not None:
                    return res
        return None

    if not propagate(dom0, stack0, (1 << (2 * n)) - 1):
        return [0] * nn
    sol = search(dom0)
    return [d.bit_length() - 1 for d in sol]


_DIGITS = '012345678'


def run(data):
    nums = list(map(int, data.split()))
    pos = 1
    out = []
    append = out.append
    for _ in range(nums[0]):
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
            append(' '.join(_DIGITS[v] for v in sol[r * n:(r + 1) * n]))
    return '\n'.join(out) + '\n'


def main():
    try:
        names = [f for f in os.listdir('/input') if f.endswith('.in')]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open('/input/' + name, 'rb') as fh:
            data = fh.read()
        result = run(data)
        os.makedirs('/output', exist_ok=True)
        with open('/output/' + name[:-3] + '.out', 'w') as fh:
            fh.write(result)
    else:
        # Local sample check: read stdin, write stdout.
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(run(data))


if __name__ == '__main__':
    main()

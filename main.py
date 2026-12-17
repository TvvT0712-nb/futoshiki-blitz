import os
import sys

_cache = {}
POP = [bin(i).count('1') for i in range(256)]
BIT = [1 << i for i in range(64)]


def _tables(n):
    t = _cache.get(n)
    if t is None:
        m = n * n
        peers = []
        for i in range(m):
            r, c = divmod(i, n)
            peers.append(tuple(
                [r * n + j for j in range(n) if j != c] +
                [j * n + c for j in range(n) if j != r]))
        units = []
        for r in range(n):
            units.append(tuple(r * n + j for j in range(n)))
        for c in range(n):
            units.append(tuple(j * n + c for j in range(n)))
        full = (1 << n) - 1
        # above[v]: values > v ; below[v]: values < v  (v is a value 1..n)
        above = [full << v & full for v in range(n + 1)]
        below = [(1 << (v - 1)) - 1 if v > 1 else 0 for v in range(n + 1)]
        umask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(m)]
        t = (peers, units, full, above, below, umask)
        _cache[n] = t
    return t


def solve(n, givens, ineq):
    peers, units, full, above, below, umask = _tables(n)
    m = n * n
    dom = [full] * m
    greater = [[] for _ in range(m)]   # greater[x]: y with x < y
    smaller = [[] for _ in range(m)]   # smaller[x]: z with z < x
    deg = [0] * m
    seen = set()
    init = []
    inq0 = 0
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
            init.append(i)
            inq0 |= 1 << i
    for a, b in ineq:
        if a == b or (a, b) in seen:
            continue
        seen.add((a, b))
        greater[a].append(b)
        smaller[b].append(a)
        deg[a] += 1
        deg[b] += 1
        for x in (a, b):
            if not inq0 >> x & 1:
                inq0 |= 1 << x
                init.append(x)
    greater = [tuple(g) for g in greater]
    smaller = [tuple(s) for s in smaller]

    def propagate(dom, stack, dirty=0, peers=peers, greater=greater, smaller=smaller, above=above, below=below, umask=umask, BIT=BIT):
        inq = 0
        for x in stack:
            inq |= BIT[x]
        while stack:
            x = stack.pop()
            inq &= ~BIT[x]
            d = dom[x]
            if not d:
                return -1
            if not d & (d - 1):
                bit = d
                for p in peers[x]:
                    dp = dom[p]
                    if dp & bit:
                        dp &= ~bit
                        if not dp:
                            return -1
                        dom[p] = dp
                        dirty |= umask[p]
                        if not inq & BIT[p]:
                            inq |= BIT[p]
                            stack.append(p)
            lo = (d & -d).bit_length()   # smallest possible value
            hi = d.bit_length()          # largest possible value
            keep = above[lo]
            for y in greater[x]:
                dy = dom[y]
                nd = dy & keep
                if nd != dy:
                    if not nd:
                        return -1
                    dom[y] = nd
                    dirty |= umask[y]
                    if not inq & BIT[y]:
                        inq |= BIT[y]
                        stack.append(y)
            keep = below[hi]
            for z in smaller[x]:
                dz = dom[z]
                nd = dz & keep
                if nd != dz:
                    if not nd:
                        return -1
                    dom[z] = nd
                    dirty |= umask[z]
                    if not inq & BIT[z]:
                        inq |= BIT[z]
                        stack.append(z)
        return dirty

    def improve(dom, dirty, units=units, full=full, umask=umask, POP=POP):
        # hidden singles in dirty rows/columns, to a fixpoint.
        # Returns (changed cells, their unit mask) or None on contradiction.
        changed = []
        cmask = 0
        um = 0
        while dirty:
            lsb = dirty & -dirty
            dirty ^= lsb
            unit = units[lsb.bit_length() - 1]
            once = 0
            twice = 0
            seen2 = 0
            dup2 = 0
            for x in unit:
                d = dom[x]
                twice |= once & d
                once |= d
                if POP[d] == 2:
                    if seen2 >> d & 1:
                        dup2 |= 1 << d
                    else:
                        seen2 |= 1 << d
            if once != full:
                return None
            hidden = once & ~twice
            if hidden:
                for x in unit:
                    d = dom[x]
                    h = d & hidden
                    if h and h != d:
                        if h & (h - 1):
                            return None
                        dom[x] = h
                        dirty |= umask[x]
                        um |= umask[x]
                        if not cmask & BIT[x]:
                            cmask |= BIT[x]
                            changed.append(x)
            if dup2:
                union = 0
                dd = dup2
                while dd:
                    lsb = dd & -dd
                    union |= lsb.bit_length() - 1
                    dd ^= lsb
                for y in unit:
                    dy = dom[y]
                    if dy & union and not dup2 >> dy & 1:
                        nd = dy & ~union
                        if not nd:
                            return None
                        dom[y] = nd
                        dirty |= umask[y]
                        um |= umask[y]
                        if not cmask & BIT[y]:
                            cmask |= BIT[y]
                            changed.append(y)
        return changed, um

    dirty0 = propagate(dom, init, (1 << (2 * n)) - 1)
    if dirty0 < 0:
        return None
    # value-order target from post-propagation bounds
    target = [((d & -d).bit_length() + d.bit_length()) for d in dom]
    weight = [0] * m

    def search(dom, dirty):
        while dirty:
            r = improve(dom, dirty)
            if r is None:
                return None
            changed, um = r
            if not changed:
                break
            dirty = propagate(dom, changed, um)
            if dirty < 0:
                return None
        best = -1
        best_cnt = 99
        best_deg = -1
        for i, d in enumerate(dom):
            c = POP[d]
            if c > 1 and (c < best_cnt or (c == best_cnt and deg[i] + weight[i] > best_deg)):
                best = i
                best_cnt = c
                best_deg = deg[i] + weight[i]
        if best < 0:
            return dom
        d = dom[best]
        bits = []
        while d:
            b = d & -d
            bits.append(b)
            d ^= b
        if len(bits) > 2:
            t2 = target[best]
            bits.sort(key=lambda b: abs(2 * b.bit_length() - t2))
        b = bits[0]
        nd = dom.copy()
        nd[best] = b
        dirty = propagate(nd, [best], umask[best])
        if dirty >= 0:
            r = search(nd, dirty)
            if r is not None:
                return r
        weight[best] += 1
        nd = dom.copy()
        nd[best] &= ~b
        if not nd[best]:
            return None
        dirty = propagate(nd, [best], umask[best])
        if dirty >= 0:
            r = search(nd, dirty)
            if r is not None:
                return r
        weight[best] += 1
        return None

    sol = search(dom, dirty0)
    if sol is None:
        return None
    return [d.bit_length() for d in sol]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, ineq)
        for r in range(n):
            out.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for f in os.listdir(in_dir):
            if f.endswith(".in"):
                name = f
                break
    except OSError:
        name = None
    if name is None:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(run(data))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = run(data)
    try:
        os.makedirs(out_dir, exist_ok=True)
    except OSError:
        pass
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()

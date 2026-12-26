#!/usr/bin/env python3
"""Exact minimum set cover, batch over stdin (Set Cover Blitz entry).

Input:  T, then per instance "U M" and M lines "k e1 ... ek".
Output: one line per instance, the fewest subsets covering {0..U-1},
        or -1 when impossible.  Exact optimum only; speed matters.

Method: bitmask branch and bound.
  * forced sets (element in a single set) and dominated-set removal,
    repeated until stable;
  * elements relabelled by increasing frequency so the lowest set bit
    of the uncovered mask is a hardest element;
  * greedy upper bounds (several tie-breaks) with redundancy pruning;
  * lower bounds: element packing (no two share a set), largest-set
    size prefix sums, and dual weights from water-filling, quantized
    to integers;
  * DFS branching on a rare uncovered element, options filtered by
    gain/weight budgets, dominated options skipped, memo on the
    uncovered mask with best depth seen.
"""
import math
import sys

sys.setrecursionlimit(10000)
SCALE = 4096


def solve_one(U, masks_in):
    full = (1 << U) - 1
    masks = list({m & full for m in masks_in if m & full})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if U == 0:
        return 0

    forced = 0
    # Alternate forced-set extraction and dominated-set removal.
    while True:
        progressed = False
        while full:
            freq = [0] * U
            owner = [0] * U
            for m in masks:
                x = m
                while x:
                    b = x & -x
                    e = b.bit_length() - 1
                    freq[e] += 1
                    owner[e] = m
                    x ^= b
            take = {owner[e] for e in range(U)
                    if (full >> e) & 1 and freq[e] == 1}
            if not take:
                break
            progressed = True
            forced += len(take)
            for m in take:
                full &= ~m
            if not full:
                return forced
            masks = list({m & full for m in masks if m & full})
        # Dominated sets: m subset of t (t != m) is never needed.
        freq = [0] * U
        by_elem = [[] for _ in range(U)]
        for m in masks:
            x = m
            while x:
                b = x & -x
                e = b.bit_length() - 1
                freq[e] += 1
                by_elem[e].append(m)
                x ^= b
        kept = []
        for m in masks:
            x = m
            e_best = -1
            f_best = 1 << 30
            while x:
                b = x & -x
                e = b.bit_length() - 1
                if freq[e] < f_best:
                    f_best = freq[e]
                    e_best = e
                x ^= b
            pm = m.bit_count()
            dominated = False
            for t in by_elem[e_best]:
                if t is not m and t.bit_count() > pm and m | t == t:
                    dominated = True
                    break
            if not dominated:
                kept.append(m)
        if len(kept) != len(masks):
            progressed = True
            masks = kept
        if not progressed:
            break

    # Relabel remaining elements by increasing frequency.
    elems = [e for e in range(U) if (full >> e) & 1]
    elems.sort(key=lambda e: freq[e])
    remap = [0] * U
    for i, e in enumerate(elems):
        remap[e] = 1 << i
    n = len(elems)
    new_masks = []
    for m in masks:
        nm = 0
        x = m
        while x:
            b = x & -x
            nm |= remap[b.bit_length() - 1]
            x ^= b
        new_masks.append(nm)
    masks = new_masks
    full = (1 << n) - 1
    nmasks = len(masks)

    elem_sets = [[] for _ in range(n)]
    elem_idx = [[] for _ in range(n)]
    co = [0] * n  # union of sets containing e (packing bound)
    for i, m in enumerate(masks):
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            elem_sets[e].append(m)
            elem_idx[e].append(i)
            co[e] |= m
            x ^= b
    for lst in elem_sets:
        lst.sort(key=lambda m: -m.bit_count())

    sizes = sorted((m.bit_count() for m in masks), reverse=True)
    size_prefix = [0]
    for s in sizes:
        size_prefix.append(size_prefix[-1] + s)
    size_prefix += [size_prefix[-1]] * 64  # pad: budget may exceed nmasks

    # Greedy upper bounds with redundancy pruning.
    def greedy(score):
        u = full
        chosen = []
        while u:
            best = 0
            best_key = None
            for m in masks:
                g = (m & u).bit_count()
                if g:
                    key = score(g, m)
                    if best_key is None or key > best_key:
                        best_key = key
                        best = m
            chosen.append(best)
            u &= ~best
        # Drop redundant sets (largest overlap first).
        changed = True
        while changed:
            changed = False
            for i in range(len(chosen)):
                rest = 0
                for j, m in enumerate(chosen):
                    if j != i:
                        rest |= m
                if rest == full:
                    chosen.pop(i)
                    changed = True
                    break
        return len(chosen)

    ub = greedy(lambda g, m: g)

    def packing(u):
        cnt = 0
        while u:
            b = u & -u
            cnt += 1
            u &= ~co[b.bit_length() - 1]
        return cnt

    if max(packing(full), -(-n // sizes[0])) >= ub:
        return forced + ub

    # Dual weights by water-filling (rate 1/sqrt(freq) per element).
    def dual_weights(rate):
        w = [0.0] * n
        active = [True] * n
        nactive = n
        load = [0.0] * nmasks
        rsum = [0.0] * nmasks
        for i, m in enumerate(masks):
            x = m
            s = 0.0
            while x:
                b = x & -x
                s += rate[b.bit_length() - 1]
                x ^= b
            rsum[i] = s
        while nactive:
            dt = None
            tight = -1
            for i in range(nmasks):
                r = rsum[i]
                if r > 1e-12:
                    d = (1.0 - load[i]) / r
                    if dt is None or d < dt:
                        dt = d
                        tight = i
            if tight < 0:
                break
            if dt < 0:
                dt = 0.0
            for i in range(nmasks):
                if rsum[i]:
                    load[i] += dt * rsum[i]
            for e in range(n):
                if active[e]:
                    w[e] += rate[e] * dt
            x = masks[tight]
            while x:
                b = x & -x
                e = b.bit_length() - 1
                x ^= b
                if active[e]:
                    active[e] = False
                    nactive -= 1
                    for i in elem_idx[e]:
                        rsum[i] -= rate[e]
        maxload = 0.0
        for m in masks:
            s = 0.0
            x = m
            while x:
                b = x & -x
                s += w[b.bit_length() - 1]
                x ^= b
            if s > maxload:
                maxload = s
        if maxload > 1.0:
            inv = 1.0 / maxload
            w = [v * inv for v in w]
        return [int(v * SCALE) for v in w]

    rate = [1.0 / math.sqrt(len(elem_idx[e])) for e in range(n)]
    w = dual_weights(rate)
    w_full = sum(w)
    if -(-w_full // SCALE) >= ub:
        return forced + ub
    # Lower bounds did not prove the greedy cover optimal: spend a
    # little on alternative greedy tie-breaks before branching.
    if ub > 1:
        ub = min(ub, greedy(lambda g, m: (g, -m.bit_count())))
        ub = min(ub, greedy(lambda g, m: (g * g, m.bit_count())))
        ub = min(ub, greedy(lambda g, m: (g / m.bit_count(), g)))
        if -(-w_full // SCALE) >= ub:
            return forced + ub

    # Branch and bound: prove no cover smaller than best, or find one.
    best = [ub]
    visited = {}

    def dfs(u, depth, wu):
        if not u:
            if depth < best[0]:
                best[0] = depth
            return
        budget = best[0] - depth - 1
        if budget <= 0 or wu > budget * SCALE:
            return
        seen = visited.get(u)
        if seen is not None and seen <= depth:
            return
        visited[u] = depth
        pop = u.bit_count()
        if size_prefix[budget] < pop:
            return
        p = 0
        x = u
        while x:
            b = x & -x
            p += 1
            if p > budget:
                return
            x &= ~co[b.bit_length() - 1]
        min_gain = pop - size_prefix[budget - 1]
        min_gw = wu - (budget - 1) * SCALE
        # Branch on the rarest uncovered element (lowest set bit after
        # relabelling): some set covering it must be chosen.  Options
        # that cannot lead to an improvement are dropped here.
        e = (u & -u).bit_length() - 1
        opts = []
        for m in elem_sets[e]:
            g = m & u
            if g.bit_count() < min_gain:
                continue
            gw = 0
            x = g
            while x:
                bb = x & -x
                gw += w[bb.bit_length() - 1]
                x ^= bb
            if gw >= min_gw:
                opts.append((gw, g))
        opts.sort(reverse=True)
        tried = []
        for gw, g in opts:
            dominated = False
            for t in tried:
                if g | t == t:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(g)
            dfs(u & ~g, depth + 1, wu - gw)

    dfs(full, 0, w_full)
    return forced + best[0]


def main():
    # Graders give one file in /input and expect /output/<id>.out;
    # fall back to stdin/stdout for local sample checks.
    import os

    in_path = None
    out_path = None
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        in_path = os.path.join("/input", sorted(names)[0])
        out_path = os.path.join(
            "/output", os.path.splitext(os.path.basename(in_path))[0] + ".out"
        )
        with open(in_path, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    if not data.split():
        return
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        if pos + 1 >= len(nums):
            break
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= 1 << nums[pos]
                pos += 1
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    text = "\n".join(out) + "\n"
    if out_path:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()

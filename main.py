#!/usr/bin/env python3
"""Set Cover Blitz entry: exact minimum set cover, fastest wins.

The batch arrives as one file: T instances, each "U M" followed by M
subset lines "k e1 ... ek".  For every instance we print the size of a
smallest cover of {0..U-1}, or -1 when some element is in no subset.

Solver outline (bitmasks throughout, U <= 40 fits one Python int):
  1. Reduction loop: take every set that alone covers an element
     (forced), then drop sets contained in another set; repeat.
  2. Relabel elements rarest-first, so the lowest set bit of the
     uncovered mask is always a hardest element to cover.
  3. Upper bound: greedy covers under a few tie-break rules, each
     pruned of redundant sets.
  4. Lower bounds: a packing of elements no two of which share a set,
     the largest set sizes, and dual weights from water-filling
     (quantized to integers so the bound stays exact).
  5. Branch and bound on the rarest uncovered element, discarding
     options that cannot beat the incumbent on gain or weight, with
     a transposition table on the uncovered mask.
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

    # Greedy covers give the incumbent; a few tie-break rules are tried
    # because which one wins depends on the instance shape.  Each cover
    # is then pruned: any set whose elements are all covered by the
    # others is dropped, repeatedly, until the cover is minimal.
    def greedy_cover(rank):
        uncovered = full
        picked = []
        while uncovered:
            winner = 0
            winner_key = None
            for cand in masks:
                fresh = (cand & uncovered).bit_count()
                if fresh:
                    key = rank(fresh, cand)
                    if winner_key is None or key > winner_key:
                        winner_key = key
                        winner = cand
            picked.append(winner)
            uncovered &= ~winner
        shrunk = True
        while shrunk:
            shrunk = False
            for i in range(len(picked)):
                others = 0
                for j, cand in enumerate(picked):
                    if j != i:
                        others |= cand
                if others == full:
                    picked.pop(i)
                    shrunk = True
                    break
        return len(picked)

    incumbent = greedy_cover(lambda fresh, cand: fresh)

    def packing(u):
        cnt = 0
        while u:
            b = u & -u
            cnt += 1
            u &= ~co[b.bit_length() - 1]
        return cnt

    cheap_bound = max(packing(full), -(-n // sizes[0]))
    if cheap_bound >= incumbent:
        return forced + incumbent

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
    weights = dual_weights(rate)
    total_weight = sum(weights)
    if -(-total_weight // SCALE) >= incumbent:
        return forced + incumbent
    # The bounds did not prove the greedy cover optimal yet: try the
    # other tie-break rules before paying for branch and bound.
    if incumbent > 1:
        incumbent = min(incumbent,
                        greedy_cover(lambda f, c: (f, -c.bit_count())))
        incumbent = min(incumbent,
                        greedy_cover(lambda f, c: (f * f, c.bit_count())))
        incumbent = min(incumbent,
                        greedy_cover(lambda f, c: (f / c.bit_count(), f)))
        if -(-total_weight // SCALE) >= incumbent:
            return forced + incumbent

    # Branch and bound: prove no cover beats the incumbent, or find one.
    best = [incumbent]
    visited = {}

    def search(uncovered, depth, weight_left):
        # Only a cover strictly smaller than the incumbent matters, so
        # `budget` counts how many more sets may still be spent.
        if not uncovered:
            if depth < best[0]:
                best[0] = depth
            return
        budget = best[0] - depth - 1
        if budget <= 0 or weight_left > budget * SCALE:
            return
        seen_at = visited.get(uncovered)
        if seen_at is not None and seen_at <= depth:
            return
        visited[uncovered] = depth
        remaining = uncovered.bit_count()
        if size_prefix[budget] < remaining:
            return
        # Packing bound on what is left: greedily take elements no two
        # of which share a set; each needs its own set in any cover.
        packed = 0
        rest = uncovered
        while rest:
            low = rest & -rest
            packed += 1
            if packed > budget:
                return
            rest &= ~co[low.bit_length() - 1]
        # The next set chosen must gain enough elements and enough
        # dual weight, or the remaining budget cannot finish the job.
        need_gain = remaining - size_prefix[budget - 1]
        need_weight = weight_left - (budget - 1) * SCALE
        # Branch on the rarest uncovered element (the lowest set bit,
        # after relabelling): some set covering it must be chosen.
        rarest = (uncovered & -uncovered).bit_length() - 1
        options = []
        for cand in elem_sets[rarest]:
            gain = cand & uncovered
            if gain.bit_count() < need_gain:
                continue
            gain_weight = 0
            bits = gain
            while bits:
                low = bits & -bits
                gain_weight += weights[low.bit_length() - 1]
                bits ^= low
            if gain_weight >= need_weight:
                options.append((gain_weight, gain))
        options.sort(reverse=True)
        tried = []
        for gain_weight, gain in options:
            if any(gain | prev == prev for prev in tried):
                continue  # an earlier option already covers this gain
            tried.append(gain)
            search(uncovered & ~gain, depth + 1, weight_left - gain_weight)

    search(full, 0, total_weight)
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
    # The whole batch is plain decimal integers, so one split and a
    # cursor walk is the fastest honest parser available.
    numbers = list(map(int, data.split()))
    cursor = 1
    answers = []
    for _ in range(numbers[0]):
        if cursor + 1 >= len(numbers):
            break
        universe, subset_count = numbers[cursor], numbers[cursor + 1]
        cursor += 2
        subsets = []
        for _ in range(subset_count):
            size = numbers[cursor]
            cursor += 1
            mask = 0
            for element in numbers[cursor:cursor + size]:
                mask |= 1 << element
            cursor += size
            subsets.append(mask)
        answers.append(str(solve_one(universe, subsets)))
    text = "\n".join(answers) + "\n"
    if out_path:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()

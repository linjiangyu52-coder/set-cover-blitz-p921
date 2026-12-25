"""Exact minimum set cover, least CPU.

Reads the single batch file in /input and writes answers to /output
(falling back to stdin/stdout when /input is absent, for local checks).

Method per instance: drop empty/duplicate/dominated subsets, take forced
subsets (an element in exactly one subset), drop dominated elements
(every subset covering some other element also covers it), split into
connected components, then for each component compute a greedy upper
bound and lower bounds (counting, element packing, dual-feasible
fractional packing weights), and prove the optimum with an
iterative-deepening decision search. Elements are renumbered rarest
first, so the lowest set bit of a remaining mask is its rarest element
and the packing bound walks only as many steps as it counts. The search
branches on a rare uncovered element; branch i takes candidate i and
excludes candidates 0..i-1, so the branches partition the covers.
"""
import os
import sys

SCALE = 1 << 20
MAXE = 40


def solve_instance(u, masks):
    full = (1 << u) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    return solve_target(full, masks)


def reduce_masks(target, masks):
    """Intersect with target, drop empty/duplicate/dominated subsets."""
    seen = set()
    uniq = []
    for m in masks:
        m &= target
        if m and m not in seen:
            seen.add(m)
            uniq.append(m)
    uniq.sort(key=int.bit_count, reverse=True)
    kept = []
    for m in uniq:
        dominated = False
        for k in kept:
            if m | k == k:
                dominated = True
                break
        if not dominated:
            kept.append(m)
    return kept


def solve_target(target, masks):
    total = 0
    while True:
        if target == 0:
            return total
        masks = reduce_masks(target, masks)
        if not masks:
            return -10 ** 9
        if masks[0] == target:
            return total + 1
        deg = [0] * MAXE
        cover = [[] for _ in range(MAXE)]
        cover_mask = [0] * MAXE
        for i, m in enumerate(masks):
            mm = m
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                deg[e] += 1
                cover[e].append(m)
                cover_mask[e] |= 1 << i
                mm ^= b
        elems = []
        forced = set()
        t = target
        while t:
            b = t & -t
            e = b.bit_length() - 1
            elems.append(e)
            if deg[e] == 1:
                forced.add(cover[e][0])
            t ^= b
        if forced:
            covered = 0
            for m in forced:
                covered |= m
            total += len(forced)
            target &= ~covered
            masks = [m for m in masks if m not in forced]
            continue
        # Dominated elements: f's covering subsets all cover e, so any
        # cover of the rest (which must cover f) covers e too.
        dominated = 0
        for e in elems:
            ce = cover_mask[e]
            for f in elems:
                if f != e:
                    cf = cover_mask[f]
                    if cf | ce == ce and (cf != ce or f < e):
                        dominated |= 1 << e
                        break
        if dominated:
            target &= ~dominated
            continue
        break

    # Connected components over elements (linked when sharing a subset).
    parent = list(range(MAXE))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for m in masks:
        first = -1
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            if first < 0:
                first = e
            else:
                ra, rb = find(first), find(e)
                if ra != rb:
                    parent[ra] = rb
            mm ^= b
    comps = {}
    for e in elems:
        r = find(e)
        comps[r] = comps.get(r, 0) | (1 << e)
    if len(comps) > 1:
        ans = total
        for comp in comps.values():
            ans += solve_target(comp, [m for m in masks if m & comp])
        return ans

    return total + solve_component(masks, elems, deg)


def solve_component(masks, elems, deg):
    # Renumber elements rarest first: new id = rank by degree.
    order = sorted(elems, key=lambda e: deg[e])
    rank = [0] * MAXE
    for new_id, e in enumerate(order):
        rank[e] = new_id
    u = len(order)
    new_masks = []
    for m in masks:
        nm = 0
        mm = m
        while mm:
            b = mm & -mm
            nm |= 1 << rank[b.bit_length() - 1]
            mm ^= b
        new_masks.append(nm)
    masks = new_masks
    target = (1 << u) - 1
    n = len(masks)
    max_size = max(m.bit_count() for m in masks)
    cover_idx = [[] for _ in range(u)]
    cover_mask = [0] * u
    conflict = [0] * u
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            cover_idx[e].append(i)
            cover_mask[e] |= 1 << i
            conflict[e] |= m
            mm ^= b
    sizes = [m.bit_count() for m in masks]
    for lst in cover_idx:
        lst.sort(key=lambda i: -sizes[i])

    def greedy(tie_seed):
        rem = target
        count = 0
        state = tie_seed
        while rem:
            best = 0
            best_gain = -1
            best_key = -1
            for m in masks:
                gain = (m & rem).bit_count()
                if gain > best_gain:
                    best_gain = gain
                    best = m
                    if tie_seed:
                        state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                        best_key = state >> 32
                elif gain == best_gain and tie_seed:
                    state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                    key = state >> 32
                    if key > best_key:
                        best_key = key
                        best = m
            rem &= ~best
            count += 1
        return count

    upper = greedy(0)
    lower = -(-u // max_size)

    # Packing lower bound: elements pairwise sharing no subset, rarest first.
    avail = target
    packing = 0
    while avail:
        b = avail & -avail
        packing += 1
        avail &= ~conflict[b.bit_length() - 1]
    if packing > lower:
        lower = packing

    # Dual-feasible weights under several element orders; keep the heavier.
    dual_orders = [list(range(u)), list(range(u - 1, -1, -1))]
    for seed in (3, 11, 23, 41, 67, 89):
        perm = list(range(u))
        state = seed
        for i in range(u - 1, 0, -1):
            state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            j = (state >> 32) % (i + 1)
            perm[i], perm[j] = perm[j], perm[i]
        dual_orders.append(perm)
    best_weight = None
    best_wsum = -1
    for elem_order in dual_orders:
        residual = [SCALE] * n
        weight = [0] * u
        for e in elem_order:
            w = SCALE
            for i in cover_idx[e]:
                if residual[i] < w:
                    w = residual[i]
            weight[e] = w
            if w:
                for i in cover_idx[e]:
                    residual[i] -= w
        s = sum(weight)
        if s > best_wsum:
            best_wsum = s
            best_weight = weight
    dual_lb = -(-best_wsum // SCALE)
    if dual_lb > lower:
        lower = dual_lb
    if lower >= upper:
        return upper

    for seed in (1, 7, 29, 97):
        g = greedy(seed)
        if g < upper:
            upper = g
            if upper <= lower:
                return upper

    weight = best_weight

    def dfs(rem, k, wsum, rem_pc, excluded):
        if rem == 0:
            return True
        if k == 0 or wsum > k * SCALE or rem_pc > k * max_size:
            return False
        # Packing bound on the remaining elements (rarest = lowest bit).
        avail = rem
        cnt = 0
        while avail:
            b = avail & -avail
            cnt += 1
            if cnt > k:
                return False
            avail &= ~conflict[b.bit_length() - 1]
        # Branch element: among the rarest few remaining, fewest available
        # covering subsets.
        branch_e = -1
        branch_deg = 1 << 30
        not_excl = ~excluded
        t = rem
        seen_e = 0
        while t:
            b = t & -t
            e = b.bit_length() - 1
            d = (cover_mask[e] & not_excl).bit_count()
            if d < branch_deg:
                branch_deg = d
                branch_e = e
                if d <= 2:
                    break
            seen_e += 1
            if seen_e >= 6:
                break
            t ^= b
        if branch_deg == 0:
            return False
        if k == 1:
            for i in cover_idx[branch_e]:
                if not excluded >> i & 1 and masks[i] & rem == rem:
                    return True
            return False
        cands = []
        for i in cover_idx[branch_e]:
            if excluded >> i & 1:
                continue
            inter = masks[i] & rem
            dominated = False
            for _, kept_inter in cands:
                if inter | kept_inter == kept_inter:
                    dominated = True
                    break
            if not dominated:
                cands.append((i, inter))
        cands.sort(key=lambda x: -x[1].bit_count())
        excl_before = excluded
        for i, inter in cands:
            w_cover = 0
            mm = inter
            while mm:
                b = mm & -mm
                w_cover += weight[b.bit_length() - 1]
                mm ^= b
            if dfs(rem & ~masks[i], k - 1, wsum - w_cover,
                   rem_pc - inter.bit_count(), excl_before | (1 << i)):
                return True
            excl_before |= 1 << i
        return False

    k = lower
    while k < upper:
        if dfs(target, k, best_wsum, u, 0):
            return k
        k += 1
    return upper


def main():
    data = None
    out_path = None
    if os.path.isdir("/input"):
        names = [nm for nm in os.listdir("/input") if nm.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join("/input", name), "rb") as fh:
                data = fh.read()
            os.makedirs("/output", exist_ok=True)
            out_path = os.path.join("/output", name[:-3] + ".out")
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    pos = 1
    answers = []
    for _ in range(nums[0]):
        u = nums[pos]
        m_count = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(m_count):
            k = nums[pos]
            pos += 1
            mask = 0
            for j in range(pos, pos + k):
                mask |= 1 << nums[j]
            pos += k
            masks.append(mask)
        answers.append(str(solve_instance(u, masks)))
    text = "\n".join(answers) + "\n"
    if out_path:
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()

import os
import sys

TABLE = b"1" * 35 + b"0" + b"1" * 220
WALL01 = b"\x00" * 35 + b"\x01" + b"\x00" * 220
REVBYTE = bytes((0,128,64,192,32,160,96,224,16,144,80,208,48,176,112,240,8,136,72,200,40,168,104,232,24,152,88,216,56,184,120,248,4,132,68,196,36,164,100,228,20,148,84,212,52,180,116,244,12,140,76,204,44,172,108,236,28,156,92,220,60,188,124,252,2,130,66,194,34,162,98,226,18,146,82,210,50,178,114,242,10,138,74,202,42,170,106,234,26,154,90,218,58,186,122,250,6,134,70,198,38,166,102,230,22,150,86,214,54,182,118,246,14,142,78,206,46,174,110,238,30,158,94,222,62,190,126,254,1,129,65,193,33,161,97,225,17,145,81,209,49,177,113,241,9,137,73,201,41,169,105,233,25,153,89,217,57,185,121,249,5,133,69,197,37,165,101,229,21,149,85,213,53,181,117,245,13,141,77,205,45,173,109,237,29,157,93,221,61,189,125,253,3,131,67,195,35,163,99,227,19,147,83,211,51,179,115,243,11,139,75,203,43,171,107,235,27,155,91,219,59,187,123,251,7,135,71,199,39,167,103,231,23,151,87,215,55,183,119,247,15,143,79,207,47,175,111,239,31,159,95,223,63,191,127,255))
GEO_CACHE = {}


def bit_reverse(x, n):
    bl = (x.bit_length() + 7) >> 3
    if bl == 0:
        return 0
    y = int.from_bytes(x.to_bytes(bl, "little").translate(REVBYTE)[::-1], "little")
    sh = (bl << 3) - n
    if sh > 0:
        return y >> sh
    if sh < 0:
        return y << (-sh)
    return y


def geometry(r, c):
    key = (r, c)
    g = GEO_CACHE.get(key)
    if g is None:
        n = r * c
        full = (1 << n) - 1
        col0 = full // ((1 << c) - 1)
        g = (full, full ^ col0, full ^ (col0 << (c - 1)))
        GEO_CACHE[key] = g
    return g


def monotone_path(grid, c, s, e, sr, sc, er, ec, manhattan, allow_dfs):
    # Search only moves that reduce Manhattan distance by 1.
    # If a path is found its length equals manhattan, hence optimal.
    rdir = 1 if er > sr else -1
    cdir = 1 if ec > sc else -1
    for pref in (0, 1, 2):
        cur = s
        cr = sr
        cc = sc
        while cur != e:
            row_first = pref == 1 or (pref == 0 and abs(er - cr) >= abs(ec - cc))
            moved = False
            if row_first:
                if cr != er and grid[cur + rdir * c] != 35:
                    cur += rdir * c
                    cr += rdir
                    moved = True
                elif cc != ec and grid[cur + cdir] != 35:
                    cur += cdir
                    cc += cdir
                    moved = True
            else:
                if cc != ec and grid[cur + cdir] != 35:
                    cur += cdir
                    cc += cdir
                    moved = True
                elif cr != er and grid[cur + rdir * c] != 35:
                    cur += rdir * c
                    cr += rdir
                    moved = True
            if not moved:
                break
        if cur == e:
            return True
    if not allow_dfs:
        return False
    # Depth-first search over monotone moves, with a deterministic cap.
    seen = bytearray(len(grid))
    seen[s] = 1
    stack = [s]
    cap = manhattan + 32
    steps = 0
    while stack:
        cur = stack.pop()
        steps += 1
        if steps > cap:
            return False
        cr, cc = divmod(cur, c)
        if cc != ec:
            nb = cur + cdir
            if grid[nb] != 35 and not seen[nb]:
                if nb == e:
                    return True
                seen[nb] = 1
                stack.append(nb)
        if cr != er:
            nb = cur + rdir * c
            if grid[nb] != 35 and not seen[nb]:
                if nb == e:
                    return True
                seen[nb] = 1
                stack.append(nb)
    return False


def cell_bidi(grid, r, c, s, e):
    # Bidirectional breadth-first search on a padded flat grid, expanding
    # the smaller frontier one layer at a time. Mark bytes: 0 = open and
    # unvisited, 1 = wall, 2 = reached from S, 3 = reached from E.
    from array import array
    w = c + 2
    size = w * (r + 2)
    padded = bytearray(b"#" * size)
    for row in range(r):
        start = (row + 1) * w + 1
        padded[start:start + c] = grid[row * c:(row + 1) * c]
    mark = bytearray(padded.translate(WALL01))
    dist = array("i", bytes(4 * size))
    sr, sc = divmod(s, c)
    er, ec = divmod(e, c)
    sp = (sr + 1) * w + sc + 1
    ep = (er + 1) * w + ec + 1
    mark[sp] = 2
    mark[ep] = 3
    fa = [sp]
    fb = [ep]
    da = 0
    db = 0
    best = 1 << 30
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            nd = da
            nxt = []
            append = nxt.append
            for cur in fa:
                nb = cur - 1
                m = mark[nb]
                if m == 0:
                    mark[nb] = 2
                    dist[nb] = nd
                    append(nb)
                elif m == 3:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
                nb = cur + 1
                m = mark[nb]
                if m == 0:
                    mark[nb] = 2
                    dist[nb] = nd
                    append(nb)
                elif m == 3:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
                nb = cur - w
                m = mark[nb]
                if m == 0:
                    mark[nb] = 2
                    dist[nb] = nd
                    append(nb)
                elif m == 3:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
                nb = cur + w
                m = mark[nb]
                if m == 0:
                    mark[nb] = 2
                    dist[nb] = nd
                    append(nb)
                elif m == 3:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
            fa = nxt
        else:
            db += 1
            nd = db
            nxt = []
            append = nxt.append
            for cur in fb:
                nb = cur - 1
                m = mark[nb]
                if m == 0:
                    mark[nb] = 3
                    dist[nb] = nd
                    append(nb)
                elif m == 2:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
                nb = cur + 1
                m = mark[nb]
                if m == 0:
                    mark[nb] = 3
                    dist[nb] = nd
                    append(nb)
                elif m == 2:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
                nb = cur - w
                m = mark[nb]
                if m == 0:
                    mark[nb] = 3
                    dist[nb] = nd
                    append(nb)
                elif m == 2:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
                nb = cur + w
                m = mark[nb]
                if m == 0:
                    mark[nb] = 3
                    dist[nb] = nd
                    append(nb)
                elif m == 2:
                    cand = nd + dist[nb]
                    if cand < best:
                        best = cand
            fb = nxt
        if da + db >= best:
            return best
    return best if best < (1 << 30) else -1


def bitset_solve(grid, r, c, s, e, sr, sc, er, ec, manhattan, mask, rev,
                 nc0, ncl, switch_ok, open_count):
    # Bit-parallel BFS. The main search expands from the endpoint
    # closer to its coordinate origin (the low index in normal
    # coordinates, or the high index in reversed-bit coordinates),
    # so its frontier integers stay small while they grow. First the
    # other endpoint expands in the opposite coordinates while its
    # frontier is pocket-sized: a walled pocket exhausts in that
    # phase, and the visited set it leaves behind shortens the main
    # search. The main search may hand over to the bidirectional
    # cell search when its frontier stays narrow on a winding maze,
    # where per-layer big-integer work is wasted.
    n = r * c
    if s < e:
        lo, hi = s, e
        lor, loc, hir, hic = sr, sc, er, ec
    else:
        lo, hi = e, s
        lor, loc, hir, hic = er, ec, sr, sc
    if lo <= n - 1 - hi:
        main_mask, guard_mask = mask, rev
        main_start = lo
        guard_start = n - 1 - hi
        main_rev = False
        tr, tc = hir, hic
    else:
        main_mask, guard_mask = rev, mask
        main_start = n - 1 - hi
        guard_start = lo
        main_rev = True
        tr, tc = lor, loc
    fb = 1 << guard_start
    rem_b = guard_mask ^ fb
    main_bit_guard = 1 << (n - 1 - main_start)
    db = 0
    while db < 32:
        fb = (((fb & nc0) >> 1) | ((fb & ncl) << 1) | (fb >> c) | (fb << c)) & rem_b
        db += 1
        if fb & main_bit_guard:
            return db
        if not fb:
            return -1
        rem_b ^= fb
        if fb.bit_count() > 32:
            break
    fa = 1 << main_start
    rem_a = main_mask ^ fa
    da = 0
    thresh = manhattan - db
    vb = None
    width_sum = 0
    width_cnt = 0
    layer_cost = 0.9 + n * 0.00018
    while True:
        fa = (((fa & nc0) >> 1) | ((fa & ncl) << 1) | (fa >> c) | (fa << c)) & rem_a
        da += 1
        if da >= thresh:
            if vb is None:
                vb = bit_reverse(guard_mask ^ rem_b, n)
            if fa & vb:
                return da + db
        if not fa:
            return -1
        rem_a ^= fa
        if switch_ok:
            if da % 8 == 0:
                width_sum += fa.bit_count()
                width_cnt += 1
            if da == 40 or da == 64 or (da >= 96 and da % 32 == 0):
                avg_w = width_sum / width_cnt if width_cnt else 99.0
                if da >= manhattan and avg_w <= 1.6:
                    return cell_bidi(grid, r, c, s, e)
                if da >= 96 and avg_w <= 128.0:
                    # Estimate the full distance from how much Manhattan
                    # progress the frontier has made; hand over when the
                    # remaining bit-parallel layers cost more than a
                    # fresh bidirectional cell search.
                    best_m = 1 << 30
                    f = fa
                    while f:
                        lsb = f & -f
                        idx = lsb.bit_length() - 1
                        if main_rev:
                            idx = n - 1 - idx
                        rr, cc = divmod(idx, c)
                        d = abs(rr - tr) + abs(cc - tc)
                        if d < best_m:
                            best_m = d
                        f ^= lsb
                    progress = manhattan - best_m
                    if progress > 0:
                        d_est = da + best_m * da / progress
                    else:
                        d_est = da + best_m * 20
                    if (d_est - da) * layer_cost > open_count * 0.22 + 200.0:
                        return cell_bidi(grid, r, c, s, e)


def cell_bfs(grid, r, c, s, e):
    # Breadth-first search on a padded flat grid. State bytes: 0 = open
    # and unvisited, 1 = wall or visited.
    w = c + 2
    size = w * (r + 2)
    padded = bytearray(b"#" * size)
    for row in range(r):
        start = (row + 1) * w + 1
        padded[start:start + c] = grid[row * c:(row + 1) * c]
    st = bytearray(padded.translate(WALL01))
    sr, sc = divmod(s, c)
    er, ec = divmod(e, c)
    sp = (sr + 1) * w + sc + 1
    ep = (er + 1) * w + ec + 1
    st[sp] = 1
    q = [sp]
    append = q.append
    head = 0
    dist = 0
    while head < len(q):
        layer_end = len(q)
        dist += 1
        while head < layer_end:
            cur = q[head]
            head += 1
            nb = cur - 1
            if st[nb] == 0:
                if nb == ep:
                    return dist
                st[nb] = 1
                append(nb)
            nb = cur + 1
            if st[nb] == 0:
                if nb == ep:
                    return dist
                st[nb] = 1
                append(nb)
            nb = cur - w
            if st[nb] == 0:
                if nb == ep:
                    return dist
                st[nb] = 1
                append(nb)
            nb = cur + w
            if st[nb] == 0:
                if nb == ep:
                    return dist
                st[nb] = 1
                append(nb)
    return -1


def corridor_solve(grid, r, c, s, e, open_mask, deg2_mask):
    # A* over junction cells. Edges are degree-2 chains, walked only
    # when an endpoint junction is expanded; straight runs longer
    # than a few cells are finished with a byte search instead of
    # stepping cell by cell.
    from _heapq import heappush, heappop
    w = c + 2
    size = w * (r + 2)
    padded = bytearray(b"#" * size)
    for row in range(r):
        start = (row + 1) * w + 1
        padded[start:start + c] = grid[row * c:(row + 1) * c]
    state = bytearray(padded.translate(WALL01))
    node_mask = (open_mask & ~deg2_mask) | (1 << s) | (1 << e)
    node_id = [-1] * size
    nodes = []
    heur = []
    er, ec = divmod(e, c)
    m = node_mask
    while m:
        lsb = m & -m
        idx = lsb.bit_length() - 1
        nr, nc = divmod(idx, c)
        pidx = (nr + 1) * w + nc + 1
        node_id[pidx] = len(nodes)
        nodes.append(pidx)
        heur.append(abs(nr - er) + abs(nc - ec))
        state[pidx] = 2
        m ^= lsb
    nnodes = len(nodes)
    adj = [[] for _ in range(nnodes)]
    built = bytearray(nnodes)
    start = node_id[(s // c + 1) * w + s % c + 1]
    goal = node_id[(e // c + 1) * w + e % c + 1]
    dist = [-1] * nnodes
    dist[start] = 0
    heap = [(heur[start], 0, start)]
    ONE = b"\x01"
    TWO = b"\x02"
    while heap:
        f, d, u = heappop(heap)
        if d != dist[u]:
            continue
        if u == goal:
            return d
        if not built[u]:
            built[u] = 1
            upos = nodes[u]
            au = adj[u]
            for off in (-1, 1, -w, w):
                v = upos + off
                stv = state[v]
                if stv == 1:
                    continue
                if stv == 2:
                    vid = node_id[v]
                    if not built[vid]:
                        au.append((vid, 1))
                        adj[vid].append((u, 1))
                    continue
                state[v] = 1
                cur = v
                dir_off = off
                steps = 1
                run = 0
                while True:
                    nb = cur + dir_off
                    stv = state[nb]
                    if stv == 0:
                        cur = nb
                        steps += 1
                        state[cur] = 1
                        run += 1
                        if run == 6:
                            if dir_off == 1:
                                i1 = state.find(ONE, cur + 1)
                                i2 = state.find(TWO, cur + 1)
                                t = i1 if i2 < 0 or (0 <= i1 < i2) else i2
                                if t > cur + 1:
                                    state[cur + 1:t] = ONE * (t - cur - 1)
                                    steps += t - cur - 1
                                    cur = t - 1
                                if state[t] == 2:
                                    cur = t
                                    steps += 1
                                    break
                                run = 0
                            elif dir_off == -1:
                                i1 = state.rfind(ONE, 0, cur)
                                i2 = state.rfind(TWO, 0, cur)
                                t = i1 if i1 > i2 else i2
                                if t < cur - 1:
                                    state[t + 1:cur] = ONE * (cur - t - 1)
                                    steps += cur - t - 1
                                    cur = t + 1
                                if state[t] == 2:
                                    cur = t
                                    steps += 1
                                    break
                                run = 0
                            elif dir_off == w:
                                col = state[cur::w]
                                i1 = col.find(ONE, 1)
                                i2 = col.find(TWO, 1)
                                t = i1 if i2 < 0 or (0 <= i1 < i2) else i2
                                if t > 1:
                                    state[cur + w:cur + t * w:w] = ONE * (t - 1)
                                    steps += t - 1
                                    cur += (t - 1) * w
                                if col[t] == 2:
                                    cur += w
                                    steps += 1
                                    break
                                run = 0
                            else:
                                col = state[cur::-w]
                                i1 = col.find(ONE, 1)
                                i2 = col.find(TWO, 1)
                                t = i1 if i2 < 0 or (0 <= i1 < i2) else i2
                                if t > 1:
                                    state[cur - w:cur - t * w:-w] = ONE * (t - 1)
                                    steps += t - 1
                                    cur -= (t - 1) * w
                                if col[t] == 2:
                                    cur -= w
                                    steps += 1
                                    break
                                run = 0
                        continue
                    if stv == 2:
                        cur = nb
                        steps += 1
                        break
                    run = 0
                    if dir_off == 1 or dir_off == -1:
                        nb = cur - w
                        if state[nb] != 1:
                            dir_off = -w
                            cur = nb
                            steps += 1
                            if state[cur] == 2:
                                break
                            state[cur] = 1
                            continue
                        dir_off = w
                        cur += w
                        steps += 1
                        if state[cur] == 2:
                            break
                        state[cur] = 1
                        continue
                    nb = cur - 1
                    if state[nb] != 1:
                        dir_off = -1
                        cur = nb
                        steps += 1
                        if state[cur] == 2:
                            break
                        state[cur] = 1
                        continue
                    dir_off = 1
                    cur += 1
                    steps += 1
                    if state[cur] == 2:
                        break
                    state[cur] = 1
                vid = node_id[cur]
                au.append((vid, steps))
                adj[vid].append((u, steps))
        for v, weight in adj[u]:
            nd = d + weight
            if dist[v] < 0 or nd < dist[v]:
                dist[v] = nd
                heappush(heap, (nd + heur[v], nd, v))
    return -1


def solve_maze(grid, r, c):
    s = grid.find(b"S")
    e = grid.find(b"E")
    sr, sc = divmod(s, c)
    er, ec = divmod(e, c)
    manhattan = abs(sr - er) + abs(sc - ec)
    if manhattan == 1:
        return 1
    n = r * c
    if n > 700:
        # Estimate the open fraction from a middle slice to gate the
        # monotone attempt; the exact count comes from the mask below.
        mid = n // 2
        sample = grid[mid:mid + 1024]
        walls = sample.count(b"#") * 100
        if walls <= len(sample) * 32:
            if monotone_path(grid, c, s, e, sr, sc, er, ec, manhattan,
                             walls <= len(sample) * 20):
                return manhattan
    full, nc0, ncl = geometry(r, c)
    rev = int(grid.translate(TABLE), 2)
    mask = bit_reverse(rev, n)
    open_count = mask.bit_count()
    if n <= 700 or open_count * 100 > n * 65:
        return bitset_solve(grid, r, c, s, e, sr, sc, er, ec, manhattan,
                            mask, rev, nc0, ncl, False, open_count)
    has_left = (mask << 1) & nc0
    has_right = (mask >> 1) & ncl
    has_up = (mask << c) & full
    has_down = mask >> c
    ge3 = ((has_left & has_right & (has_up | has_down))
           | (has_up & has_down & (has_left | has_right)))
    if (open_count - (mask & ge3).bit_count()) * 100 < open_count * 40:
        return bitset_solve(grid, r, c, s, e, sr, sc, er, ec, manhattan,
                            mask, rev, nc0, ncl, False, open_count)
    ge2 = ((has_left & has_right) | (has_up & has_down)
           | ((has_left | has_right) & (has_up | has_down)))
    deg2_mask = mask & ge2 & ~ge3
    corridor_count = deg2_mask.bit_count()
    if corridor_count * 100 >= open_count * 97 or (
            corridor_count * 100 >= open_count * 85
            and (open_count - corridor_count) * 100 <= open_count * 8):
        return corridor_solve(grid, r, c, s, e, mask, deg2_mask)
    if corridor_count * 100 >= open_count * 85:
        return cell_bfs(grid, r, c, s, e)
    return bitset_solve(grid, r, c, s, e, sr, sc, er, ec, manhattan,
                        mask, rev, nc0, ncl,
                        corridor_count * 100 >= open_count * 40 and n >= 4000,
                        open_count)


def solve(data):
    toks = data.split()
    if not toks:
        return b""
    t = int(toks[0])
    idx = 1
    out = []
    append = out.append
    for _ in range(t):
        r = int(toks[idx])
        c = int(toks[idx + 1])
        idx += 2
        grid = b"".join(toks[idx:idx + r])
        idx += r
        append(str(solve_maze(grid, r, c)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = "/input"
    name = None
    if os.path.isdir(in_dir):
        names = os.listdir(in_dir)
        if names:
            names.sort()
            name = names[0]
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        stem = name[:-3] if name.endswith(".in") else name
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", stem + ".out"), "wb") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(solve(data))


if __name__ == "__main__":
    main()

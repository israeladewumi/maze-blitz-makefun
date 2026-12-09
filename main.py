import os
import sys

TABLE = b"1" * 35 + b"0" + b"1" * 220
WALL01 = b"\x00" * 35 + b"\x01" + b"\x00" * 220
REV4 = (0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15)
REVBYTE = bytes((REV4[i & 15] << 4) | REV4[i >> 4] for i in range(256))
GEO_CACHE = {}


def bit_reverse(x, n):
    bl = (x.bit_length() + 7) >> 3
    if bl == 0:
        return 0
    y = int.from_bytes(x.to_bytes(bl, "little").translate(REVBYTE)[::-1], "little")
    sh = (bl << 3) - n
    return y >> sh if sh >= 0 else y << (-sh)


def geometry(r, c):
    g = GEO_CACHE.get((r, c))
    if g is None:
        n = r * c
        full = (1 << n) - 1
        col0 = full // ((1 << c) - 1)
        g = (full, full ^ col0, full ^ (col0 << (c - 1)))
        GEO_CACHE[(r, c)] = g
    return g


def padded_state(grid, r, c):
    # Wall-padded flat grid as a bytearray (1 = wall, 0 = open).
    w = c + 2
    padded = bytearray(b"#" * (w * (r + 2)))
    for row in range(r):
        start = (row + 1) * w + 1
        padded[start:start + c] = grid[row * c:(row + 1) * c]
    return bytearray(padded.translate(WALL01)), w


def monotone_path(grid, c, s, e, sr, sc, er, ec, manhattan, allow_dfs):
    # Moves that reduce Manhattan distance by 1 only: a path found
    # this way has length = manhattan, hence optimal. Greedy walk
    # first (larger remaining delta preferred), then capped DFS.
    rdir = 1 if er > sr else -1
    cdir = 1 if ec > sc else -1
    roff = rdir * c
    cur = s
    dr = abs(er - sr)
    dc = abs(ec - sc)
    while cur != e:
        if dr >= dc:
            if dr and grid[cur + roff] != 35:
                cur += roff
                dr -= 1
                continue
            if dc and grid[cur + cdir] != 35:
                cur += cdir
                dc -= 1
                continue
            break
        if dc and grid[cur + cdir] != 35:
            cur += cdir
            dc -= 1
            continue
        if dr and grid[cur + roff] != 35:
            cur += roff
            dr -= 1
            continue
        break
    if cur == e:
        return True
    if not allow_dfs:
        return False
    seen = bytearray(len(grid))
    seen[s] = 1
    stack = [(s, abs(er - sr), abs(ec - sc))]
    cap = manhattan + 16
    steps = 0
    while stack:
        cur, dr, dc = stack.pop()
        steps += 1
        if steps > cap:
            return False
        branches = ((cdir, dr, dc - 1, dc), (roff, dr - 1, dc, dr))
        if dr < dc:
            branches = branches[::-1]
        for off, ndr, ndc, guard in branches:
            if guard:
                nb = cur + off
                if grid[nb] != 35 and not seen[nb]:
                    if nb == e:
                        return True
                    seen[nb] = 1
                    stack.append((nb, ndr, ndc))
    return False


def cell_bidi(grid, r, c, s, e):
    # Bidirectional BFS expanding the smaller frontier per layer.
    # Marks: 0 open, 1 wall, 2 from S, 3 from E. Visited sets
    # first intersect exactly when da + db reaches the true
    # distance, so first contact answers da + db.
    mark, w = padded_state(grid, r, c)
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
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            front, own, other = fa, 2, 3
        else:
            db += 1
            front, own, other = fb, 3, 2
        nxt = []
        append = nxt.append
        met = False
        for cur in front:
            nb = cur - 1
            m = mark[nb]
            if m == 0:
                mark[nb] = own
                append(nb)
            elif m == other:
                met = True
            nb = cur + 1
            m = mark[nb]
            if m == 0:
                mark[nb] = own
                append(nb)
            elif m == other:
                met = True
            nb = cur - w
            m = mark[nb]
            if m == 0:
                mark[nb] = own
                append(nb)
            elif m == other:
                met = True
            nb = cur + w
            m = mark[nb]
            if m == 0:
                mark[nb] = own
                append(nb)
            elif m == other:
                met = True
        if met:
            return da + db
        if own == 2:
            fa = nxt
        else:
            fb = nxt
    return -1


def bitset_solve(grid, r, c, s, e, manhattan, mask, rev, nc0, ncl, switch_ok):
    # Bit-parallel BFS from the endpoint closer to its coordinate
    # origin, so frontier integers stay small while growing. A few
    # probe layers run first: a narrow frontier there means this
    # side's component is small, so the search just continues and
    # dies or reaches the far endpoint on its own. Otherwise the
    # far endpoint expands in opposite coordinates while
    # pocket-sized (a walled pocket exhausts there; its visited
    # set then shortens the main search). A narrow frontier on a
    # winding maze hands over to the bidirectional cell search.
    n = r * c
    lo, hi = (s, e) if s < e else (e, s)
    if lo <= n - 1 - hi:
        main_mask, guard_mask = mask, rev
        main_start = lo
        guard_start = n - 1 - hi
    else:
        main_mask, guard_mask = rev, mask
        main_start = n - 1 - hi
        guard_start = lo
    guard_bit = 1 << (n - 1 - guard_start)
    fa = 1 << main_start
    rem_a = main_mask ^ fa
    da = 0
    while da < 6:
        fa = (((fa & nc0) >> 1) | ((fa & ncl) << 1) | (fa >> c) | (fa << c)) & rem_a
        da += 1
        if da >= manhattan and fa & guard_bit:
            return da
        if not fa:
            return -1
        rem_a ^= fa
    db = 0
    vb = None
    if fa.bit_count() > 10:
        fb = 1 << guard_start
        rem_b = guard_mask ^ fb
        main_bit_guard = 1 << (n - 1 - main_start)
        while db < 40:
            fb = (((fb & nc0) >> 1) | ((fb & ncl) << 1) | (fb >> c) | (fb << c)) & rem_b
            db += 1
            if fb & main_bit_guard:
                return db
            if not fb:
                return -1
            rem_b ^= fb
            if db % 2 == 0 and fb.bit_count() > 24:
                break
        vb = bit_reverse(guard_mask ^ rem_b, n)
        if fa & vb:
            # Probe and guard frontiers already meet: replay the
            # main layers so contact is caught at the exact layer.
            fa = 1 << main_start
            rem_a = main_mask ^ fa
            da = 0
    thresh = manhattan - db
    target = vb if vb is not None else guard_bit
    width_sum = 0
    width_cnt = 0
    while True:
        fa = (((fa & nc0) >> 1) | ((fa & ncl) << 1) | (fa >> c) | (fa << c)) & rem_a
        da += 1
        if da >= thresh and fa & target:
            return da + db
        if not fa:
            return -1
        rem_a ^= fa
        if switch_ok:
            if da % 16 == 0:
                width_sum += fa.bit_count()
                width_cnt += 1
            if da == 48 or (da >= 96 and da % 32 == 0):
                avg_w = width_sum / width_cnt if width_cnt else 99.0
                if da >= manhattan and avg_w <= 1.6:
                    return cell_bidi(grid, r, c, s, e)
                if da >= 3 * manhattan and avg_w <= 24.0:
                    return cell_bidi(grid, r, c, s, e)


def cell_bfs(grid, r, c, s, e):
    # BFS on a padded flat grid (0 = open, 1 = wall or visited).
    st, w = padded_state(grid, r, c)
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
                st[nb] = 1
                append(nb)
            nb = cur + 1
            if st[nb] == 0:
                st[nb] = 1
                append(nb)
            nb = cur - w
            if st[nb] == 0:
                st[nb] = 1
                append(nb)
            nb = cur + w
            if st[nb] == 0:
                st[nb] = 1
                append(nb)
        if st[ep]:
            return dist
    return -1


def corridor_solve(grid, r, c, s, e, open_mask, deg2_mask):
    # A* over junction cells; degree-2 chains are walked lazily as
    # weighted edges, long straight runs finished by byte search.
    from _heapq import heappush, heappop
    state, w = padded_state(grid, r, c)
    node_mask = (open_mask & ~deg2_mask) | (1 << s) | (1 << e)
    node_id = [-1] * len(state)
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
    heap = [(heur[start] << 28) | start]
    ONE = b"\x01"
    TWO = b"\x02"
    while heap:
        key = heappop(heap)
        u = key & 16383
        d = (key >> 14) & 16383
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
                            if dir_off == 1 or dir_off == -1:
                                if dir_off == 1:
                                    i1 = state.find(ONE, cur + 1)
                                    i2 = state.find(TWO, cur + 1)
                                    t = i1 if i2 < 0 or (0 <= i1 < i2) else i2
                                    lo_i, hi_i = cur + 1, t
                                else:
                                    i1 = state.rfind(ONE, 0, cur)
                                    i2 = state.rfind(TWO, 0, cur)
                                    t = i1 if i1 > i2 else i2
                                    lo_i, hi_i = t + 1, cur
                                if hi_i > lo_i:
                                    state[lo_i:hi_i] = ONE * (hi_i - lo_i)
                                    steps += hi_i - lo_i
                                    cur = hi_i - 1 if dir_off == 1 else lo_i
                                if state[t] == 2:
                                    cur = t
                                    steps += 1
                                    break
                            else:
                                col = state[cur::dir_off]
                                i1 = col.find(ONE, 1)
                                i2 = col.find(TWO, 1)
                                t = i1 if i2 < 0 or (0 <= i1 < i2) else i2
                                if t > 1:
                                    state[cur + dir_off:cur + t * dir_off:dir_off] = ONE * (t - 1)
                                    steps += t - 1
                                    cur += (t - 1) * dir_off
                                if col[t] == 2:
                                    cur += dir_off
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
                        p1, p2 = -w, w
                    else:
                        p1, p2 = -1, 1
                    nb = cur + p1
                    if state[nb] != 1:
                        dir_off = p1
                        cur = nb
                    else:
                        dir_off = p2
                        cur += p2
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
                heappush(heap, ((nd + heur[v]) << 28) | (nd << 14) | v)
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
        # Gate the monotone attempt on a sampled open fraction.
        mid = n // 2
        sample = grid[mid:mid + 1024]
        walls = sample.count(b"#") * 100
        if walls <= len(sample) * 32:
            if monotone_path(grid, c, s, e, sr, sc, er, ec, manhattan,
                             walls > len(sample) * 12):
                return manhattan
    full, nc0, ncl = geometry(r, c)
    rev = int(grid.translate(TABLE), 2)
    mask = bit_reverse(rev, n)
    open_count = mask.bit_count()
    if n <= 700 or open_count * 100 > n * 65:
        return bitset_solve(grid, r, c, s, e, manhattan, mask, rev, nc0, ncl, False)
    has_left = (mask << 1) & nc0
    has_right = (mask >> 1) & ncl
    has_up = (mask << c) & full
    has_down = mask >> c
    ge3 = ((has_left & has_right & (has_up | has_down))
           | (has_up & has_down & (has_left | has_right)))
    if (open_count - (mask & ge3).bit_count()) * 100 < open_count * 40:
        return bitset_solve(grid, r, c, s, e, manhattan, mask, rev, nc0, ncl, False)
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
    return bitset_solve(grid, r, c, s, e, manhattan, mask, rev, nc0, ncl,
                        corridor_count * 100 >= open_count * 40 and n >= 4000)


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

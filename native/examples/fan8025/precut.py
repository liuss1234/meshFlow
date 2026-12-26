"""Quality-constrained port fitting, before committing a section to the mesh.

Coordinates in mm. The opposite footprint and the rim are immutable. Each
candidate is clipped on a private stencil, including edge propagation. Use
both the native distinct-vertex centre and the FV volume centroid. The latter
alone misses the interpolation-weight failure caused by new edge vertices.
"""

from collections import defaultdict
import numpy as np
import shapely as sh


def dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def norm(a):
    return np.sqrt(dot(a, a))


def _geometry(x, rows, owner, neighbour, active, nc):
    """Signed face moments and finite-volume cell centres for a local shell."""
    sizes = np.fromiter(map(len, rows), int)
    starts = np.cumsum(sizes) - sizes
    vertices = np.concatenate(rows)
    fid = np.repeat(np.arange(len(rows)), sizes)
    points = x[vertices]
    q = np.roll(points, -1, axis=0)
    q[starts + sizes - 1] = points[starts]

    def face_sum(a):
        return np.add.reduceat(a, starts, axis=0)

    mid = face_sum(points) / sizes[:, None]
    u = points - mid[fid]
    v = q - mid[fid]
    cross = np.cross(u, v)
    vector = face_sum(cross) * 0.5
    area = norm(vector)
    if np.any(area < 1e-15):
        raise ValueError("vanishing preview face")
    normal = vector / area[:, None]
    fc = mid + face_sum((u + v) * dot(cross, normal[fid])[:, None]) / (6 * area[:, None])
    # Each selected cell has its entire shell, including propagated splits
    # from its neighbours. Recompute distinct vertices after each trial.
    keep = active[owner]
    rev = (neighbour >= 0) & active[neighbour]
    ci = np.r_[owner[keep], neighbour[rev]]
    face_ids = np.r_[np.where(keep)[0], np.where(rev)[0]]
    signs = np.r_[np.ones(keep.sum()), -np.ones(rev.sum())]
    local = np.searchsorted

    def sums(c, a):
        result = np.zeros((len(which), 3))
        np.add.at(result, local(which, c), a)
        return result

    keys = np.unique(
        np.r_[
            owner[fid][keep[fid]] * len(x) + vertices[keep[fid]],
            neighbour[fid][rev[fid]] * len(x) + vertices[rev[fid]],
        ]
    )
    cells, nodes = divmod(keys, len(x))
    which = np.flatnonzero(active)
    vertex = sums(cells, x[nodes]) / np.bincount(local(which, cells))[:, None]
    ic = local(which, ci)
    ref = sums(ci, fc[face_ids]) / np.bincount(ic)[:, None]
    r = fc[face_ids] - ref[ic]
    wt = dot(vector[face_ids], r) * signs
    vol = np.bincount(ic, weights=wt)
    if np.any(vol <= 1e-15):
        raise ValueError("inverted preview volume")
    fv = ref + 0.75 * sums(ci, r * wt[:, None]) / vol[:, None]
    return which, vertex, fv, vol / 3, mid, normal, fc, fid, points


class InvalidPortSupport(ValueError):
    """Identify cells whose signed support would be lost in a trial."""
    def __init__(self, owner, neighbour, bad):
        self.cells = np.unique(np.r_[owner[bad], neighbour[bad & (neighbour >= 0)]])
        super().__init__('FV orientation: unsupported cells '+str(self.cells[:12].tolist()))


def _restore_port_vertices(p, x, before, local, nodes, fixed):
    """Reject only incident in-plane proposals, never a cut or a layer."""
    restored=[]
    for v in sorted(nodes):
        if v not in before or v not in local or v in fixed:
            continue
        if np.array_equal(p[v, [0, 2]], before[v]):
            continue
        p[v, [0, 2]] = before[v]
        x[v] = p[v]
        local[v] = p[v].copy()
        fixed.add(v)
        restored.append(int(v))
    return restored


def _quality(geom, o, n, centres, mass, volume):
    c, vc, mc, vol, mid, normal, fc, fid, pts = geom
    centres[c] = vc
    mass[c] = mc
    volume[c] = vol
    internal = n >= 0
    span = centres[n[internal]] - centres[o[internal]]
    hn = dot(normal[internal], span)
    if np.any(hn <= 0):
        raise ValueError("native orientation")
    w = dot(mid[internal] - centres[o[internal]], normal[internal]) / hn
    weight = np.minimum(w, 1 - w)
    d = fc - mass[o]
    h = dot(d, normal)
    t = d - normal * h[:, None]
    base = 0.4 * h
    delta = mass[n[internal]] - mass[o[internal]]
    hf = dot(normal[internal], delta)
    bad = h <= 0
    bad[internal] |= hf <= h[internal]
    if np.any(bad):
        raise InvalidPortSupport(o, n, bad)
    # Collinear split vertices can affect the legacy interpolation weight;
    # they must not be allowed to hide weak signed FV support either.
    fraction = h[internal] / hf
    weight = np.minimum(weight, np.minimum(fraction, 1.0 - fraction))
    t[internal] = d[internal] - delta * (h[internal] / hf)[:, None]
    base[internal] = 0.2 * norm(delta)
    length = norm(t)
    support = base * length
    np.maximum.at(support, fid, np.abs(dot(pts - fc[fid], t[fid])))
    skew = length**2 / np.maximum(support, 1e-30)
    cosine = np.minimum(hn / norm(span), hf / norm(delta))
    ratio = volume[o[internal]] / volume[n[internal]]
    return weight, skew, cosine, np.minimum(ratio, 1 / ratio)


def fit(p, a, start, size, owner, neighbour, tags, k, y, targets, wall, tol, Cuts, centroids, locked=(), *, before=None):
    """Move only interior vertices on the receiving plane; never move a CAD trim.

    Reject any candidate that worsens a failing internal stencil, creates a
    new violation or reverses even one surface loop. All trial nodes are local.
    """
    port = np.flatnonzero(tags == k)
    N = len(neighbour)

    def loop(f):
        return a[start[f] : start[f] + size[f]].tolist()

    plane = {int(f): loop(f) for f in port}
    rim = sh.union_all([g.boundary for _, g in targets])
    sh.prepare(rim)
    edges = defaultdict(int)
    around = defaultdict(set)
    short = defaultdict(lambda: float("inf"))
    for f, row in plane.items():
        for u, v in zip(row, row[1:] + row[:1]):
            edges[min(u, v), max(u, v)] += 1
            around[u].add(f)
    fixed = set(locked)
    for (u, v), count in edges.items():
        if count != 2:
            fixed.update((u, v))
        length = np.linalg.norm(p[u] - p[v])
        short[u] = min(short[u], length)
        short[v] = min(short[v], length)
    poly = sh.polygons(
        sh.linearrings(
            p[np.concatenate(list(plane.values()))][:, [0, 2]],
            indices=np.repeat(np.arange(len(port)), size[port]),
        )
    )
    winding = dict(zip(port, sh.is_ccw(sh.get_exterior_ring(poly))))
    crossed = port[sh.intersects(rim, poly)]
    stats = dict(crossed=len(crossed), moves=[], trials=0, max_shift_mm=0.0)
    if not len(crossed):
        return stats
    # A vertex displacement can change both cut positions on an incident
    # polygon. Include all cells incident on any of those edges, then a halo.
    near = {v for f in crossed for v in plane[f]}
    for _ in range(2):
        near = {w for v in near for f in around[v] for w in plane[f]}
    root = np.unique(np.fromiter(near, int))
    base = p[root].copy()
    original = dict(zip(root, base))
    lo = np.flatnonzero(np.isin(a, root))
    faces = np.unique(np.searchsorted(start, lo, side="right") - 1)
    primary = np.unique(np.r_[owner[faces], neighbour[faces[faces < N]]])
    nc = int(max(owner.max(), neighbour.max())) + 1

    def shell(cells):
        active = np.zeros(nc, bool)
        active[cells] = True
        hit = active[owner]
        hit[:N] |= active[neighbour]
        return np.flatnonzero(hit)

    f0 = shell(primary)
    halo = np.unique(np.r_[owner[f0], neighbour[f0[f0 < N]]])
    fs = shell(halo)
    rows = {int(f): loop(f) for f in fs}
    cells = defaultdict(list)
    stars = defaultdict(set)
    for f, row in rows.items():
        i = int(owner[f])
        j = int(neighbour[f]) if f < N else -1
        cells[i].append(f)
        if j >= 0:
            cells[j].append(f)
        for v in row:
            if v in near:
                stars[v].add(i)
                if j >= 0:
                    stars[v].add(j)
    # Cache only the regional halo; do not copy the fan for each test.
    centres = np.zeros((nc, 3))
    mass = np.zeros_like(centres)
    vol = np.zeros(nc)
    x = np.empty((len(p) + max(1000, len(port) * 4), 3))
    x[: len(p)] = p
    trial_targets = targets

    def evaluate(changed, initial=False):
        use = sorted({f for i in changed for f in cells[i]})
        local = Cuts(p)
        clipped = {}
        todo = {f for f in use if f in plane}
        # A cell can touch the port along an edge without owning a port face.
        for f in use:
            if f < N:
                for v in rows[f]:
                    if v in around:
                        todo.update(around[v])
        nodes = sorted({v for f in todo for v in plane[f]})
        if nodes:
            local.register(nodes, y)
        for f in sorted(todo):
            row = plane[f]
            if not initial:
                g = sh.Polygon(p[row][:, [0, 2]])
                if not g.is_valid or g.exterior.is_ccw != winding[f]:
                    raise ValueError("invalid patch ring")
            clipped[f] = [r for _, r in local.split(row, y, trial_targets, wall)]
        if local.added:
            x[len(p) : len(p) + len(local.added)] = local.added
        rings = []
        src = []
        for f in use:
            for row in clipped.get(f, [rows[f]]):
                rings.append(local.propagate(row))
                src.append(f)
        src = np.array(src)
        o = owner[src].astype(np.int64)
        n = np.full(len(o), -1, dtype=int)
        n[src < N] = neighbour[src[src < N]]
        active = np.zeros(nc, bool)
        active[list(changed)] = True
        geom = _geometry(x, rings, o, n, active, nc)
        if initial:
            c, vc, mc, v = geom[:4]
            centres[c] = vc
            mass[c] = mc
            vol[c] = v
            return
        w, sk, cos, vc = _quality(geom, o, n, centres, mass, vol)
        boundary = n < 0
        fail = {}
        for j in np.flatnonzero(boundary & (sk > 3.96)):
            f = src[j]
            fail[f] = max(fail.get(f, 0.0), sk[j])
        for j in np.flatnonzero(w < 0.0502):
            for c in [o[j], n[j]]:
                for f in cells[c]:
                    if f in clipped and len(clipped[f]) > 1:
                        fail[f] = max(fail.get(f, 0.0), 8.0)
        return (w, sk[~boundary], cos, vc, sk[boundary], fail)

    def metrics(q):
        w, si, cs, vc, sb, _ = q
        return (
            int((w < 0.05).sum()),
            int((sb > 3.96).sum()),
            float(np.maximum(0, sb - 3.96).sum()),
            float(sb.max(initial=0)),
        )

    # Crossing separation is a proposal, not a trusted starting state.
    # Rebuild both the active shell and its halo after every rejection. Each
    # retry must restore at least one previously displaced vertex or fail.
    stats['rejected_separation'] = []
    while True:
        evaluate(halo, True)
        try:
            initial = evaluate(primary)
            break
        except InvalidPortSupport as exc:
            if before is None:
                raise
            incident = {v for c in exc.cells for f in cells[c] for v in rows[f]}
            restored = _restore_port_vertices(p, x, before, original, incident, fixed)
            if not restored:
                raise
            stats['rejected_separation'].append(dict(cells=exc.cells.tolist(), nodes=restored))
            print('port support rollback', k, exc.cells.tolist(), restored, flush=True)
    stats["before"] = metrics(initial)
    print("port preview", k, stats["before"], flush=True)
    # Search both ways along the local contour normal. Landing on an exact
    # contour vertex is admissible. Otherwise maintain the original separation
    # from the contour rather than snapping two distinct nodes by rounding.
    tree = sh.STRtree(sh.points(sh.get_coordinates(rim)))
    primary_set = set(primary)

    def noded(q):
        point = sh.Point(q)
        result = []
        for label, mask in targets:
            if mask.boundary.distance(point) > 1e-10:
                result.append((label, mask))
                continue
            if sh.distance(tree.geometries[tree.nearest(point)], point) < 1e-8:
                raise ValueError("duplicate point on contour")
            part = sh.snap(mask, point, 1e-10)
            if (
                not part.is_valid
                or not part.boundary.covers(point)
                or mask.symmetric_difference(part).area > 1e-10
            ):
                raise ValueError("contour mismatch")
            sh.prepare(part)
            result.append((label, part))
        return result

    for iteration in range(3):
        active = initial[-1] if not iteration else evaluate(primary)[-1]
        count = 0
        for f in sorted(active, key=lambda i: (-active[i], i)):
            if f not in plane:
                continue
            options = []
            for v in plane[f]:
                if v in fixed or v not in original:
                    continue
                uv = p[v, [0, 2]]
                pt = sh.Point(uv)
                end = sh.get_coordinates(sh.shortest_line(pt, rim))[-1]
                h = np.linalg.norm(uv - end)
                L = short[v]
                if h < 1e-11 or (not iteration and h > 0.85 * L):
                    continue
                normal = (uv - end) / h
                corner = sh.get_coordinates(tree.geometries[tree.nearest(pt)])[0]
                test = [
                    end,
                    corner,
                    end - 1.3 * tol * normal,
                    end + normal * (h + 0.15 * L),
                    end + normal * (h + 0.30 * L),
                    end - normal * (1.3 * tol + 0.12 * L),
                ]
                if iteration:
                    tangent = np.array([-normal[1], normal[0]])
                    test.extend(
                        uv + L * (i * normal + j * tangent)
                        for i, j in [
                            (-0.28, 0),
                            (-0.51, 0),
                            (0.51, 0),
                            (0.1, 0.34),
                            (0.1, -0.34),
                            (-0.27, 0.21),
                            (-0.27, -0.21),
                            (0.45, 0.34),
                            (0.45, -0.34),
                        ]
                    )
                for dest in test:
                    mag = np.linalg.norm(dest - original[v][[0, 2]])
                    if mag <= 0.70 * L and np.linalg.norm(dest - uv) > 1e-10:
                        options.append((mag / L, v, dest, dest is end))
            best = None
            last = None
            for _, v, dest, node in sorted(options, key=lambda q: (q[1], q[0])):
                changed = sorted({c for g in around[v] for u in plane[g] for c in stars[u]})
                if not set(changed).issubset(primary_set):
                    continue
                if last != v:
                    old = evaluate(changed)
                    rank = metrics(old)
                    last = v
                if f not in old[-1]:
                    break
                prior = p[v].copy()
                va = vol[changed].copy()
                cent = centres[changed].copy()
                ma = mass[changed].copy()
                p[v, [0, 2]] = dest
                x[v] = p[v]
                stats["trials"] += 1
                try:
                    if node:
                        trial_targets = noded(dest)
                    trial = evaluate(changed)
                    new = metrics(trial)
                    if new[:3] >= rank[:3]:
                        continue
                    # No transferring an error to another internal face.
                    if any(
                        np.any(u + 1e-10 < np.minimum(t, cutoff))
                        for u, t, cutoff in [
                            (trial[0], old[0], 0.0502),
                            (-trial[1], -old[1], -3.98),
                            (trial[2], old[2], np.cos(np.deg2rad(65.0))),
                            (trial[3], old[3], 0.01),
                        ]
                    ):
                        continue
                    if np.any(vol[changed] < 0.70 * va) or np.any(vol[changed] > 1.4 * va):
                        continue
                    if not set(trial[-1]) <= set(old[-1]):
                        continue
                    gain = tuple(a - b for a, b in zip(rank[:3], new[:3]))
                    if best is None or gain > best[0]:
                        best = gain, v, p[v].copy(), changed, trial_targets
                    if new[:2] == (0, 0):
                        break
                except (ValueError, sh.errors.GEOSException):
                    pass
                finally:
                    trial_targets = targets
                    p[v] = prior
                    x[v] = prior
                    centres[changed] = cent
                    mass[changed] = ma
                    vol[changed] = va
            if best:
                gain, v, xyz, changed, trial_targets = best
                targets[:] = trial_targets
                trial_targets = targets
                p[v] = xyz
                x[v] = xyz
                evaluate(changed)
                count += 1
                delta = float(np.linalg.norm(xyz - original[v]))
                stats["max_shift_mm"] = max(stats["max_shift_mm"], delta)
                stats["moves"].append(
                    dict(node=int(v), source_face=int(f), delta_mm=delta, position=xyz.tolist())
                )
        if iteration and not count:
            break
    stats["after"] = metrics(evaluate(primary))
    for f in evaluate(primary)[-1]:
        c = int(owner[f])
        centroids[c] = mass[c].copy()
    print("port fitted", k, stats["after"], len(stats["moves"]), flush=True)
    return stats


def coalesce(groups, owner, p, centroids, planes):
    """Undo a redundant seam only inside one owner AND one physical patch.

    No vertex is discarded. In particular both sides of a CAD partition and
    all contact edges survive. For planar facets this conserves both signed
    moments, and hence all adjacent internal interpolation weights.
    """

    def score(row, centre):
        g = sh.Polygon(p[row][:, [0, 2]])
        if not g.is_valid or g.area == 0:
            return np.inf
        x = sh.get_coordinates(g.centroid)[0]
        d = x - centre[[0, 2]]
        h = abs(p[row[0], 1] - centre[1])
        return (
            d @ d / max(0.4 * h * np.linalg.norm(d), np.max(np.abs((p[row][:, [0, 2]] - x) @ d)), 1.0e-30)
        )

    def union(a, b):
        shared = set(a) & set(b)
        if len(shared) != 2:
            return None
        for j, u in enumerate(a):
            v = a[j - 1]
            if {v, u} != shared:
                continue
            i = b.index(v)
            if b[i - 1] != u:
                return None
            merged = a[j:] + a[:j] + (b[i:] + b[:i])[1:-1]
            poly = sh.Polygon(p[merged][:, [0, 2]])
            if not poly.is_valid or poly.area < 0.85 * poly.convex_hull.area:
                return None
            if abs(poly.area - sum(sh.Polygon(p[q][:, [0, 2]]).area for q in (a, b))) > 1.0e-9:
                return None
            return merged

    count = 0
    for label, rows in groups.items():
        by_cell = defaultdict(list)
        for j, (f, q) in enumerate(rows):
            c = int(owner[f])
            if c in centroids and f in planes:
                by_cell[c].append(j)
        for c, idx in by_cell.items():
            while len(idx) > 1:
                best = None
                centre = centroids[c]
                for i in idx:
                    a = rows[i][1]
                    old = score(a, centre)
                    if old <= 3.96:
                        continue
                    for j in idx:
                        if j == i:
                            continue
                        trial = union(a, rows[j][1])
                        if trial is None:
                            continue
                        cost = score(trial, centre)
                        if cost >= min(old, 3.96):
                            continue
                        if best is None or cost < best[0]:
                            best = cost, i, j, trial
                if best is None:
                    break
                _, i, j, row = best
                rows[i] = (rows[i][0], row)
                rows[j] = None
                idx.remove(j)
                count += 1
        rows[:] = [r for r in rows if r is not None]
    return count


def fit_support(p, a, start, size, o, n, groups, cuts, centroids, locked):
    """Fit the first core row of stubborn slivers without changing the patch.

    All triangles in the source face fan keep their sense. Only interior
    vertices can move here. Reintegrate the closed star and both its rings
    in the exact proposed partition. This does not introduce cut points.
    """
    N = len(n)
    nc = int(max(o.max(), n.max())) + 1
    stars = defaultdict(set)
    boundary = defaultdict(list)
    for items in groups.values():
        for f, loop in items:
            c = int(o[f])
            boundary[c].append(loop)

    def face(i):
        return a[start[i] : start[i] + size[i]].tolist()

    def near(ids):
        act = np.zeros(nc, bool)
        act[list(ids)] = True
        return np.flatnonzero(act[o[:N]] | act[n])

    def owners(ids):
        return set(map(int, np.r_[o[ids], n[ids]]))

    source = set(centroids)
    if not source:
        return {}
    candidates = {v for i in near(source) for v in face(i)}
    candidates.difference_update(locked)
    candidates.difference_update(np.unique(a[start[N] :]))
    result = dict(free=len(candidates), moves=[], trials=0)
    if not candidates:
        return result
    idx = np.flatnonzero(np.isin(a[: start[N]], list(candidates)))
    for i in np.unique(np.searchsorted(start, idx, side="right") - 1):
        for v in face(i):
            if v in candidates:
                stars[v].update([int(o[i]), int(n[i])])
    active = set.union(source, *stars.values())
    halo = owners(near(active))
    cache = defaultdict(list)
    for i in near(halo):
        cache[o[i]].append(i)
        cache[n[i]].append(i)
    original = {v: p[v].copy() for v in stars}
    vol = np.zeros(nc)
    vc = np.empty((nc, 3))
    fv = np.empty((nc, 3))

    def topology(cells):
        order = sorted({i for c in cells for i in cache[c]})
        rows = [cuts.propagate(face(i)) for i in order]
        ids = [(c, q) for c in sorted(cells) for q in boundary[c]]
        mask = np.zeros(nc, bool)
        mask[list(cells)] = True
        owners = np.r_[o[order], np.array([c for c, q in ids], int)].astype(np.int64)
        other = np.r_[n[order], np.full(len(ids), -1, dtype=int)].astype(np.int64)
        rows.extend(cuts.propagate(q) for _, q in ids)
        return rows, owners, other, mask, nc

    def geom(t):
        return _geometry(p, *t)

    init = geom(topology(halo))
    ii = init[0]
    vc[ii], fv[ii], vol[ii] = init[1:4]
    initial = vol.copy()

    def compare(t, g):
        return _quality(g, t[1], t[2], vc, fv, vol)

    def loss(q, t):
        w, sk, cs, vr = q
        return np.sum(np.maximum(0.0, sk[t[2] < 0] - 3.94) ** 2)

    def valid(q, trial, t, old, g, v):
        if np.any(dot(old[5], g[5]) < 0.94):
            return False
        if np.any(vol[g[0]] < np.maximum(initial[g[0]] * 0.78, np.minimum(initial[g[0]], 1.0e-4))):
            return False
        if np.any(vol[g[0]] > initial[g[0]] * 1.25):
            return False
        if any(
            np.any(u + 1.0e-10 < np.minimum(b, lim))
            for u, b, lim in [
                (trial[0], q[0], 0.052),
                (-trial[1][t[2] >= 0], -q[1][t[2] >= 0], -3.78),
                (trial[2], q[2], np.cos(np.deg2rad(65.0))),
                (trial[3], q[3], 0.015),
            ]
        ):
            return False
        if np.any(trial[1][t[2] < 0] > np.maximum(3.96, q[1][t[2] < 0]) + 1e-10):
            return False
        # Check the local triangles as well as the face-vector normal.
        for j, row in enumerate(t[0]):
            if v not in row:
                continue
            x = p[row] - g[4][j]
            fan = np.cross(x, np.roll(x, -1, axis=0))
            if (fan @ g[5][j] < 0.12 * norm(fan)).any():
                return False
        return True

    overall = topology(active)

    def hot():
        sk = compare(overall, geom(overall))[1]
        indices = np.flatnonzero((overall[2] < 0) & (sk > 3.96))
        return (
            sorted(set(int(overall[1][i]) for i in indices)),
            len(indices),
            float(sk[indices].max(initial=0)),
        )

    bad, count, peak = hot()
    result["before"] = [count, peak]
    for scale in [0.25, 0.19, 0.13, 0.08]:
        if not bad:
            break
        for cell in bad:
            for v in sorted({v for i in cache[cell] for v in face(i) if v in stars}):
                t = topology(stars[v])
                g = geom(t)
                q = compare(t, g)
                prior = loss(q, t)
                if prior < 1.0e-8:
                    continue
                origin = p[v].copy()
                best = origin
                chosen = prior
                neighbours = [u for row in t[0] if v in row for u in row if u != v]
                limit = np.linalg.norm(p[neighbours] - origin, axis=1).min()
                # Follow a finite-difference descent of the worst projected
                # support deficits. Axis trials avoid a nonsmooth support tie.
                gradient = []
                for e in np.eye(3):
                    p[v] = origin + e * (0.001 * limit)
                    try:
                        gradient.append(prior - loss(compare(t, geom(t)), t))
                    except ValueError:
                        gradient.append(0.0)
                gradient = np.array(gradient)
                for e in [gradient, *np.eye(3), *(-np.eye(3))]:
                    if np.linalg.norm(e) < 1.0e-15:
                        continue
                    for step in [scale, scale * 0.35]:
                        p[v] = origin + limit * step * e / np.linalg.norm(e)
                        if np.linalg.norm(p[v] - original[v]) > 0.46 * limit:
                            continue
                        result["trials"] += 1
                        try:
                            updated = geom(t)
                            trial = compare(t, updated)
                            cost = loss(trial, t)
                            if cost < chosen - 1.0e-7 and valid(q, trial, t, g, updated, v):
                                best = p[v].copy()
                                chosen = cost
                        except ValueError:
                            pass
                p[v] = best
                compare(t, geom(t))
                if chosen < prior:
                    result["moves"].append(dict(node=int(v), delta_mm=float(np.linalg.norm(best - origin))))
        bad, count, peak = hot()
    result["after"] = [count, peak]
    return result

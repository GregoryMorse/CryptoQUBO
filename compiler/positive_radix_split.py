"""Integer coefficient dilution by deterministic, energy-faithful radix splits."""

from itertools import product

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


def _split_decoder(leaf, axes, coefficients):
    """Carry all affine offsets and split each aligned residue weight exactly."""
    n = leaf["variables"]
    result = {key: leaf[key] for key in ("modulus", "target", "left_offset", "right_offset")}
    modulus = leaf["modulus"]
    for side in ("left", "right"):
        weights = list(leaf[side + "_weights"])
        if len(weights) != n:
            raise ValueError("invalid decoder width")
        for axis in axes:
            old = weights[axis]
            # Modulo 2, a digit of weight 1 cannot have two nonzero shares.
            first = old // 2 if old != 1 else (2 if modulus > 2 else 1)
            weights[axis] = first
            weights.append((old - first) % modulus)
        result[side + "_weights"] = tuple(weights)
    result.update(
        variables=n + len(axes),
        auxiliary_bits=sum(not a and not b for a, b in zip(
            result["left_weights"], result["right_weights"],
        )),
        coefficients=coefficients,
        interface="two_overlapping_linear_residue_decoders",
        legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False,
    )
    return result


def alternating_residuals(n, edges):
    """Give odd-edge rounding signs with imbalance at most two per vertex."""
    real = sorted(edges)
    E = list(real)
    adj = [[] for _ in range(n+1)]

    def add(u,v,i):
        adj[u].append((v,i))
        adj[v].append((u,i))

    for i,(u,v) in enumerate(real):
        add(u,v,i)
    for u in range(n):
        if len(adj[u])%2:
            add(u,n,len(E))
            E.append((u,n))
    used = set()
    signs = {}
    # If a circuit has odd length, the only imbalance is at its start.
    # Putting the seam at the dummy vertex avoids charging any real port.
    for start in (n,*range(n)):
        stack, circuit = [(start,None)],[]
        while stack:
            u, incoming = stack[-1]
            while adj[u] and adj[u][-1][1] in used:
                adj[u].pop()
            if not adj[u]:
                stack.pop()
                if incoming is not None:
                    circuit.append(incoming)
                continue
            v,i = adj[u].pop()
            used.add(i)
            stack.append((v,i))
        for j,i in enumerate(circuit):
            if i<len(real):
                signs[E[i]] = 1-2*(j%2)
    return signs


def parallel_split(leaf, axes, *, rounding_sign=1, euler=False):
    """Average two global views, using only two products per affected edge.

    On disagreement the rounding term is (R(a)-R(b))/2 for an integer
    residual polynomial R with odd-term signs +/-1. A bitwise path from a
    to b changes exactly the disagreeing coordinates. Bounding each change
    by the full interval of its local affine derivative gives an independent
    strictly positive margin per disagreement. When both endpoints split,
    this uses two matching edges instead of the four from sequential splits.
    """
    n = leaf["variables"]
    axes = tuple(axes)
    if (not axes or len(set(axes)) != len(axes) or rounding_sign not in (-1, 1)
            or any(not 0 <= i < n or not (leaf["left_weights"][i] or leaf["right_weights"][i])
                   for i in axes)):
        raise ValueError("invalid simultaneous split coordinates")
    copies = {i: n + k for k, i in enumerate(axes)}
    c, h, q = _zero_auxiliary_terms(leaf["coefficients"], n)
    lin = [0] * (n + len(axes))
    edges = {}
    # Pick odd residual signs to balance the derivative of R at each axis.
    # The resulting interval, rather than any optimality of this heuristic,
    # certifies the construction.
    residual_balance = {i: rounding_sign * (h[i] % 2) * 2 for i in axes}
    residual_signs = {}
    if euler:
        odd = [edge for edge,value in q.items() if value%2 and any(i in copies for i in edge)]
        residual_signs = alternating_residuals(n,odd)
        counts = {i:0 for i in axes}
        for edge, sign in residual_signs.items():
            for i in edge:
                if i in counts:
                    counts[i] += sign
        lo = {i:(-1 if counts[i]>0 else 1)*rounding_sign*(h[i]%2) for i in axes}
    else:
        lo = {i: rounding_sign * (h[i] % 2) for i in axes}
    hi = dict(lo)
    for i, v in enumerate(h):
        if i not in copies:
            lin[i] = v
        else:
            lin[i] = (v + lo[i]) // 2
            lin[copies[i]] = (v - lo[i]) // 2
    pairs = sorted(q) if rounding_sign > 0 else sorted(q, reverse=True)
    for i, j in pairs:
        w = q[i, j]
        incident = [v for v in (i, j) if v in copies]
        if not incident:
            edges[i, j] = w
            continue
        if euler:
            d = rounding_sign*residual_signs.get((i,j),0)
        else:
            vote = sum(residual_balance[v] for v in incident)
            d = (rounding_sign if vote == 0 else (-1 if vote > 0 else 1)) if w % 2 else 0
        for v in incident:
            residual_balance[v] += d
            lo[v] += min(d, 0)
            hi[v] += max(d, 0)
        edges[i, j] = (w + d) // 2
        edges[tuple(sorted((copies.get(i, i), copies.get(j, j))))] = (w - d) // 2
    stages = []
    for i in axes:
        bound = max(-lo[i], hi[i])
        penalty = bound // 2 + 1
        lin[i] += penalty
        lin[copies[i]] += penalty
        edges[i, copies[i]] = -2 * penalty
        stages.append(dict(axis=i, duplicate=copies[i], rounding_sign=rounding_sign,
                           rounding_residual_range=[lo[i], hi[i]], disagreement_penalty=penalty,
                           guaranteed_disagreement_energy=(2 * penalty - bound + 1) // 2))
    return _split_decoder(leaf, axes, _zero_auxiliary_vector(c, lin, edges)), stages


def balanced_parallel_split(leaf, axes, cap):
    """Exact cap test for balanced two-view splitting at a fixed parent.

    Only odd edges joining two split ports couple decisions. For every sign
    on those edges, each port independently chooses its odd diagonal sign
    and the number of positive odd residuals on incident unsplit edges.
    The interval bounds and sufficient disagreement guard are the same as
    in ``parallel_split``; this method does not assert they are necessary
    for an arbitrary, nonnegative child QUBO.
    """
    n = leaf["variables"]
    axes = tuple(axes)
    if (not 1 <= len(axes) <= 6 or len(set(axes)) != len(axes) or cap < 2 or
            any(not 0 <= i < n or not (leaf["left_weights"][i] or leaf["right_weights"][i]) for i in axes)):
        raise ValueError("small, distinct live split axes and a positive cap required")
    copies = {i: n+k for k, i in enumerate(axes)}
    c, H, Q = _zero_auxiliary_terms(leaf["coefficients"], n)
    if abs(c) > cap or any(i not in copies and abs(h) > cap for i, h in enumerate(H)):
        return None
    touched = {pair for pair in Q if any(v in copies for v in pair)}
    if any(abs(q) > cap*(1+(edge in touched)) for edge, q in Q.items()):
        return None
    internal = []
    external = {i: [] for i in axes}
    for edge in sorted(touched):
        if not Q[edge] % 2:
            continue
        both = [i for i in edge if i in copies]
        (internal if len(both)==2 else external[both[0]]).append(edge)
    for signs in product((-1, 1), repeat=len(internal)):
        setup = dict(zip(internal, signs))
        plan = {}
        for i in axes:
            p = sum(setup[e] == 1 for e in internal if i in e)
            m = sum(setup[e] == -1 for e in internal if i in e)
            job = []
            for d in ((-1, 1) if H[i] % 2 else (0,)):
                a, b = (H[i]+d)//2, (H[i]-d)//2
                upper = min(cap//2, cap-max(a, b))
                for plus in range(len(external[i])+1):
                    lo, hi = d-m-len(external[i])+plus, d+p+plus
                    penalty = max(1, max(-lo, hi)//2+1, -cap-min(a, b))
                    if penalty <= upper:
                        job.append((penalty, abs(hi+lo), d, plus, lo, hi))
            if not job:
                break
            plan[i] = min(job)
        else:
            signs = dict(setup)
            lin = [*H, *([0]*len(axes))]
            edges, stages = {}, []
            for i, (penalty, _, d, plus, lo, hi) in plan.items():
                signs.update((e, 1 if j < plus else -1) for j, e in enumerate(external[i]))
                lin[i] = (H[i]+d)//2+penalty
                lin[copies[i]] = (H[i]-d)//2+penalty
                edges[i, copies[i]] = -2*penalty
                stages.append(dict(axis=i, duplicate=copies[i], rounding_residual_range=[lo, hi],
                                   disagreement_penalty=penalty,
                                   guaranteed_disagreement_energy=(2*penalty-max(-lo, hi)+1)//2))
            for (i, j), q in Q.items():
                if (i, j) not in touched:
                    edges[i, j] = q
                else:
                    d = signs.get((i, j), 0)
                    edges[i, j] = (q+d)//2
                    edges[tuple(sorted((copies.get(i, i), copies.get(j, j))))] = (q-d)//2
            child = _split_decoder(leaf, axes, _zero_auxiliary_vector(c, lin, edges))
            if max(map(abs, child["coefficients"])) > cap:
                raise AssertionError("balanced split violated its arithmetic cap")
            return child, stages
    return None


def split_coordinate(leaf, axis, *, rounding_sign=1):
    """Split one decoder bit into two aligned bits without changing valid zeros.

    Write the old energy as A(z) + x*f(z). Split the integer affine f
    into f0 + f1 with each term differing by at most one. For a disagreeing
    pair, its unpenalized energy is the mean of the two old aligned energies
    plus or minus (f0-f1)/2. Pick the disagreement penalty strictly above the
    maximum such rounding error. This proves strict positivity on all
    disagreement states, even where the old chart has duplicate valid words.
    Equality carries the two original energies and decoder labels exactly.
    """
    n = leaf["variables"]
    if not 0 <= axis < n or rounding_sign not in (-1, 1):
        raise ValueError("invalid split coordinate or rounding orientation")
    if len(leaf["left_weights"]) != n or len(leaf["right_weights"]) != n:
        raise ValueError("invalid decoder width")
    if not (leaf["left_weights"][axis] or leaf["right_weights"][axis]):
        raise ValueError("only arithmetic coordinates can be split")

    constant, linear, couplers = _zero_auxiliary_terms(leaf["coefficients"], n)
    pair = lambda a, b: (min(a, b), max(a, b))
    incident = [(j, couplers[pair(axis, j)]) for j in range(n) if j != axis]

    # Center the residual interval: pair odd slopes with opposite signs.
    # When the diagonal is odd, put the extra odd slope opposite its sign.
    bias = linear[axis]
    diagonal_residual = rounding_sign if bias % 2 else 0
    odd_slope_sign = -rounding_sign if diagonal_residual else rounding_sign
    residual_min = residual_max = diagonal_residual
    for j, weight in incident:
        residual = odd_slope_sign if weight % 2 else 0
        if residual:
            odd_slope_sign *= -1
        residual_min += min(0, residual)
        residual_max += max(0, residual)
        couplers[pair(axis, j)] = (weight + residual) // 2
        couplers[j, n] = (weight - residual) // 2
    twice_error = max(abs(residual_min), abs(residual_max))
    penalty = twice_error // 2 + 1
    linear[axis] = (bias + diagonal_residual) // 2 + penalty
    linear.append((bias - diagonal_residual) // 2 + penalty)
    couplers[axis, n] = -2 * penalty

    result = _split_decoder(leaf, (axis,), _zero_auxiliary_vector(constant, linear, couplers))
    return result, {
        "axis": axis, "duplicate": n, "rounding_sign": rounding_sign,
        "rounding_residual_range": [residual_min, residual_max],
        "disagreement_penalty": penalty,
        "guaranteed_disagreement_energy": (2 * penalty - twice_error + 1) // 2,
    }


def overflow_covers(linear, couplers, cap, allowance):
    """Enumerate necessary endpoint covers within the extra-coordinate budget.

    Each over-cap diagonal forces its vertex. Each over-cap edge requires
    splitting at least one endpoint. Covers are only necessary, because
    diagonal growth and actual rounded strengths must be checked afterward.
    """
    forced = frozenset(i for i, value in enumerate(linear) if abs(value) > cap)
    edges = tuple(edge for edge, value in couplers.items() if abs(value) > cap)
    seen = set()

    def visit(chosen):
        if chosen in seen or len(chosen) > allowance:
            return
        seen.add(chosen)
        missing = [edge for edge in edges if not chosen.intersection(edge)]
        if not missing:
            yield chosen
            return
        counts = {i: sum(i in e for e in missing) for e in missing for i in e}
        edge = max(missing, key=lambda e: sum(counts[i] for i in e))
        for vertex in sorted(edge, key=lambda i: -counts[i]):
            yield from visit(chosen | {vertex})

    yield from visit(forced)

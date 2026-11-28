"""Joint CRT cover/stride planning with exact integer capacities and block prices."""

from dataclasses import dataclass, replace
from functools import lru_cache
from itertools import combinations, product
import math

import dimod

from .shared_crt import (
    MIXED_LAYOUTS, ROOT_LAYOUTS, ROOT_ORDERS, _build, carry_save_shared_crt_witness,
    shared_crt_atomic_inventory,
)
from .shared_inverse_leaf import (
    compile_shared_binary_controller_leaf, compile_shared_inverse_leaf,
    compile_shared_inverse_variant, inverse_leaf_fingerprint, shared_inverse_portfolio,
    shared_leaf_rank,
)


@dataclass(frozen=True)
class Choice:
    moduli: tuple[int, ...]
    stride: int
    sign: int
    variables: int
    cap: int
    unshared: int
    coupling_price: int
    l1_price: int
    layout: str = "both"
    order: int = 0
    # Zero means to replay at the runner's cap (legacy single-cap plans).
    build_cap: int = 0
    # Explicit overrides only; empty remains backwards compatible with
    # receipts produced before decoder portfolios.
    leaf_variants: tuple[tuple[int, str], ...] = ()

    def __post_init__(self):
        object.__setattr__(self, "leaf_variants", tuple(tuple(row) for row in self.leaf_variants))

    @property
    def packet(self):
        if not self.stride or self.order:
            return ()
        desc = (self.stride, self.sign, self.moduli)
        return (desc if self.layout == "both" else (*desc, self.layout),)

    @property
    def root_packet(self):
        return ((self.stride, self.order, self.moduli, self.layout),) if self.order else ()


def _pareto(entries):
    out = {}
    best = None
    for capacity in sorted(entries, reverse=True):
        rank = entries[capacity][0]
        if best is None or rank < best:
            best = rank
            out[capacity] = entries[capacity]
    return out


def _select_at_cap(menu, used_inventory, needed, cap, max_states):
    primes = sorted(set(used_inventory.values()))
    bits = {p: 1 << i for i, p in enumerate(primes)}
    options = [(i, sum(bits[used_inventory[m]] for m in c.moduli), math.prod(c.moduli),
                (c.variables, c.unshared, c.coupling_price, c.l1_price))
               for i, c in enumerate(menu) if c.cap <= cap]
    count = 0
    cached_points = 0
    by_bit = {b: [] for b in bits.values()}
    connected = {b: b for b in bits.values()}
    for i, mask, capacity, cost in options:
        for bit in bits.values():
            if mask & bit:
                by_bit[bit].append((i, mask, capacity, cost))
                connected[bit] |= mask

    components, todo = [], sum(bits.values())
    while todo:
        component = todo & -todo
        last = 0
        while component != last:
            last = component
            for b, reach in connected.items():
                if component & b:
                    component |= reach
        components.append(component)
        todo &= ~component

    def push(front, capacity, rank, chosen):
        if capacity not in front or rank < front[capacity][0]:
            front[capacity] = (rank, chosen)
        if len(front) > max_states:
            raise RuntimeError("joint CRT Pareto state budget exceeded")

    identity = {1: ((0, 0, 0, 0), ())}

    @lru_cache(maxsize=None)
    def component_front(remaining):
        nonlocal count, cached_points
        if not remaining:
            return identity
        count += 1
        if count > max_states:
            raise RuntimeError("joint CRT subset state budget exceeded")
        bit = remaining & -remaining
        front = dict(component_front(remaining ^ bit))
        for i, used, capacity, cost in by_bit[bit]:
            if used & remaining != used:
                continue
            for product, (rank, choices) in component_front(remaining ^ used).items():
                push(front, min(needed, product * capacity),
                     tuple(a+b for a, b in zip(cost, rank)), (i, *choices))
        reduced = _pareto(front)
        cached_points += len(reduced)
        if cached_points > max_states:
            raise RuntimeError("joint CRT cached frontier budget exceeded")
        return reduced

    front = identity
    for component in components:
        successor = {}
        for capacity, (rank, selection) in front.items():
            for capacity2, (rank2, selection2) in component_front(component).items():
                push(successor, min(needed, capacity * capacity2),
                     tuple(a+b for a, b in zip(rank, rank2)), (*selection, *selection2))
        front = _pareto(successor)
    return front.get(needed)


def choose_joint_cover(menu, inventory, needed, *, max_states=60_000):
    """Optimize variable count first, then a conservative post-stitch bias bound.

    Additive ties prefer shared decoder ports, fewer couplers, and low L1.
    The cap tie is solved by a threshold search: pruning partial solutions
    by their peak bias alone would be wrong once a later block saturates it.
    """
    if needed < 1 or not menu or max_states < 1:
        raise ValueError("nonempty finite menu and integer capacity required")
    for block in menu:
        if not block.moduli or len({inventory[m] for m in block.moduli}) != len(block.moduli):
            raise ValueError("a packet must use distinct prime bases")
    caps = sorted({b.cap for b in menu})
    used = {m: inventory[m] for b in menu for m in b.moduli}

    @lru_cache(None)
    def solve(cap):
        return _select_at_cap(menu, used, needed, cap, max_states)

    unrestricted = solve(caps[-1])
    if unrestricted is None:
        raise ValueError("priced shared CRT menu cannot cover the requested factor box")
    wanted = unrestricted[0][0]
    low, high = 0, len(caps) - 1
    while low < high:
        mid = (low + high) // 2
        trial = solve(caps[mid])
        if trial is not None and trial[0][0] == wanted:
            high = mid
        else:
            low = mid + 1
    rank, selected = solve(caps[low])
    choices = tuple(menu[i] for i in sorted(selected))
    if math.prod(m for b in choices for m in b.moduli) < needed:
        raise AssertionError("exact product capacity check failed")
    return choices, dict(variables=rank[0], stitch_bias_bound=caps[low],
                         unshared_ports=rank[1], coupling_price=rank[2], l1_price=rank[3],
                         cap_thresholds_tested=solve.cache_info().currsize)


def _compatible_packet(stride, sign, group):
    residues = {m: pow(2, stride, m) for m in group}
    if sign:
        return all(r == sign % m for m, r in residues.items())
    poles = {1 if r == 1 else -1 if r == m-1 else 0 for m, r in residues.items()}
    return poles == {-1, 1}


def viable_cover_inventory(inventory, needed):
    """Discard a prime power only if even the best completion cannot use it."""
    largest = {}
    for m, base in inventory.items():
        largest[base] = max(m, largest.get(base, 1))
    capacity = math.prod(largest.values())
    return {m: base for m, base in inventory.items()
            if (capacity // largest[base]) * m >= needed}


def packet_candidates(inventory, factor_width, *, max_stride, max_arity=4, mixed=False):
    """Enumerate a finite geometry menu, before pricing any trial QUBO."""
    if not 1 <= max_stride <= 48 or not 2 <= max_arity <= 5:
        raise ValueError("bounded common-order packet geometry required")
    results = []
    seen = set()
    # For identical modulus sets, retain the shortest of each sign, as the
    # polarity affects shifted carry constants independently of the stride.
    for stride in range(1, min(factor_width-1, max_stride)+1):
        for sign in ((0,) if mixed else (1, -1)):
            matches = tuple(m for m in sorted(inventory) if
                            pow(2, stride, m) in ((1, m-1) if mixed else (sign % m,)))
            for arity in range(2, min(max_arity, len(matches))+1):
                for group in combinations(matches, arity):
                    if len({inventory[m] for m in group}) != arity or (sign, group) in seen:
                        continue
                    if mixed and not _compatible_packet(stride, sign, group):
                        continue
                    seen.add((sign, group))
                    chunks = (factor_width + stride-1)//stride
                    folded = stride + (chunks-1).bit_length()
                    advantage = (factor_width-folded) * (arity-1)
                    results.append((-advantage, stride, -sign, group))
    return tuple((stride, -neg_sign, group)
                 for _, stride, neg_sign, group in sorted(results))


def root_packet_candidates(inventory, factor_width, *, max_stride, max_arity=5):
    """Bounded menu with at least one actual root order exceeding two."""
    if not 1 <= max_stride <= 48 or not 2 <= max_arity <= 5:
        raise ValueError("bounded root packet geometry required")
    options = []
    for order in ROOT_ORDERS:
        for stride in range(1, min(max_stride, (factor_width-1)//order)+1):
            period = stride * order
            matches = tuple(m for m in sorted(inventory) if pow(2, period, m) == 1)
            wide_roots = {m for m in matches if pow(2, 2*stride, m) != 1}
            for arity in range(2, min(max_arity, len(matches))+1):
                for group in combinations(matches, arity):
                    if not wide_roots.intersection(group) or len({inventory[m] for m in group}) != arity:
                        continue
                    saving = (factor_width-period) * (arity-1)
                    options.append((-saving, period, -math.prod(group), order, stride, group))
    return tuple((stride, order, group) for _, _, _, order, stride, group in sorted(options))


def _price(block, metadata, stride, sign, layout="both", order=0):
    ports = {v for word in metadata["words"].values() for v in word if v in block.variables}
    # The disjoint blocks will receive at most two (u-v)^2 path links per
    # original factor bit. Their diagonals are the only old terms changed.
    peak = max(
        max(map(abs, block.linear.values()), default=0),
        max(map(abs, block.quadratic.values()), default=0),
        max((max(abs(block.linear[v]), abs(block.linear[v]+2)) for v in ports), default=0),
        2 if ports else 0,
    )
    unshared = sum(len(leaf.get("binding_code",leaf["code"])) - sum(bool(l and r) for l, r in zip(
        leaf["decoders"]["left"][1], leaf["decoders"]["right"][1]))
        for leaf in metadata["leaves"])
    return Choice(metadata["moduli"], stride, sign, len(block.variables), int(peak),
                  unshared, block.num_interactions + len(ports),
                  int(sum(map(abs, block.linear.values())) + sum(map(abs, block.quadratic.values())))
                  + 4*len(ports), layout, order, leaf_variants=metadata.get("leaf_variants", ()))


class JointCatalogCompiler:
    """One bounded pricing campaign; audited unit leaves are cached per run."""

    def __init__(self, target, left_bits, right_bits, *, coefficient_cap=64, binding="hybrid-carry",
                 direct_degree=12, exclude_moduli=(), unit_loader=compile_shared_inverse_leaf,
                 fold_backend="equality", direct_dyadic=False, project_decoder_relations=False,
                 shared_decoder_folds=False, decoder_fold_tail_trits=None, decoder_fold_opposites=False,
                 decoder_fold_remainder=False):
        self.target = target
        self.widths = (left_bits, right_bits)
        self.needed = ((1 << left_bits)-1)*((1 << right_bits)-1)+1
        self.inventory = shared_crt_atomic_inventory(target, coefficient_cap, exclude_moduli)
        self.cap = coefficient_cap
        self.binding = binding
        self.direct_degree = direct_degree
        self.fold_backend = fold_backend
        self.direct_dyadic = direct_dyadic
        self.project_decoder_relations = project_decoder_relations
        self.shared_decoder_folds = shared_decoder_folds
        self.decoder_fold_tail_trits = decoder_fold_tail_trits
        self.decoder_fold_opposites = decoder_fold_opposites
        self.decoder_fold_remainder = decoder_fold_remainder
        # Local to this run; do not retain stale coefficient variants
        # after a subsequent catalog publication.
        self.loader = lru_cache(maxsize=len(self.inventory) or 1)(unit_loader)
        self.controller_loader = lru_cache(maxsize=12)(compile_shared_binary_controller_leaf)
        self.variant_loader = lru_cache(maxsize=max(1,len(self.inventory)))(self._compile_variant)
        self._portfolio = None

    def _entries(self):
        if self._portfolio is None:
            self._portfolio = shared_inverse_portfolio(include_adapter_variants=True)
        return self._portfolio

    def _compile_variant(self, modulus, fingerprint, coefficient_cap):
        point = self._entries().get(modulus,{}).get(fingerprint)
        if point is None or inverse_leaf_fingerprint(point)!=fingerprint:
            raise ValueError("unavailable pinned leaf fingerprint")
        return compile_shared_inverse_variant(point,coefficient_cap=coefficient_cap)

    def _alternative_leaves(self, m, limit):
        if not limit:
            return ()
        eligible = self._entries().get(m, {})
        if not eligible:
            return ()
        native = inverse_leaf_fingerprint(self.loader(m, coefficient_cap=self.cap))
        choices = [(fingerprint, row) for fingerprint, row in eligible.items()
                   if fingerprint != native and not row["auxiliary_bits"]
                   and max(map(abs,row["coefficients"]),default=0)<=self.cap]
        choices.sort(key=lambda r: shared_leaf_rank(r[1]))
        return tuple(((m,k),) for k,_ in choices[:limit])

    def build_block(self, moduli, packets=(), *, witnesses=False, roots=(), block_cap=0,
                    leaf_variants=(), decoder_row_mixes=()):
        if block_cap and not 9 <= block_cap <= self.cap:
            raise ValueError("block build cap must fit the compiler budget")
        variants = dict(leaf_variants)
        if len(variants)!=len(leaf_variants) or any(m not in moduli for m in variants):
            raise ValueError("leaf overrides must identify distinct moduli in this block")
        def load(m, *, coefficient_cap):
            if m in variants:
                return self.variant_loader(m,variants[m],coefficient_cap)
            return self.loader(m,coefficient_cap=coefficient_cap)

        block,meta = _build(self.target, *self.widths, moduli, coefficient_cap=block_cap or self.cap,
                            fold_copies=True, project_factors=True, row_search=True,
                            require_full_coverage=False, binding=self.binding, residue_packets=packets,
                            direct_degree=self.direct_degree, unit_loader=load,
                            index_witnesses=witnesses, fold_backend=self.fold_backend, root_packets=roots,
                            direct_dyadic=self.direct_dyadic, controller_loader=self.controller_loader,
                            project_decoder_relations=self.project_decoder_relations,
                            pinned_unit_moduli=variants, shared_decoder_folds=self.shared_decoder_folds,
                            decoder_fold_tail_trits=self.decoder_fold_tail_trits,
                            decoder_row_mixes=decoder_row_mixes,
                            decoder_fold_opposites=self.decoder_fold_opposites,
                            decoder_fold_remainder=self.decoder_fold_remainder)
        if variants:
            meta["leaf_variants"] = tuple(sorted(variants.items()))
        return block,meta

    def price(self, max_stride=24, packet_limit=36, *, progress=None, seeded_packets=(),
              mixed_limit=0, mixed_layout_probe=0, root_limit=0, focus_cover=False,
              leaf_variant_limit=0, packet_variant_limit=0, variant_moduli=None):
        if (not 0 <= packet_limit <= 100 or not 0 <= mixed_limit <= 100
                or not 0 <= mixed_layout_probe <= 20 or not 0 <= root_limit <= 40
                or not 0 <= leaf_variant_limit <= 4 or not 0 <= packet_variant_limit <= 8):
            raise ValueError("bounded packet trial count required")
        inventory = viable_cover_inventory(self.inventory, self.needed) if focus_cover else self.inventory
        all_candidates = packet_candidates(inventory, max(self.widths), max_stride=max_stride)
        mixed_candidates = (packet_candidates(inventory, max(self.widths), max_stride=max_stride,
                                               mixed=True) if mixed_limit else ())
        seeded_packets = tuple((stride, sign, tuple(group)) for stride, sign, group in seeded_packets)
        if len(seeded_packets) > 12 or any(
                not 1 <= stride <= 128 or sign not in (-1, 0, 1) or len(group) < 2
                or any(m not in self.inventory for m in group)
                or not _compatible_packet(stride, sign, group)
                or len({self.inventory[m] for m in group}) != len(group)
                for stride, sign, group in seeded_packets):
            raise ValueError("invalid bounded incumbent packet seeds")
        seeded_packets = tuple((b, s, g) for b, s, g in seeded_packets if all(m in inventory for m in g))
        priced_candidates = tuple(dict.fromkeys((*seeded_packets, *all_candidates[:packet_limit],
                                                 *mixed_candidates[:mixed_limit])))
        singles, packets, trials, single_trials = {}, [], [], []
        wanted = set(inventory) if variant_moduli is None else set(variant_moduli)
        alternatives = {m:self._alternative_leaves(m,leaf_variant_limit) if m in wanted else ()
                        for m in inventory}

        def try_layout(group, stride, sign, layout, order, overrides, output):
            desc = (stride, sign, group) if layout == "both" else (stride, sign, group, layout)
            packet = (desc,) if stride and not order else ()
            roots = ((stride,order,group,layout),) if order else ()
            try:
                block, meta = self.build_block(group, packet, roots=roots, leaf_variants=overrides)
            except RuntimeError as error:
                if "coefficient cap" not in str(error):
                    raise
                output.append(dict(stride=stride,sign=sign,order=order,moduli=group,layout=layout,
                                   leaf_variants=overrides,state="over_coefficient_cap"))
                return None
            choice = _price(block, meta, stride, sign, layout, order)
            output.append(choice)
            if progress:
                progress("root" if order else "packet" if stride else "singleton", choice)
            return choice if choice.cap<=self.cap else None

        for mod in inventory:
            singles[mod] = []
            for overrides in ((),*alternatives[mod]):
                choice = try_layout((mod,),0,1,"both",0,overrides,single_trials)
                if choice is not None:
                    singles[mod].append(choice)

        def packet_overrides(group):
            # Approximate only the proposal order, never the assembled price.
            if packet_variant_limit:
                candidates = []
                menus = []
                for m in group:
                    priced = {s.leaf_variants:s.variables for s in singles[m]}
                    gap = max(priced.values(),default=0)+1
                    menus.append(tuple((k,priced.get(k,gap)) for k in
                                       ((),*alternatives[m])))
                for combo in product(*menus):
                    override = tuple(sorted(v for keys,_ in combo for v in keys))
                    if override:
                        candidates.append((sum(n for _,n in combo),override))
                return ((),*(k for _,k in sorted(candidates)[:packet_variant_limit]))
            return ((),)

        def retain(choice):
            return choice is not None and (not all(singles[m] for m in choice.moduli)
                    or choice.variables<=sum(min(s.variables for s in singles[m]) for m in choice.moduli))

        tested_mixed = 0
        for stride, sign, group in priced_candidates:
            layouts = MIXED_LAYOUTS if not sign and tested_mixed < mixed_layout_probe else ("both",)
            tested_mixed += int(not sign)
            for layout in layouts:
                for overrides in packet_overrides(group):
                    choice = try_layout(group,stride,sign,layout,0,overrides,trials)
                    if retain(choice):
                        packets.append(choice)
        candidates = (root_packet_candidates(inventory, min(self.widths), max_stride=max_stride)
                      if root_limit else ())
        for stride, order, group in candidates[:root_limit]:
            for layout in ROOT_LAYOUTS:
                for overrides in packet_overrides(group):
                    choice = try_layout(group,stride,0,layout,order,overrides,trials)
                    if retain(choice):
                        packets.append(choice)
        return tuple(s for menu in singles.values() for s in menu), tuple(packets), dict(
            enumerated_packets=len(all_candidates), tried_packets=len(trials), trials=trials,
            singleton_trials=single_trials,
            incumbent_seeds=len(seeded_packets), enumerated_mixed=len(mixed_candidates),
            enumerated_roots=len(candidates),
            pruned_inventory=tuple(m for m in self.inventory if m not in inventory),
        )

    def assemble(self, selection):
        moduli = tuple(m for piece in selection for m in piece.moduli)
        if len({self.inventory[m] for m in moduli}) != len(moduli) or math.prod(moduli) < self.needed:
            raise ValueError("selected blocks do not form a certified CRT cover")
        bqm = dimod.BinaryQuadraticModel(dimod.BINARY)
        last, parts, factor_copy_edges = {}, [], []
        for index, piece in enumerate(selection):
            block, meta = self.build_block(piece.moduli, piece.packet, witnesses=True,
                                           roots=piece.root_packet, block_cap=piece.build_cap,
                                           leaf_variants=piece.leaf_variants)
            if replace(_price(block, meta, piece.stride, piece.sign, piece.layout, piece.order),
                       build_cap=piece.build_cap) != piece:
                raise ValueError("standalone block changed since pricing")
            names = {v: f"j{index}:{v}" for v in block.variables}
            bqm.update(block.relabel_variables(names, inplace=False))
            for word in meta["words"].values():
                for variable in word:
                    if variable not in names:
                        continue
                    current = names[variable]
                    if variable in last:
                        other = last[variable]
                        bqm.add_linear(other, 1)
                        bqm.add_linear(current, 1)
                        bqm.add_quadratic(other, current, -2)
                        factor_copy_edges.append((other, current))
                    last[variable] = current
            parts.append((names, meta))
        peak = max(max(map(abs, bqm.linear.values()), default=0),
                   max(map(abs, bqm.quadratic.values()), default=0))
        if len(bqm.variables) != sum(piece.variables for piece in selection) or peak > self.cap:
            raise AssertionError("stitched joint CRT size or coefficient cap failed")
        return bqm, dict(parts=parts, factor_ports=last, moduli=moduli,
                         factor_copy_edges=tuple(factor_copy_edges))


def joint_crt_witness(meta, left, right):
    aliases = meta.get("copy_representatives", {})
    witness = {}
    for names, block in meta["parts"]:
        for k, v in carry_save_shared_crt_witness(block, left, right).items():
            node = names[k]
            if witness.setdefault(aliases.get(node, node), v) != v:
                raise ValueError("witness violates a certified copy identity")
    return witness

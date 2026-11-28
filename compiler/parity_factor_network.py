"""Constructible parity-helper networks for quadratic carry representatives.

This reuses exact care kernels and heuristic symplectic rank descent. Unlike
the free-wire mapper,both factor inputs may be non-free GF2 parities: their
binary count helpers are allocated explicitly,reused,and honestly charged.
No minimal-rank,optimal-circuit or all-width bound is asserted.
"""
from itertools import combinations
from random import Random
import time
import numpy as np
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import FORMAT, coefficients
from compiler.current_care_technology import pack
from compiler.parity_majority_macros import xor_selected, replay
from compiler.quadratic_carry_chart import factor_quadratic
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_carry_quadratic_rank import relation_coset, matrix_rows, rank
from scripts.probe_residual_rank_root_carry import descend_coset


class ParityPool:
    def __init__(self, B, forms):
        self.B = np.asarray(B, dtype=np.int64)
        if (self.B.ndim != 2 or not 1 <= len(self.B) <= 8192 or not 1 <= self.B.shape[1] <= 40
                or np.any((self.B != 0) & (self.B != 1)) or not 1 <= len(forms) <= 319):
            raise ValueError('bounded physical source rows and root bank required')
        self.n = self.B.shape[1]
        A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
        self.forms = [tuple(f) for f in forms]; zero = (0,)*(self.n+1)
        if zero not in self.forms:
            self.forms.append(zero)
        self.zero_index = self.forms.index(zero)
        self.masks = []; self.truths = []; self.singles = {}; self.cache = {}
        for i, f in enumerate(self.forms):
            if len(f) != self.n+1 or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
                raise ValueError('bounded literal parity-factor input form required')
            values = A @ np.asarray(f, dtype=np.int64)
            if np.any((values != 0) & (values != 1)):
                raise ValueError('parity-factor root is not INTEGER Boolean on complete care')
            mask = sum((v & 1) << j for j, v in enumerate(f[1:])); self.masks.append(mask)
            self.truths.append(pack(values)); self.singles.setdefault(mask, 1 << i)
        if len(self.forms) > 320 or len(BinarySpan(tuple(self.masks)).basis) != self.n:
            raise ValueError('bounded root bank spanning ALL physical parity directions required')
        self.pairs = {}
        for i, j in combinations(range(len(self.forms)), 2):
            self.pairs.setdefault(self.masks[i] ^ self.masks[j], (1 << i) ^ (1 << j))
        self.span = BinarySpan(tuple(self.masks))
        _, _, self.kernel, _ = relation_coset(self.masks, 0)
        self.kernel.sort(key=int.bit_count)

    def representation(self, mask):
        if type(mask) is not int or not 0 <= mask < 1 << self.n:
            raise ValueError('literal physical GF2 parity direction required')
        if mask in self.cache:
            return self.cache[mask]
        if not mask:
            word = 0
        elif mask in self.singles:
            word = self.singles[mask]
        elif mask in self.pairs:
            word = self.pairs[mask]
        else:
            word = None
            for i, value in enumerate(self.masks):
                pair = self.pairs.get(mask ^ value)
                if pair is not None:
                    word = pair ^ (1 << i); break
            if word is None:
                rem, word = self.span.reduce(mask)
                if rem:
                    raise ValueError('physical parity is outside the supposedly spanning root bank')
                for _ in range(3):
                    before = word.bit_count()
                    for v in self.kernel:
                        if (word ^ v).bit_count() < word.bit_count():
                            word ^= v
                    if before == word.bit_count():
                        break
        if xor_selected(self.masks, word) != mask:
            raise ValueError('short parity representation failed exact GF2 replay')
        if len(self.cache) < 50000:
            self.cache[mask] = word
        return word

    def helper_cost(self, mask):
        return max(0, self.representation(mask).bit_count().bit_length()-1)

    def choices(self, factors, maximum_cost, deadline):
        used = set(); chosen = []; cost = 0
        for a, b in factors:
            best = None
            for aa, bb in ((a, b), (a, a ^ b), (a ^ b, b)):
                for z, zmask in enumerate(self.masks):
                    if time.monotonic() >= deadline:
                        return None
                    needed = {aa ^ zmask, bb ^ zmask}-used
                    additional = 1+sum(self.helper_cost(v) for v in needed)
                    score = (additional, sum(self.representation(v).bit_count() for v in needed), z)
                    if best is None or score < best[0]:
                        best = (score, aa, bb, z, needed)
            cost += best[0][0]
            if cost >= maximum_cost:
                return None
            used |= best[4]; chosen.append((best[1], best[2], best[3]))
        return chosen


def construct(pool, factors_with_anchors):
    n = pool.n; axis = n; blocks = []; virtual = {}; semantic_axes = []
    def parity(mask):
        nonlocal axis
        if mask in virtual:
            f = virtual[mask]
            return [*f, *([0]*(axis+1-len(f)))]
        word = pool.representation(mask)
        indices = [i for i in range(len(pool.forms)) if word >> i & 1]
        f = [sum(pool.forms[i][j] for i in indices) for j in range(n+1)]
        f += [0]*(axis-n)
        weights = [2 << i for i in range(max(0, len(indices).bit_length()-1))]
        if weights:
            blocks.append(dict(form=f[:], weights=weights, decoder_mask=[0]*len(weights),
                               role='shared_parity_helpers', parity_mask=mask))
            f += [-w for w in weights]; axis += len(weights)
        virtual[mask] = f[:]
        return f
    for a, b, anchor in factors_with_anchors:
        zmask = pool.masks[anchor]
        first = parity(a ^ zmask); second = parity(b ^ zmask)
        first += [0]*(axis+1-len(first))
        z = [*pool.forms[anchor], *([0]*(axis-n))]
        form = [x+y+w for x, y, w in zip(first, second, z)]
        blocks.append(dict(form=form, weights=[2], decoder_mask=[1], role='semantic_anchored_MAJ'))
        semantic_axes.append(axis); axis += 1
    if not blocks or axis > 48:
        raise ValueError('bounded nonempty parity-factor network required')
    program = dict(format=FORMAT, variables=axis, atoms=[]); cursor = n
    for j, block in enumerate(blocks):
        terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
        terms += [(cursor+i, -w) for i, w in enumerate(block['weights'])]
        program['atoms'].append(dict(id='parity_factor:'+str(j), kind='integer_root',
                                     form=expression(block['form'][0], terms)))
        cursor += len(block['weights'])
    result = dict(blocks=blocks, program=program, coefficients=coefficients(program),
        physical_output_cost=axis-n, genuine_auxiliary_outputs=axis-n-len(semantic_axes),
        semantic_output_axes=semantic_axes, distinct_virtual_parities=len(virtual))
    extended = replay(pool.B, result)
    result['output_truth'] = xor_selected(tuple(map(pack, extended.T)),
                                        sum(1 << i for i in semantic_axes))
    return result


def best_exchange(B, old, forms, *, teacher_forms=(), seconds=90, seed=2194):
    started = time.monotonic(); deadline = started+seconds; B = np.asarray(B, dtype=np.int64)
    if (not 1 <= seconds <= 180 or B.ndim != 2 or not 1 <= len(B) <= 8192
            or not 1 <= B.shape[1] <= 40 or np.any((B != 0) & (B != 1))
            or not 3 <= len(old) <= 8 or not 2 <= len(forms) <= 319):
        raise ValueError('bounded source-bound parity-factor exchange required')
    pool = ParityPool(B, forms); n = pool.n; full = (1 << len(B))-1
    physical = tuple(map(pack, B.T)); affine = BinarySpan((full, *physical))
    if len(affine.basis) != n+1:
        raise ValueError('independent complete-care affine chart required')
    pairs = tuple(combinations(range(n), 2))
    quadratic = tuple(affine.reduce(physical[i] & physical[j])[0] for i, j in pairs)
    span = BinarySpan(quadratic); codes = []
    for col in old:
        rem, code = span.reduce(affine.reduce(col)[0])
        if rem:
            raise ValueError('old count bit is outside complete-care quadratic span')
        codes.append(code)
    _, _, kernel, _ = relation_coset(quadratic, 0)
    K = [matrix_rows(v, n) for v in kernel]; rng = Random(seed)
    teachers = []
    if teacher_forms:
        if len(teacher_forms) != len(old):
            raise ValueError('one actual-source teacher count per old state required')
        for f, col in zip(teacher_forms, old):
            code = sum(((f[i+1] & 1)*(f[j+1] & 1)) << k for k, (i, j) in enumerate(pairs))
            if xor_selected(quadratic, code) != affine.reduce(col)[0]:
                raise ValueError('teacher count uses another quadratic care chart')
            teachers.append(code)
    report = dict(status='parity_factor_network_budget_NOT_infeasibility', best=None,
        best_variable_gain=0, old_subsets_processed=0, representatives_tested=0,
        rank_census={}, explicit_helper_costs_tested=0, complete_subset_iteration=False,
        care_kernel_dimension=len(kernel), parity_representations_cached=0,
        rank_search_is_heuristic_NOT_a_lower_bound=True, catalog_mutated=False)
    full_span = BinarySpan(tuple([full, *physical, *old])); best_score = (0, 0, 0)
    if len(full_span.basis) != n+1+len(old):
        raise ValueError('independent physical/old-state source chart required')
    subsets = sorted((s for s in range(1, 1 << len(old)) if s.bit_count() >= 2),
                     key=lambda s: (-s.bit_count(), s))
    for selected in subsets:
        if time.monotonic() >= deadline:
            break
        retired = selected.bit_count(); initial = xor_selected(codes, selected)
        seeds = {initial}
        if teachers:
            seeds.add(xor_selected(teachers, selected))
        tested = set()
        for code in tuple(seeds):
            lowered, _, _ = descend_coset(code, K, kernel, n, rng,
                min(deadline, time.monotonic()+.12), restarts=2)
            for candidate in (code, lowered):
                if candidate in tested or time.monotonic() >= deadline:
                    continue
                tested.add(candidate); rows = matrix_rows(candidate, n); r = rank(rows)
                report['rank_census'][str(r)] = report['rank_census'].get(str(r), 0)+1
                report['representatives_tested'] += 1
                if not r or r//2 >= retired:
                    continue
                factors, _, _ = factor_quadratic(rows, 0)
                chosen = pool.choices(factors, retired, deadline)
                report['explicit_helper_costs_tested'] += 1
                if chosen is None:
                    continue
                network = construct(pool, chosen); cost = network['physical_output_cost']; gain = retired-cost
                score = (gain, -cost, -network['genuine_auxiliary_outputs'])
                if gain <= 0 or score <= best_score:
                    continue
                output = network.pop('output_truth'); remainder, coordinate = full_span.reduce(output)
                if remainder or coordinate >> (n+1) != selected:
                    raise ValueError('factored sequential network failed FULL-care old-subset identity')
                best_score = score
                report.update(best_variable_gain=gain, best=dict(selected=[i for i in range(len(old)) if selected >> i & 1],
                    retired=retired, physical_output_cost=cost, genuine_auxiliary_outputs=network['genuine_auxiliary_outputs'],
                    variable_gain=gain, affine_phase_word=coordinate & ((1 << (n+1))-1),
                    chosen_factor_anchors=[list(v) for v in chosen], network=network,
                    full_care_topological_digits_and_output_identity_verified=True,
                    needs_masked_sequential_modular_certificate=True))
        report['old_subsets_processed'] += 1
    else:
        report['complete_subset_iteration'] = True
        report['status'] = 'finite_parity_factor_network_scout_finished'
    report['parity_representations_cached'] = len(pool.cache)
    report['seconds'] = time.monotonic()-started
    return report

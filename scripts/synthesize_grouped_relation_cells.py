#!/usr/bin/env python3
"""Greedy relation-cell synthesis with existential representative groups.

No coefficient solver is used. Every primitive is a nonnegative integer
QUBO on existing coordinates. Each added cell must preserve at least one
word in EVERY semantic group. Only elimination of ALL invalid zero states,
followed by the independent integer oracle, is a complete certificate.
This finite cell-alphabet search is not a uniform compiler or DAG theorem.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import heapq
from itertools import combinations
import json
from pathlib import Path
import random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.probe_affine_product_state_lift import source_point,zero_interface_gauge,complement_coefficients
from scripts.probe_popcount_cell_decomposition import cell_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues
from scripts.search_lifted_square_energy_descent import verified_leaf_candidate
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry
from scripts.probe_balanced_prime_power_leaves import balanced_prime_power_basis


def packed_mask(values):
    return int.from_bytes(np.packbits(np.asarray(values,dtype=np.uint8),bitorder='little').tobytes(),'little')


def variable_masks(width,words):
    words = np.asarray(words,dtype=np.uint64)
    return tuple(packed_mask((words >> bit) & 1) for bit in range(width))


def allowed_cell_mask(kind,indices,flips,masks,universe):
    literals = [masks[index] ^ (universe if flip else 0) for index,flip in zip(indices,flips)]
    if kind == 'copy':
        return literals[0] ^ literals[1]
    if kind == 'nae3':
        a,b,c = literals
        return (a | b | c) & ~(a & b & c) & universe
    if kind in ('mid5','mid7'):
        ones = twos = fours = 0
        for literal in literals:
            carry = ones & literal
            ones ^= literal
            next_carry = twos & carry
            twos ^= carry
            fours ^= next_carry
        if kind == 'mid5':
            return twos & ~fours & universe
        return ((~fours & twos & ones) | (fours & ~twos & ~ones)) & universe
    if kind == 'and':
        return universe ^ ((literals[0] & literals[1]) ^ literals[2])
    if kind == 'maj':
        a,b,c,z = literals
        majority = (a & b) | (a & c) | (b & c)
        return universe ^ (majority ^ z)
    if kind == 'full_adder':
        a,b,c,s,z = literals
        majority = (a & b) | (a & c) | (b & c)
        return (universe ^ ((a ^ b ^ c) ^ s)) & (universe ^ (majority ^ z))
    raise ValueError('unknown technology cell')


def coefficients_for_cell(width,kind,indices,flips):
    if kind == 'mid7':
        weights = [0]*width
        for index,flip in zip(indices,flips):
            weights[index] = 1-2*flip
        constant = sum(flips)
        singles = [(weight*weight+(2*constant-7)*weight)//2 for weight in weights]
        pairs = [weights[i]*weights[j] for i in range(width) for j in range(i+1,width)]
        return tuple((*singles,*pairs,(constant-3)*(constant-4)//2))
    if kind not in ('and','maj','full_adder'):
        return cell_coefficients(width,indices,flips)
    q = [0]*(width*(width+1)//2+1)
    if kind == 'full_adder':
        weights = dict(zip(indices,(1,1,1,-1,-2)))
        for index,value in weights.items():
            q[index] = value*value
        terms = [(i,j,2*weights[i]*weights[j]) for i,j in combinations(indices,2)]
    else:
        *inputs,z = indices
        q[z] = 3
        terms = [(i,j,1) for i,j in combinations(inputs,2)]
        terms += [(index,z,-2) for index in inputs]
    for first,second,value in terms:
        first,second = sorted((first,second))
        column = width+first*(2*width-first-1)//2+second-first-1
        q[column] = value
    mask = sum(int(flip) << index for index,flip in zip(indices,flips))
    return complement_coefficients(q,width,mask)


def cell_specs(width,full_adder=False,midpoint7=False):
    for size,kind in ((2,'copy'),(3,'nae3'),(5,'mid5')):
        for indices in combinations(range(width),size):
            for flip_word in range(1 << (size-1)):
                yield kind,indices,(0,)+tuple(flip_word >> bit & 1 for bit in range(size-1))
    for triple in combinations(range(width),3):
        for output in triple:
            indices = (*[index for index in triple if index != output],output)
            for flip_word in range(8):
                yield 'and',indices,tuple(flip_word >> bit & 1 for bit in range(3))
    for quartet in combinations(range(width),4):
        for output in quartet:
            indices = (*[index for index in quartet if index != output],output)
            for flip_word in range(8):
                yield 'maj',indices,(0,)+tuple(flip_word >> bit & 1 for bit in range(3))
    if midpoint7:
        for indices in combinations(range(width),7):
            for flip_word in range(64):
                yield 'mid7',indices,(0,)+tuple(flip_word >> bit & 1 for bit in range(6))
    if full_adder:
        for five in combinations(range(width),5):
            for carry in five:
                for total in five:
                    if total == carry:
                        continue
                    indices = (*[index for index in five if index not in (total,carry)],total,carry)
                    for flip_word in range(16):
                        yield 'full_adder',indices,(0,)+tuple(flip_word >> bit & 1 for bit in range(4))


def catalog_source(modulus,cache=DEFAULT_MODULAR_CACHE,mode='product'):
    if mode not in ('product','square'):
        raise ValueError('product or square mode required')
    entry = load_modular_cache(cache)[modulus,-1 if mode == 'square' else 1,mode == 'square']
    if mode == 'square':
        q = entry[6]
        source = dict(status='sat',mode='square',modulus=modulus,target=-1,
            left_basis=entry[2],right_basis=entry[4],auxiliary_bits=len(entry[7]),coefficients=q,
            max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(bool(value) for value in q),
            coefficient_l1=sum(map(abs,q)))
        verified_streaming_entry(source,allow_small_auxiliary=bool(entry[7]),maximum_auxiliary_bits=3)
        return dict(status='radix_only',mode='square',modulus=modulus,target=-1,
            left_basis=entry[2],right_basis=entry[4],source_auxiliaries_discarded=len(entry[7]),
            scope='verified source RADICES only; old auxiliary functions and coefficients are not retained')
    if entry[7]:
        raise ValueError('aux-free catalog parent required')
    q = entry[6]
    return dict(status='sat',mode='product',modulus=modulus,target=1,
        left_basis=entry[2],right_basis=entry[3],auxiliary_bits=0,coefficients=q,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(bool(value) for value in q),
        coefficient_l1=sum(map(abs,q)))


def balanced_cell_lift(payload,base,exponent):
    """Lift a VERIFIED cell parent; semantic coverage is checked again below."""
    source = min(certificate_records(payload),key=lambda row:row['max_abs_coefficient'])
    verified_streaming_entry(source)
    old = balanced_prime_power_basis(base,exponent-1)
    new = balanced_prime_power_basis(base,exponent)
    if (source['modulus'] != base**(exponent-1) or source['target'] != 1
        or source.get('auxiliary_bits',0) or source.get('left_offset',0) or source.get('right_offset',0)
        or tuple(source['left_basis']) != old or tuple(source['right_basis']) != old
        or not source.get('cell_terms') or 2*len(new) > 16 or base**exponent > 128):
        raise ValueError('an exact smaller balanced cell parent and <=16 target coordinates are required')
    rebuilt = np.sum([coefficients_for_cell(2*len(old),term['kind'],term['indices'],term['flips'])
                      for term in source['cell_terms']],axis=0)
    if not np.array_equal(rebuilt,np.asarray(source['coefficients'])):
        raise ValueError('parent cell decomposition does not reconstruct its exact coefficients')
    terms = []
    for term in source['cell_terms']:
        indices = tuple(index if index < len(old) else index-len(old)+len(new) for index in term['indices'])
        terms.append((term['kind'],indices,tuple(term['flips'])))
    return base**exponent,new,new,terms


def mask_words(mask,limit=None):
    words = []
    while mask and (limit is None or len(words) < limit):
        low = mask & -mask
        words.append(low.bit_length()-1)
        mask ^= low
    return words


def forbid_matrix(masks,words,cube_size):
    """Selected bitset columns only; never allocate the full cell/cube table."""
    words = np.asarray(words,dtype=np.int64)
    result = np.empty((len(words),len(masks)),dtype=np.int8)
    for column,mask in enumerate(masks):
        packed = np.frombuffer(int(mask).to_bytes((cube_size+7)//8,'little'),dtype=np.uint8)
        result[:,column] = 1-((packed[words >> 3] >> (words & 7)) & 1)
    return result


def pin_universal_cells(cells,parent_count,initial_full,initial_compact,valid_cube,maximum_steps):
    """Pin only relations preserving EVERY still-valid raw representative.

    They cannot constrain the transversal choice. Deduplicating cells on the
    remaining cube is also exact: outside that cube a pinned nonnegative cell
    already supplies positive energy. This is not an optimal cell-cover proof.
    """
    universal = [index for index,cell in enumerate(cells[parent_count:],parent_count)
                 if cell[3] & initial_compact == initial_compact]
    target = initial_full
    for index in universal:
        target &= cells[index][4]
    chosen = list(range(parent_count))
    remaining = initial_full
    while remaining != target and len(chosen) < maximum_steps:
        scored = [(-(remaining & ~cells[index][4]).bit_count(),len(cells[index][1]),index)
                  for index in universal if index not in chosen]
        if not scored:
            break
        killed,_,index = min(scored)
        if not killed:
            break
        chosen.append(index)
        remaining &= cells[index][4]
    pinned = [cells[index] for index in chosen]
    seen = {cell[4] & remaining for cell in pinned}
    reduced = list(pinned)
    invalid = remaining & ~valid_cube
    for cell in cells:
        key = cell[4] & remaining
        if key in seen or not (invalid & ~cell[4]):
            continue
        seen.add(key)
        reduced.append(cell)
    return reduced,len(pinned),remaining,dict(
        automatically_pinned_universal_cells=len(chosen)-parent_count,
        preserves_every_inherited_valid_raw_representative=True,
        pool_before_universal_quotient=len(cells),pool_after_universal_quotient=len(reduced),
        universal_quotient_zero_states=remaining.bit_count(),
        universal_cover_complete=remaining == target)


def exact_grouped_cell_cover(cells,parent_count,initial_full,initial_compact,valid_cube,
                             group_masks,cube_size,deadline,maximum_steps,seed_cells=(),threads=4):
    """LP-filtered Boolean cell selection, not coefficient or DAG synthesis.

    A selector for a valid representative conflicts pairwise with EVERY cell
    excluding it. Invalid cube rows are separated lazily and independently
    checked as integer bitsets after every incumbent. A returned cover is
    therefore complete even though the initial model contains only a subset
    of invalid rows. Infeasibility is confined to this enumerated alphabet,
    inherited chart and cell-count budget.
    """
    import gurobipy as gp
    from scipy import sparse
    started = time.monotonic()
    report = dict(status='unknown',coefficient_solver_used=False,structural_solver_used=True,
                  scope='enumerated nonnegative cells, fixed radix/parent and finite cell budget',
                  maximum_cells=maximum_steps,history=[])
    if len(cells) > 12000:
        return None,dict(report,stop_reason='structural_model_cell_cap',cells=len(cells))
    valid_indices = mask_words(initial_compact)
    compact_positions = {word:position for position,word in enumerate(valid_indices)}
    blocked = forbid_matrix([cell[3] for cell in cells],valid_indices,
                            max([1,initial_compact.bit_length(),*(cell[3].bit_length() for cell in cells)]))
    witness_rows,cell_columns = np.nonzero(blocked)
    if len(witness_rows) > 2000000:
        return None,dict(report,stop_reason='structural_model_pair_incidence_cap',
                         pair_conflicts=int(len(witness_rows)))
    nc,nw = len(cells),len(valid_indices)
    pair_rows = np.repeat(np.arange(len(witness_rows),dtype=np.int32),2)
    pair_columns = np.column_stack((cell_columns,nc+witness_rows)).reshape(-1)
    conflicts = sparse.csr_matrix((np.ones(len(pair_rows),dtype=np.int8),(pair_rows,pair_columns)),
                                 shape=(len(witness_rows),nc+nw))
    group_rows,group_columns = [],[]
    for index,group in enumerate(group_masks):
        positions = [compact_positions[word] for word in mask_words(group & initial_compact)]
        if not positions:
            raise AssertionError('structural model has an empty semantic group')
        group_rows.extend([index]*len(positions))
        group_columns.extend(nc+position for position in positions)
    groups = sparse.csr_matrix((np.ones(len(group_rows),dtype=np.int8),(group_rows,group_columns)),
                               shape=(len(group_masks),nc+nw))
    report.update(cells=nc,witnesses=nw,pair_conflicts=len(witness_rows))
    if time.monotonic() >= deadline:
        return None,dict(report,stop_reason='model_build_wall_limit')
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0)
        env.start()
        with gp.Model('grouped_technology_cell_cover',env=env) as model:
            model.Params.Threads = threads
            model.Params.SoftMemLimit = 3
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            model.Params.IntegralityFocus = 1
            choice = model.addMVar(nc+nw,lb=0,ub=1)
            if parent_count:
                choice[:parent_count].LB = 1
            model.addMConstr(conflicts,choice,gp.GRB.LESS_EQUAL,np.ones(len(witness_rows)))
            model.addMConstr(groups,choice,gp.GRB.EQUAL,np.ones(len(group_masks)))
            model.addConstr(choice[:nc].sum() <= maximum_steps)
            cut_words = set()
            def add_cuts(words):
                novel = [word for word in words if word not in cut_words]
                if not novel:
                    return
                matrix = forbid_matrix([cell[4] for cell in cells],novel,cube_size)
                if np.any(matrix.sum(axis=1) == 0):
                    raise AssertionError('an alphabet obstruction escaped the exact census')
                model.addMConstr(sparse.csr_matrix(matrix),choice[:nc],gp.GRB.GREATER_EQUAL,np.ones(len(novel)))
                cut_words.update(novel)
            invalid = initial_full & ~valid_cube
            # A greedy seed's residual is more informative than low cube words.
            seed_full,seed_compact = initial_full,initial_compact
            for index in seed_cells:
                seed_full &= cells[index][4]
                seed_compact &= cells[index][3]
            add_cuts(mask_words(seed_full & ~valid_cube,256) or mask_words(invalid,256))
            model.setObjective(0)
            model.Params.TimeLimit = min(5,max(.1,deadline-time.monotonic()))
            model.optimize()
            report['lp_status'] = int(model.Status)
            report['lp_seconds'] = time.monotonic()-started
            if model.Status == gp.GRB.INFEASIBLE:
                return None,dict(report,status='restricted_cell_cover_lp_infeasible',
                                 invalid_cube_cuts=len(cut_words))
            choice.VType = gp.GRB.BINARY
            model.Params.SolutionLimit = 1
            model.Params.MIPFocus = 1
            if seed_compact and all(group & seed_compact for group in group_masks):
                warm = np.zeros(nc+nw)
                warm[list(seed_cells)] = 1
                for group in group_masks:
                    first = mask_words(group & seed_compact,1)[0]
                    warm[nc+compact_positions[first]] = 1
                choice.Start = warm
            for iteration in range(128):
                if time.monotonic() >= deadline:
                    report['stop_reason'] = 'structural_solve_wall_limit'
                    break
                model.Params.TimeLimit = max(.1,deadline-time.monotonic())
                model.optimize()
                report['mip_status'] = int(model.Status)
                if not model.SolCount:
                    if model.Status == gp.GRB.INFEASIBLE:
                        report['status'] = 'restricted_cell_cover_mip_infeasible'
                    elif model.Status == gp.GRB.MEM_LIMIT:
                        report['stop_reason'] = 'solver_soft_memory_limit'
                    else:
                        report['stop_reason'] = 'structural_solver_no_incumbent'
                    break
                values = np.asarray(choice.X)
                if np.max(np.abs(values-np.rint(values))) > 1e-7:
                    report['stop_reason'] = 'nonintegral_structural_incumbent'
                    break
                chosen = np.flatnonzero(values[:nc] > .5).tolist()
                remaining_full,remaining_compact = initial_full,initial_compact
                for index in chosen:
                    remaining_full &= cells[index][4]
                    remaining_compact &= cells[index][3]
                if (len(chosen) > maximum_steps or any(not (group & remaining_compact) for group in group_masks)
                    or any(index not in chosen for index in range(parent_count))):
                    raise AssertionError('structural incumbent failed exact semantic verification')
                invalid = remaining_full & ~valid_cube
                report['history'].append(dict(iteration=iteration,cells=len(chosen),
                    invalid_zero_states=invalid.bit_count(),invalid_cube_cuts=len(cut_words),
                    elapsed_seconds=time.monotonic()-started))
                if not invalid:
                    return chosen,dict(report,status='complete_exact_cell_cover',seconds=time.monotonic()-started)
                add_cuts(mask_words(invalid,512))
                choice.Start = values
    report.update(seconds=time.monotonic()-started,invalid_cube_cuts=len(cut_words))
    return None,report


def sat_grouped_cell_cover(cells,parent_count,initial_full,initial_compact,valid_cube,
                           group_masks,cube_size,deadline,maximum_steps,seed_cells=()):
    """Native SAT on cell/witness compatibility; no integer coefficients.

    Internal SAT selectors are NOT QUBO auxiliaries. Timeouts and clause caps
    are unknown. Every returned cover is independently checked over the cube;
    redundant selected cells are removed before the physical cell budget gate.
    """
    from pysat.solvers import Solver
    from threading import Timer
    started = time.monotonic()
    report = dict(status='unknown',coefficient_solver_used=False,structural_solver_used=True,
                  backend='native_glucose4',history=[],maximum_cells=maximum_steps,
                  scope='enumerated cells and inherited chart only; not general QUBO infeasibility')
    if len(cells) > 32768:
        return None,dict(report,stop_reason='native_sat_cell_cap',cells=len(cells))
    nc = len(cells)
    valid_indices = mask_words(initial_compact)
    positions = {word:position for position,word in enumerate(valid_indices)}
    signatures = {}
    cell_signature = []
    for cell in cells:
        signature = cell[3] & initial_compact
        if signature not in signatures:
            signatures[signature] = len(signatures)
        cell_signature.append(signatures[signature])
    factored_conflicts = sum((initial_compact & ~signature).bit_count() for signature in signatures)
    original_conflicts = sum((initial_compact & ~cell[3]).bit_count() for cell in cells)
    report.update(compatibility_signatures=len(signatures),
        pair_conflicts_before_factorization=original_conflicts,
        pair_conflicts_after_factorization=factored_conflicts)
    if factored_conflicts > 8000000:
        return None,dict(report,stop_reason='native_sat_factored_pair_incidence_cap')
    clauses = literals = 0
    cuts = set()
    with Solver(name='glucose4') as solver:
        def clause(values):
            nonlocal clauses,literals
            values = list(map(int,values))
            if literals+len(values) > 50000000:
                raise MemoryError('native SAT literal safety cap')
            solver.add_clause(values)
            clauses += 1
            literals += len(values)
        try:
            for index in range(parent_count):
                clause([index+1])
            # c -> h(signature(c)); h -> compatibility with each witness.
            # These internal Boolean selectors share duplicate incidence rows
            # without introducing ANY physical QUBO state coordinate.
            for index,signature in enumerate(cell_signature):
                clause([-index-1,nc+len(valid_indices)+signature+1])
            for signature,index in signatures.items():
                selector = nc+len(valid_indices)+index+1
                for word in mask_words(initial_compact & ~signature):
                    clause([-selector,-nc-positions[word]-1])
            for group in group_masks:
                clause(nc+positions[word]+1 for word in mask_words(group & initial_compact))
            def add_cuts(words):
                novel = [word for word in words if word not in cuts]
                if not novel:
                    return
                for begin in range(0,len(novel),256):
                    batch = novel[begin:begin+256]
                    matrix = forbid_matrix([cell[4] for cell in cells],batch,cube_size)
                    for word,row in zip(batch,matrix):
                        candidates = np.flatnonzero(row)+1
                        if not len(candidates):
                            raise AssertionError('an alphabet obstruction escaped the native SAT census')
                        clause(candidates)
                        cuts.add(word)
            initial_invalid = initial_full & ~valid_cube
            invalid_words = mask_words(initial_invalid)
            seed_full,seed_compact = initial_full,initial_compact
            for index in seed_cells:
                seed_full &= cells[index][4]
                seed_compact &= cells[index][3]
            if len(invalid_words) <= 4096 and len(invalid_words)*nc <= 50000000:
                add_cuts(invalid_words)
            else:
                add_cuts(mask_words(seed_full & ~valid_cube,512))
                add_cuts(invalid_words[::max(1,len(invalid_words)//512)][:512])
            phases = [index+1 if index in seed_cells else -index-1 for index in range(nc)]
            phases.extend(-nc-witness-1 for witness in range(len(valid_indices)))
            active_signatures = {cell_signature[index] for index in seed_cells}
            phases.extend((1 if index in active_signatures else -1)*(nc+len(valid_indices)+index+1)
                          for index in range(len(signatures)))
            for group in group_masks:
                alive = group & seed_compact
                if alive:
                    witness = positions[mask_words(alive,1)[0]]
                    phases[nc+witness] = nc+witness+1
            solver.set_phases(phases)
            report.update(cells=nc,witnesses=len(valid_indices),build_seconds=time.monotonic()-started)
            for iteration in range(128):
                remaining_time = deadline-time.monotonic()
                if remaining_time <= 0:
                    report['stop_reason'] = 'native_sat_wall_limit'
                    break
                timer = Timer(remaining_time,solver.interrupt)
                timer.daemon = True
                timer.start()
                try:
                    answer = solver.solve_limited(expect_interrupt=True)
                finally:
                    timer.cancel()
                    timer.join(timeout=1)
                if answer is None:
                    report['stop_reason'] = 'native_sat_timeout'
                    break
                if answer is False:
                    report['status'] = 'restricted_cell_alphabet_sat_unsat'
                    break
                positive = {value for value in solver.get_model() if value > 0}
                chosen = [index for index in range(nc) if index+1 in positive]
                remaining_full,remaining_compact = initial_full,initial_compact
                for index in chosen:
                    remaining_full &= cells[index][4]
                    remaining_compact &= cells[index][3]
                if any(not (group & remaining_compact) for group in group_masks):
                    raise AssertionError('native SAT incumbent failed exact semantic verification')
                invalid = remaining_full & ~valid_cube
                report['history'].append(dict(iteration=iteration,cells=len(chosen),
                    invalid_zero_states=invalid.bit_count(),invalid_cube_cuts=len(cuts),
                    elapsed_seconds=time.monotonic()-started))
                if not invalid:
                    # Preserve pinned relations. Every omitted-cube assignment
                    # is still rejected by one of those nonnegative cells.
                    matrix = forbid_matrix([cells[index][4] for index in chosen],invalid_words,cube_size)
                    counts = matrix.sum(axis=1)
                    retained = list(chosen)
                    for column,index in reversed(list(enumerate(chosen))):
                        if index < parent_count:
                            continue
                        killed = matrix[:,column].astype(bool)
                        if np.all(counts[killed] >= 2):
                            counts -= matrix[:,column]
                            retained.remove(index)
                    report['selected_cells_before_exact_pruning'] = len(chosen)
                    report['selected_cells_after_exact_pruning'] = len(retained)
                    if len(retained) <= maximum_steps:
                        return retained,dict(report,status='complete_exact_cell_cover',
                            seconds=time.monotonic()-started,clauses=clauses,literals=literals)
                    report['stop_reason'] = 'complete_cover_exceeds_physical_cell_budget'
                    break
                add_cuts(mask_words(invalid,512))
        except MemoryError:
            report['stop_reason'] = 'native_sat_literal_safety_cap'
    report.update(seconds=time.monotonic()-started,clauses=clauses,literals=literals,invalid_cube_cuts=len(cuts))
    return None,report


def certify_cell_cover(p,target,left,right,lo,ro,cells,chosen,structural_solver=False,mode='product'):
    width = len(left)+len(right)
    q = tuple(map(int,np.sum([coefficients_for_cell(width,*cells[index][:3]) for index in chosen],axis=0)))
    gauge_mask = 0
    if lo or ro:
        left,right,q,gauge_mask = zero_interface_gauge(p,left,right,lo,ro,q)
    certificate = verified_leaf_candidate(p,left,right,q,0,
        'nonnegative grouped relation-cell synthesis; complete independent integer audit',mode,target)
    if certificate is None:
        raise AssertionError('cell conjunction failed the independent integer oracle')
    certificate.update(primitive_cell_count=len(chosen),coefficient_solver_used=False,
        structural_solver_used=structural_solver,source_complement_mask=gauge_mask,uniform_recurrence_proved=False,
        cell_terms=[dict(kind=cells[index][0],indices=cells[index][1],
            flips=[flip ^ (gauge_mask >> bit & 1) for bit,flip in zip(cells[index][1],cells[index][2])])
            for index in chosen])
    return certificate


def synthesize(payload,seconds=60,seed=0,maximum_steps=64,balanced_lift=None,full_adder=False,
               midpoint7=False,unpin_parent=False,exact_cover=False,threads=4,sat_cover=False):
    started = time.monotonic()
    deadline = started+seconds
    mode = payload.get('mode','product')
    if payload.get('status') == 'radix_only':
        if mode not in ('square','product') or payload.get('left_offset',0) or payload.get('right_offset',0):
            raise ValueError('radix-only sources must name product/square mode and zero offsets')
        p,target,left,right = payload['modulus'],payload['target'],payload['left_basis'],payload['right_basis']
        lo = ro = 0
    elif mode == 'square':
        raise ValueError('this square-cell lane accepts explicit zero-offset radix-only sources')
    else:
        p,target,left,right,lo,ro,_priority = source_point(payload)
    parent_specs = []
    if balanced_lift is not None:
        if mode != 'product':
            raise ValueError('balanced cell-parent lifting currently supports inverse relations only')
        p,left,right,parent_specs = balanced_cell_lift(payload,*balanced_lift)
        lo = ro = 0
    if unpin_parent and balanced_lift is None:
        raise ValueError('collective parent-cell replacement requires a verified balanced parent')
    available_parent_count = len(parent_specs)
    if unpin_parent:
        parent_specs = []
    width = len(left)+len(right)
    if not 2 <= p <= 128 or width > 16 or seconds <= 0 or maximum_steps < 1:
        raise ValueError('finite positive budget, modulus<=128, <=16 existing coordinates required')
    left_values = (side_residues(left,p)+lo) % p
    right_values = (side_residues(right,p)+ro) % p
    expected_output = {x*x % p for x in range(p)} if mode == 'square' else set(range(p))
    if set(map(int,left_values)) != set(range(p)) or not expected_output <= set(map(int,right_values)):
        raise ValueError('complete residue interfaces are required')
    words = np.arange(1 << width,dtype=np.uint64)
    x = left_values[(words & ((1 << len(left))-1)).astype(np.int64)]
    y = right_values[(words >> len(left)).astype(np.int64)]
    valid = x*x % p == y if mode == 'square' else x*y % p == target % p
    valid_words = np.flatnonzero(valid)
    groups = defaultdict(list)
    for compact,word in enumerate(valid_words):
        groups[int(x[word]),int(y[word])].append(compact)
    group_masks = sorted((sum(1 << index for index in group) for group in groups.values()),key=int.bit_count)
    universe = (1 << len(words))-1
    compact_universe = (1 << len(valid_words))-1
    valid_cube = packed_mask(valid)
    full_masks = variable_masks(width,words)
    compact_masks = variable_masks(width,valid_words)
    initial_full,initial_compact = universe,compact_universe
    cells = []
    for kind,indices,flips in parent_specs:
        compact = allowed_cell_mask(kind,indices,flips,compact_masks,compact_universe)
        full = allowed_cell_mask(kind,indices,flips,full_masks,universe)
        initial_compact &= compact
        initial_full &= full
        cells.append((kind,indices,flips,compact,full))
    if any(not (group & initial_compact) for group in group_masks):
        raise ValueError('lifted parent cells excluded an entire target semantic group')
    initial_invalid = initial_full & ~valid_cube & universe
    report = dict(format='cryptoqubo.compact-square-probe.v1',mode=mode,modulus=p,target=target,
        status='unknown',exhaustive=False,certificates=[],records=[],auxiliary_bits=0,
        scope='one fixed radix and a finite nonnegative relation-cell alphabet; no coefficient solver or DAG claim',
        technology_alphabet=['copy/inequality','NAE3','midpoint5','AND/OR with literal negations','three-input majority']
                            + (['full-adder sum/carry'] if full_adder else [])
                            + (['midpoint7'] if midpoint7 else []),
        variables=width,semantic_fibers=len(groups),raw_valid_words=len(valid_words),
        minimum_invalid_zero_states=int(initial_invalid.bit_count()),
        inherited_parent_cell_count=len(parent_specs),
        available_verified_parent_cell_count=available_parent_count,
        collective_parent_cell_replacement=unpin_parent,
        inherited_parent_semantic_coverage_verified=True,
        inherited_parent_zero_states=initial_full.bit_count())
    seen = {cell[4] for cell in cells}
    specs_count = 0
    build_deadline = started+seconds*.5
    completed = True
    for kind,indices,flips in cell_specs(width,full_adder,midpoint7):
        if time.monotonic() >= build_deadline:
            completed = False
            break
        specs_count += 1
        compact = allowed_cell_mask(kind,indices,flips,compact_masks,compact_universe)
        if any(not (group & compact & initial_compact) for group in group_masks):
            continue
        full = allowed_cell_mask(kind,indices,flips,full_masks,universe)
        if full in seen or not (initial_invalid & ~full):
            continue
        seen.add(full)
        cells.append((kind,indices,flips,compact,full))
    report.update(alphabet_specs_examined=specs_count,alphabet_enumeration_complete=completed,
        initially_group_compatible_cells=len(cells),new_group_compatible_cells=len(cells)-len(parent_specs),
        build_seconds=time.monotonic()-started)
    cells,locked_count,initial_full,quotient = pin_universal_cells(cells,len(parent_specs),initial_full,
        initial_compact,valid_cube,maximum_steps)
    report['universal_cell_quotient'] = quotient
    report['minimum_invalid_zero_states'] = (initial_full & ~valid_cube & universe).bit_count()
    common = initial_full
    for cell in cells:
        common &= cell[4]
    obstruction = common & ~valid_cube & universe
    report['invalid_words_no_enumerated_cell_can_exclude'] = obstruction.bit_count()
    if completed and obstruction:
        report['status'] = 'restricted_cell_alphabet_obstruction'
        report['obstruction_word'] = (obstruction & -obstruction).bit_length()-1
        report['seconds'] = time.monotonic()-started
        report['obstruction_scope'] = 'this nonnegative cell alphabet and fixed inherited chart only; not general QUBO infeasibility'
        return report
    rng = random.Random(seed)
    starts = 0
    history = []
    greedy_deadline = min(deadline,started+seconds*.3) if exact_cover or sat_cover else deadline
    best_chosen = list(range(locked_count))
    while time.monotonic() < greedy_deadline and cells and starts < 256:
        remaining_full,remaining_compact = initial_full,initial_compact
        chosen = list(range(locked_count))
        for step in range(maximum_steps+1):
            invalid = remaining_full & ~valid_cube & universe
            count = invalid.bit_count()
            if count < report['minimum_invalid_zero_states']:
                report['minimum_invalid_zero_states'] = count
                best_chosen = list(chosen)
                report['best_terms'] = [dict(kind=cells[index][0],indices=cells[index][1],flips=cells[index][2])
                                       for index in chosen]
            if not count:
                certificate = certify_cell_cover(p,target,left,right,lo,ro,cells,chosen,mode=mode)
                report.update(status='sat',certificates=[certificate],starts=starts+1,
                    seconds=time.monotonic()-started,history=history)
                return report
            if step == maximum_steps:
                break
            scored = []
            for index,(_kind,indices,_flips,compact,full) in enumerate(cells):
                if time.monotonic() >= greedy_deadline:
                    break
                killed = (invalid & ~full).bit_count()
                if not killed:
                    continue
                alive = remaining_compact & compact
                if any(not (group & alive) for group in group_masks):
                    continue
                scored.append((-killed,-alive.bit_count(),len(indices),index))
            if not scored or time.monotonic() >= greedy_deadline:
                break
            top = heapq.nsmallest(8,scored)
            score = top[0] if starts == 0 else top[rng.randrange(min(len(top),4))]
            index = score[-1]
            chosen.append(index)
            remaining_compact &= cells[index][3]
            remaining_full &= cells[index][4]
        history.append(dict(start=starts,cells=len(chosen),invalid_zero_states=(remaining_full & ~valid_cube & universe).bit_count(),
                            semantic_coverage_preserved=True,elapsed_seconds=time.monotonic()-started))
        starts += 1
        if len(chosen) == locked_count:
            report['stop_reason'] = 'no_nontrivial_compatible_cell_at_the_fixed_parent_root'
            break
    if (exact_cover or sat_cover) and time.monotonic() < deadline:
        if sat_cover:
            chosen,structural = sat_grouped_cell_cover(cells,locked_count,initial_full,initial_compact,
                valid_cube,group_masks,len(words),deadline,maximum_steps,best_chosen)
        else:
            chosen,structural = exact_grouped_cell_cover(cells,locked_count,initial_full,initial_compact,
                valid_cube,group_masks,len(words),deadline,maximum_steps,best_chosen,threads)
        report['structural_cell_cover'] = structural
        if chosen is not None:
            certificate = certify_cell_cover(p,target,left,right,lo,ro,cells,chosen,structural_solver=True,mode=mode)
            report.update(status='sat',certificates=[certificate],minimum_invalid_zero_states=0)
    report.update(starts=starts,history=history,seconds=time.monotonic()-started)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--input',type=Path)
    source.add_argument('--catalog-modulus',type=int)
    source.add_argument('--balanced-radix',type=int,nargs=2,metavar=('BASE','EXPONENT'),
                        help='coverage-checked balanced radix; no existing separator is assumed')
    parser.add_argument('--target',type=int,default=1,help='product target for --balanced-radix')
    parser.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    parser.add_argument('--square',action='store_true',help='reuse verified square radices, discarding all old auxiliary functions')
    parser.add_argument('--max-seconds',type=float,default=60)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--balanced-lift',type=int,nargs=2,metavar=('BASE','EXPONENT'),
                        help='retain verified smaller balanced parent cells, checking every target group before search')
    parser.add_argument('--full-adder-cells',action='store_true',help='also enumerate existing-port sum/carry relations')
    parser.add_argument('--midpoint7-cells',action='store_true',help='also enumerate seven-literal midpoint relations')
    parser.add_argument('--unpin-parent-cells',action='store_true',help='replace inherited cells collectively at the same radix')
    parser.add_argument('--exact-cell-cover',action='store_true',help='LP-first structural cell selection after a short greedy seed')
    parser.add_argument('--sat-cell-cover',action='store_true',help='native Boolean clause selection; no coefficient solver')
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if not np.isfinite(args.max_seconds) or args.max_seconds <= 0 or not 1 <= args.threads <= 4:
        parser.error('finite positive wall budget required')
    if args.input:
        payload = json.loads(args.input.read_text())
    elif args.catalog_modulus is not None:
        payload = catalog_source(args.catalog_modulus,args.cache,'square' if args.square else 'product')
    else:
        base,exponent = args.balanced_radix
        basis = balanced_prime_power_basis(base,exponent)
        payload = dict(status='radix_only',mode='square' if args.square else 'product',modulus=base**exponent,
            target=-1 if args.square else args.target,left_basis=basis,right_basis=basis)
    report = synthesize(payload,args.max_seconds,args.seed,balanced_lift=args.balanced_lift,
                        full_adder=args.full_adder_cells,midpoint7=args.midpoint7_cells,
                        unpin_parent=args.unpin_parent_cells,exact_cover=args.exact_cell_cover,threads=args.threads,
                        sat_cover=args.sat_cell_cover)
    report['source'] = (str(args.input) if args.input else f'catalog:{args.catalog_modulus},mode={payload.get("mode","product")}'
                        if args.catalog_modulus is not None else f'balanced-radix:{args.balanced_radix},target={payload["target"]}')
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()

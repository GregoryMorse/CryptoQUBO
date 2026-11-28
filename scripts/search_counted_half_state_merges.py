"""Feasibility-first parity projections of the CURRENT 4096 source chart.

Equal half-modulus left states can be replaced by their parity arithmetically.
Quadratic separability does not follow.  Search on the COPY-contracted core:
an exact infeasibility certificate there also excludes a disjoint polynomial
retaining the projected teacher, by restricting its COPY ports to equality.
It says nothing about other teachers, radix charts, or uniform families.
"""
from __future__ import annotations

import argparse
from itertools import combinations, product, permutations
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.search_routed_copy_inverse_leaf import geometry, rows, HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates
from scripts.certify_supported_offset_obstruction import integer_obstruction
from sat_qubo.shared_inverse_leaf import restrict_coefficients, verify_shared_leaf, metrics


def contracted_case(source=None):
    """Restrict counted COPY pairs to equality and offset digits to one.

This is a necessary slice, NOT a way to omit ports from published counts.
The three free high coordinates are restored before a positive audit.
"""
    old = geometry(4096, source=source, frontier=True)
    n = old['left_active']
    aliases = [(i, 0, 1) for i in range(n)] + [None] * (old['width']-n)
    for a, b in old['copy_pairs']:
        aliases[b] = (a, 0, 1)
    if any(v is None for v in aliases):
        raise AssertionError('every removed coordinate must be an explicit COPY')
    def decoder(name):
        result = [0]*n
        for value, (axis, _, _) in zip(old[name+'_weights'], aliases):
            result[axis] = (result[axis]+value) % old['modulus']
        return tuple(result)
    selected = tuple(sorted({w & ((1 << n)-1) for w in old['selected']}))
    case = dict(modulus=4096, width=n, left_weights=decoder('left'), right_weights=decoder('right'),
                left_offset=old['left_offset'], right_offset=old['right_offset'], selected=selected,
                seed=restrict_coefficients(old['seed'], tuple(aliases), n), parent=old)
    _, F, b = rows(case, selected)
    if np.any(b) or np.any(F.astype(np.int64) @ np.asarray(case['seed'], dtype=np.int64)):
        raise AssertionError('COPY restriction changed source witnesses')
    return case


def parity_case(base, merged):
    merged = tuple(merged)
    n = base['width']; m = base['modulus']
    if (len(merged) not in (2, 3) or len(set(merged)) != len(merged)
            or any(type(i) is not int or not 0 <= i < n for i in merged)
            or any((base['left_weights'][i], base['right_weights'][i]) != (m//2, 0)
                   for i in merged)):
        raise ValueError('two or three distinct left-only half-modulus states required')
    merged = tuple(sorted(merged))
    kept = tuple(i for i in range(n) if i not in merged)
    def pack(word):
        return (sum(((word >> i) & 1) << j for j, i in enumerate(kept))
                | ((sum((word >> i) & 1 for i in merged) % 2) << len(kept)))
    selected = tuple(sorted({pack(w) for w in base['selected']}))
    if len(selected) != len(base['selected']):
        raise AssertionError('projection merged different unit-prefix witnesses')
    child = dict(base, width=len(kept)+1,
                 left_weights=tuple(base['left_weights'][i] for i in kept)+(m//2,),
                 right_weights=tuple(base['right_weights'][i] for i in kept)+(0,),
                 selected=selected, merged_axes=merged, kept_axes=kept)
    child.pop('seed')  # Restriction is not a complete projected zero certificate.
    if np.any(rows(child, selected)[2]):
        raise AssertionError('parity projection changed modular inverse truth')
    return child


def quarter_window_cases(base, output_digits, *, affine_phase=0):
    """Uniform residue-code replacements of the six-state Z/4 window.

The six old weights are (1,3,3,2,2,2)*1024. Choose a SINGLE codeword
for each of the four sums, shared across all 256 source prefixes. This is
a small explicit constructor grammar, not an all-representative search.
Quotient only permutations of equal new decoder weights; no feasible
uniform code in this grammar is discarded by a numerical heuristic.
"""
    digits=tuple(output_digits); axes=(11,13,15,16,17,18); unit=1024
    if (not 2 <= len(digits) <= 4 or any(type(w) is not int or w not in (1,2) for w in digits)
            or tuple(sorted(digits)) != digits or type(affine_phase) is not int or not 0 <= affine_phase < 4):
        raise ValueError('two to four normalized quarter digits and an exact phase0..3 required')
    expected=(1,3,3,2,2,2)
    if any((base['left_weights'][i], base['right_weights'][i]) != (unit*w, 0)
           for i,w in zip(axes, expected)):
        raise ValueError('source quarter-window weights changed')
    kept=tuple(i for i in range(base['width']) if i not in axes)
    codes=tuple(tuple(w for w in range(1 << len(digits))
                      if (affine_phase+sum(v*(w >> i & 1) for i,v in enumerate(digits))) % 4 == residue)
                for residue in range(4))
    if not all(codes):
        raise ValueError('output decoder does not cover the quarter-state group')
    symmetries=tuple(p for p in permutations(range(len(digits)))
                     if all(digits[i]==digits[p[i]] for i in range(len(digits))))
    def permute(word, p):
        return sum((word >> i & 1) << p[i] for i in range(len(digits)))
    seen=set()
    for code in product(*codes):
        key=min(tuple(permute(w,p) for w in code) for p in symmetries)
        if key in seen:
            continue
        seen.add(key)
        selected=[]
        for word in base['selected']:
            residue=sum(v*(word >> i & 1) for i,v in zip(axes, expected)) % 4
            selected.append(sum((word >> i & 1) << j for j,i in enumerate(kept))
                            | (code[residue] << len(kept)))
        child=dict(base, width=len(kept)+len(digits), kept_axes=kept, merged_axes=axes,
                   left_offset=(base['left_offset']+unit*affine_phase) % base['modulus'],
                   left_weights=tuple(base['left_weights'][i] for i in kept)+tuple(unit*w for w in digits),
                   right_weights=tuple(base['right_weights'][i] for i in kept)+(0,)*len(digits),
                   selected=tuple(sorted(selected)), quarter_code=tuple(code), quarter_output_digits=digits,
                   quarter_affine_phase=affine_phase)
        child.pop('seed')
        if len(set(selected)) != len(base['selected']) or np.any(rows(child, selected)[2]):
            raise AssertionError('quarter code changed unit-prefix coverage or truth')
        yield child


def normalized_quarter_grammar():
    """All nonzero Z/4 output weights at widths2..4, up to bit complementation.

Replace each weight3 by weight1 through t=1-z, adding3 to the affine phase;
weight2 is unchanged under negation. Sorting outputs is a permutation.
Thus normalized digits1/2 plus ALLfour phases cover every nonzero quarter
weight list of these widths. A decoder must cover allfour residue classes.
This is only a finite window grammar, not all modular inverse encodings.
"""
    for width in (2,3,4):
        for ones in range(width,0,-1):
            digits=(1,)*ones+(2,)*(width-ones)
            if {sum(w*(word >> i & 1) for i,w in enumerate(digits)) % 4 for word in range(1 << width)} != set(range(4)):
                continue
            for phase in range(4):
                yield digits,phase


def contextual_quarter_cases(base, control):
    """All three-output Z/4 codes conditioned on one retained native bit.

Only retained coordinates may be controls; removed states are NOT hidden
inputs. The control already exists, so each case still has 33 counted
disjoint ports. All 256 code tables are quotiented by the two identical
quarter-output permutations, giving 128 tables per control.
"""
    prototype=next(quarter_window_cases(base,(1,1,2)))
    kept=prototype['kept_axes']; axes=prototype['merged_axes']; digits=(1,1,2)
    if type(control) is not int or control not in kept:
        raise ValueError('context must be a retained, already counted native coordinate')
    codes=tuple(tuple(w for w in range(8) if sum(v*(w >> i & 1) for i,v in enumerate(digits)) % 4 == r)
                for r in range(4))
    def swap(word):
        return (word & 4)|((word & 1) << 1)|((word & 2) >> 1)
    for code in product(*(codes[r] for r in range(4) for _ in range(2))):
        if code > tuple(swap(w) for w in code):
            continue
        selected=[]
        for word in base['selected']:
            residue=sum((base['left_weights'][i]//1024)*(word >> i & 1) for i in axes) % 4
            selected.append(sum((word >> i & 1) << j for j,i in enumerate(kept))
                            | (code[2*residue+(word >> control & 1)] << len(kept)))
        child=dict(prototype, selected=tuple(sorted(selected)), quarter_code=tuple(code),
                   quarter_context_source_axis=control, quarter_context_child_axis=kept.index(control))
        if len(set(selected)) != 256 or np.any(rows(child, selected)[2]):
            raise AssertionError('contextual code changed modular truth or prefix coverage')
        yield child


def quarter_code_fibers(base, digits, *, affine_phase=0):
    """All output codes for each retained-state/input prefix, independently.

No uniform code table or Boolean context is assumed. The original states
OUTSIDE the six-state window remain fixed per source prefix. Search
selectors are not emitted QUBO variables.
"""
    prototype=next(quarter_window_cases(base,digits,affine_phase=affine_phase))
    prototype.pop('quarter_code')  # ANY representatives do not follow that provisional uniform table.
    prototype['representative_rule']='ANY_per_retained_source_prefix'
    kept=prototype['kept_axes'];axes=prototype['merged_axes'];groups=[]
    for word in base['selected']:
        residue=sum((base['left_weights'][i]//1024)*(word >> i & 1) for i in axes) % 4
        prefix=sum((word >> i & 1) << j for j,i in enumerate(kept))
        group=tuple(prefix|(code << len(kept)) for code in range(1 << len(digits))
                    if (affine_phase+sum(w*(code >> i & 1) for i,w in enumerate(digits))) % 4==residue)
        if not group:
            raise AssertionError('one or more unit-prefix arithmetic fibers disappeared')
        groups.append(group)
    pool=tuple(w for g in groups for w in g)
    if len(set(pool)) != len(pool) or np.any(rows(prototype,pool)[2]):
        raise AssertionError('output code fibers overlap or contain an invalid modular pair')
    return prototype,tuple(groups)


def complete_arithmetic_fibers(case):
    """Release ALL left-state representatives at the fixed small decoder.

No outside-window state truth table is retained. Enumerate scalar residues
only (never an exponential feature matrix), and group every valid word by
its low odd R prefix. The fixed R decoder has one assignment per prefix;
the three independently restored high digits complete all unit pairs.
"""
    n=case['width'];m=case['modulus'];period=m//8
    if m != 4096 or not 1 <= n <= 18:
        raise ValueError('finite complete4096 arithmetic-fiber guard exceeded')
    words=np.arange(1 << n,dtype=np.int64);values=[]
    for side in ('left','right'):
        value=np.full(len(words),case[side+'_offset'],dtype=np.int64)
        for i,weight in enumerate(case[side+'_weights']):
            if weight:value+=weight*((words >> i)&1)
        values.append(value % m)
    legal=values[0]*values[1] % m==1;pool=words[legal];labels=values[1][legal] % period
    groups=tuple(tuple(map(int,pool[labels==r])) for r in range(1,period,2))
    if not all(groups) or sum(map(len,groups)) != len(pool) or len(pool)>4096:
        raise ValueError('complete bounded odd-prefix fibers required')
    if not set(case['selected']).issubset(set(map(int,pool))):
        raise AssertionError('source representatives disappeared from full arithmetic fibers')
    return groups


def recover_farkas(case, words, F, b, Z, dual, dualZ, *, deadline=None):
    """Floating ray proposes integers; exact zero moments and positive RHS decide."""
    # Reuse the already regression-tested rational-ray reconstruction. Its
    # single matrix has explicit extra zero-bound rows for the teacher, so
    # source indices and arithmetic bounds cannot silently get misaligned.
    from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
    joined=np.vstack((F,Z)).astype(np.int64)
    bounds=np.concatenate((b,np.zeros(len(Z),dtype=np.int64)))
    chosen=np.arange(len(F),len(joined),dtype=np.int64)
    ray=recover_farkas_conflict(joined,bounds,joined,chosen,
                               np.concatenate((dual,np.zeros(len(Z)))),dualZ)
    if ray is not None:
        combined_words=tuple(words)+tuple(case['selected'])
        proof=dict(inequality_word_weights=[(int(combined_words[i]),int(v))
                                           for i,v in zip(ray['gap_rows'],ray['gap_weights'])],
                   zero_word_weights=[(int(combined_words[i]),int(v))
                                      for i,v in zip(ray['zero_rows'],ray['zero_weights'])],
                   positive_rhs=ray['strict_integer_contradiction'],zero_weighted_moments=True,
                   recovery_method='rational_ray_then_exact_integer_replay')
        replay_farkas(case,proof)
        return proof
    for sign in (1, -1):
        for scale in range(1, 4097):
            if scale % 32 == 0 and deadline is not None and time.monotonic() >= deadline:
                return None
            lam = np.rint(sign*scale*dual).astype(np.int64)
            mu = np.rint(sign*scale*dualZ).astype(np.int64)
            if np.any(lam < 0):
                continue
            li=np.flatnonzero(lam); zi=np.flatnonzero(mu)
            proof = integer_obstruction(F[li], b[li], Z[zi], lam[li], mu[zi])
            if proof['rhs'] > 0 and not proof['weighted_coefficient_l1']:
                return dict(inequality_word_weights=[(int(w), int(v)) for w, v in zip(words, lam) if v],
                            zero_word_weights=[(int(w), int(v)) for w, v in zip(case['selected'], mu) if v],
                            positive_rhs=proof['rhs'], zero_weighted_moments=True,
                            proposal_scale=scale, proposal_sign=sign)
    return None


def replay_farkas(case, proof, *, positive_words=()):
    """Scalar Boolean monomials and decoder arithmetic, independent of rows()."""
    n = case['width']; width = n*(n+1)//2+1
    moments = [0]*width; rhs = 0
    teacher = set(case['selected']);positive=set(positive_words)
    if any(type(w) is not int or not 0<=w<1<<n for w in positive):raise ValueError('bounded exact positive context required')
    if not set(proof.get('extra_positive_word_context',()))<=positive:
        raise ValueError('proof requires an explicitly supplied positive-energy context')
    for group, equality in ((proof['inequality_word_weights'], False), (proof['zero_word_weights'], True)):
        for word, weight in group:
            if type(word) is not int or not 0 <= word < 1 << n or type(weight) is not int:
                raise ValueError('exact bounded word and integer weight required')
            if equality and word not in teacher:
                raise ValueError('zero row is not a projected source witness')
            if not equality and weight < 0:
                raise ValueError('negative inequality multiplier')
            bits = [word >> i & 1 for i in range(n)]
            values = [(case[name+'_offset'] + sum(a*b for a, b in zip(case[name+'_weights'], bits)))
                      % case['modulus'] for name in ('left', 'right')]
            arithmetic_bound = int(values[0]*values[1] % case['modulus'] != 1)
            bound = int(arithmetic_bound or word in positive)
            if equality and arithmetic_bound:
                raise ValueError('projected teacher row is arithmetically invalid')
            if not equality:
                rhs += weight*bound
            features = bits+[bits[i]*bits[j] for i, j in combinations(range(n), 2)]+[1]
            moments = [a+weight*b for a, b in zip(moments, features)]
    if any(moments) or rhs <= 0 or rhs != proof['positive_rhs']:
        raise ValueError('integer weighted rows do not prove infeasibility')
    result=dict(status='exact_infeasibility_replayed', rhs=rhs, all_quadratic_moments_zero=True,
                fixed_projected_teacher_only=True, coefficient_cap_used=False)
    if positive:result.update(extra_positive_word_context=sorted(positive),ONLY_with_declared_positive_context=True)
    return result


def find_parity_cube_obstruction(case, maximum_triples=250000,*,maximum_width=22,origins=None,require_all_invalid=True,positive_words=()):
    """Look for a real quadratic obstruction, not the stronger Sidon proxy.

Four required zeros form the even vertices of a three-dimensional cube
    whose directions have DISJOINT native coordinate supports. If the four
    odd vertices include an arithmetic-invalid word, every quadratic has
    equal sums on the two parity classes, contradicting nonnegativity plus
    the positive invalid gap. The historical all-four-invalid search remains
    the default for reproducibility; require_all_invalid=False is stronger.
An arbitrary affine/Sidon collision alone is deliberately NOT sufficient.
    Memory is bounded by a 2^maximum_width-byte mask and a1024^2 pair list.
    Width25 is explicit opt-in under external bounded-memory execution.
"""
    n=case['width']; selected=tuple(case['selected']); m=case['modulus']
    if maximum_width not in (22,25) or not 1 <= n <= maximum_width or not 1 <= len(selected) <= 1024 or not 1 <= maximum_triples <= 5000000:
        raise ValueError('finite native-cube obstruction limits required')
    if (type(m) is not int or not 2 <= m <= 1 << 20 or
            any(type(case[side+'_offset']) is not int or not 0 <= case[side+'_offset'] < m or
                len(case[side+'_weights']) != n or
                any(type(w) is not int or not 0 <= w < m for w in case[side+'_weights'])
                for side in ('left','right'))):
        raise ValueError('bounded canonical integer residue decoders required')
    if len(set(selected)) != len(selected) or any(type(w) is not int or not 0 <= w < 1 << n for w in selected):
        raise ValueError('distinct bounded exact teacher words required')
    positive=tuple(sorted(set(positive_words)))
    if any(type(w) is not int or not 0<=w<1<<n for w in positive) or set(positive)&set(selected):
        raise ValueError('bounded positive-energy context must be disjoint from required zeros')
    search_origins=selected if origins is None else tuple(origins)
    if len(set(search_origins))!=len(search_origins) or any(type(w) is not int or w not in selected for w in search_origins):
        raise ValueError('distinct required-zero origins must belong to the chart')
    teacher=np.zeros(1 << n, dtype=bool); teacher[list(selected)]=True
    checked=0
    for origin in search_origins:
        others=np.asarray([w for w in selected if w != origin], dtype=np.int64)
        ai,bi=np.triu_indices(len(others),1)
        remaining=maximum_triples-checked
        if remaining <= 0:
            break
        ai=ai[:remaining]; bi=bi[:remaining]; checked+=len(ai)
        d1=others[ai]^origin; d2=others[bi]^origin
        a=d1 & d2; b=d1 & ~d2; c=d2 & ~d1
        fourth=origin^d1^d2
        keep=(a != 0)&(b != 0)&(c != 0)&teacher[fourth]
        a=a[keep]; b=b[keep]; c=c[keep]
        if not len(a):
            continue
        odd=np.column_stack((origin^a, origin^b, origin^c, origin^a^b^c))
        values=[]
        for side in ('left','right'):
            value=np.full(odd.shape, case[side+'_offset'], dtype=np.int64)
            for i,weight in enumerate(case[side+'_weights']):
                if weight:
                    value+=weight*((odd >> i)&1)
            values.append(value % m)
        invalid=values[0]*values[1] % m != 1
        if positive:invalid|=np.isin(odd,positive)
        matches=np.flatnonzero(np.all(invalid,axis=1) if require_all_invalid else np.any(invalid,axis=1))
        if len(matches):
            j=int(matches[0]); directions=tuple(int(v[j]) for v in (a,b,c))
            even=(origin, origin^directions[0]^directions[1], origin^directions[0]^directions[2],
                  origin^directions[1]^directions[2])
            proof=dict(inequality_word_weights=[(int(w),1) for w in odd[j]],
                       zero_word_weights=[(int(w),-1) for w in even], positive_rhs=int(np.count_nonzero(invalid[j])),
                       zero_weighted_moments=True, solver_used=False,
                       native_cube_origin=origin, native_cube_disjoint_directions=directions,
                       varying_coordinate_blocks=tuple(tuple(i for i in range(n) if d >> i & 1) for d in directions),
                       teacher_triples_examined=checked,require_all_invalid_vertices=bool(require_all_invalid))
            if positive:proof['extra_positive_word_context']=sorted(set(map(int,odd[j]))&set(positive))
            proof['independent_replay']=replay_farkas(case, proof,positive_words=positive)
            return proof
    return None


def restore_shared(case, q):
    """Restore all three high digits; a full independent cube audit is required."""
    high = case['parent']['free_right_weights']; m = case['modulus']; n = case['width']
    leaf = dict(modulus=m, target=1, variables=n+3, auxiliary_bits=0,
                left_offset=case['left_offset'], right_offset=case['right_offset'],
                left_weights=case['left_weights']+tuple((-w) % m for w in high),
                right_weights=case['right_weights']+tuple(high),
                coefficients=restrict_coefficients(tuple(q), tuple((i, 0, 1) for i in range(n)), n+3),
                interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
                replaced_state_axes=case['merged_axes'], uniform_linear_recurrence_proved=False)
    if 'quarter_output_digits' in case:
        leaf.update(quarter_output_digits=case['quarter_output_digits'],
                    quarter_affine_phase=case.get('quarter_affine_phase',0))
        if 'quarter_code' in case:
            leaf['quarter_code']=case['quarter_code']
        if 'quarter_context_source_axis' in case:
            leaf.update(quarter_context_source_axis=case['quarter_context_source_axis'],
                        quarter_context_child_axis=case['quarter_context_child_axis'])
    if 'representative_rule' in case:
        leaf['representative_rule']=case['representative_rule']
    if 'eighth_output_digits' in case:
        leaf.update(eighth_output_digits=case['eighth_output_digits'],
                    eighth_affine_phase=case['eighth_affine_phase'],state_group_order=8)
    if 'state_chart_folding' in case:
        leaf.update(state_chart_folding=case['state_chart_folding'],
                    proposal_eighth_output_digits=case.get('proposal_eighth_output_digits'),
                    proposal_eighth_affine_phase=case.get('proposal_eighth_affine_phase'),state_group_order=8)
    return leaf


def search(case, seconds, *, exact_ray_kernel=False):
    started = time.monotonic(); deadline = started+seconds
    n = case['width']; master = set(case['selected'])
    master.update(w ^ (1 << i) for w in case['selected'] for i in range(n))
    master.update(map(int, np.random.default_rng(429).choice(1 << n, min(512,1 << n), replace=False)))
    _, Z, _ = rows(case, case['selected']); oracle = HalfCubeOracle(case)
    result = dict(merged_axes=case['merged_axes'], core_variables=n,
                  target_disjoint_variables=(2+2*len(case['parent']['free_right_weights'])+
                                             sum(bool(w) for w in case['left_weights'])+
                                             sum(bool(w) for w in case['right_weights'])),
                  projected_teacher_size=len(case['selected']), stages=[], exact_proof=None,
                  required_zero_words=case['selected'],verified_shared_leaf=None,
                  all_transversals_excluded=False)
    if 'quarter_code' in case:
        result.update(quarter_code=case['quarter_code'], quarter_output_digits=case['quarter_output_digits'],
                      quarter_affine_phase=case.get('quarter_affine_phase',0))
    direct=find_parity_cube_obstruction(case)
    if direct is not None:
        result.update(exact_proof=direct, status='exact_fixed_teacher_infeasible',
                      seconds=time.monotonic()-started, LP_solver_started=False)
        return result
    import gurobipy as gp
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model('current4096_projected_teacher_feasibility_first', env=env) as model:
            model.Params.Threads=1; model.Params.SoftMemLimit=.6; model.Params.Method=1
            model.Params.InfUnbdInfo=1; model.Params.DualReductions=0
            model.Params.FeasibilityTol=1e-9; model.Params.OptimalityTol=1e-9
            q = model.addMVar(n*(n+1)//2+1, lb=-gp.GRB.INFINITY)
            words = sorted(master); _, F, b = rows(case, words)
            inequalities = [model.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, b.astype(float))]
            equalities = model.addMConstr(Z.astype(float), q, gp.GRB.EQUAL, np.zeros(len(Z)))
            radius = None; envelope = ()
            for iteration in range(45):
                if time.monotonic() >= deadline:
                    break
                model.Params.TimeLimit = min(8., max(.01, deadline-time.monotonic()))
                model.optimize()
                stage = dict(iteration=iteration, status=int(model.Status), master_rows=len(words),
                             numeric_solutions=int(model.SolCount), solver_seconds=float(model.Runtime))
                result['stages'].append(stage)
                if model.Status == gp.GRB.INFEASIBLE:
                    # Discard the norm envelope before extracting a ray. The
                    # exact proof must involve only arithmetic and teacher rows.
                    if radius is not None:
                        model.remove(list(envelope)); model.remove(radius)
                        model.setObjective(0); model.update(); radius=None
                        model.Params.TimeLimit=min(8., max(.01, deadline-time.monotonic()))
                        model.optimize()
                        stage['unbounded_confirmation_status']=int(model.Status)
                        if model.Status != gp.GRB.INFEASIBLE:
                            break
                    dual = np.concatenate([np.asarray(c.FarkasDual) for c in inequalities])
                    proof = recover_farkas(case, words, F, b, Z, dual,
                                           np.asarray(equalities.FarkasDual), deadline=deadline)
                    if proof is not None:
                        proof['independent_replay'] = replay_farkas(case, proof)
                        result['exact_proof'] = proof
                    else:
                        # Durable sparse proposal, NOT an integer certificate.
                        # Keep words, signs, and teacher identities for exact
                        # support-kernel recovery without rerunning the search.
                        zd=np.asarray(equalities.FarkasDual)
                        result['unrecovered_numeric_Farkas_ray']=dict(
                            inequality_word_duals=[(int(w),float(v)) for w,v in zip(words,dual) if v!=0],
                            zero_word_duals=[(int(w),float(v)) for w,v in zip(case['selected'],zd) if v!=0],
                            exact_infeasibility_certified=False)
                        if exact_ray_kernel and deadline-time.monotonic()>.25:
                            from scripts.recover_quarter_farkas_kernel import recover
                            point,attempts=recover(case,result['unrecovered_numeric_Farkas_ray'])
                            result['exact_kernel_recovery_attempts']=attempts
                            if point is not None:
                                result['exact_proof']=point
                                result['numeric_Farkas_ray_proposal']=result.pop('unrecovered_numeric_Farkas_ray')
                    break
                if not model.SolCount:
                    break
                point = q.X.copy()
                if radius is None:
                    # Use a norm objective only AFTER the unrestricted finite master is feasible.
                    radius = model.addVar(lb=0)
                    envelope = (model.addConstr(q <= radius), model.addConstr(q >= -radius))
                    model.setObjective(radius, gp.GRB.MINIMIZE)
                    # Remove these constraints before certifying any later infeasibility.
                    model.update()
                    continue
                bad, audit = oracle.scan(point, deadline=deadline)
                if bad is None:
                    break
                if not bad:
                    stage['numeric_complete_cube'] = True
                    result['numeric_complete_cube_point_NOT_integer_certificate']=tuple(map(float,point))
                    result['complete_numeric_cube_audit_NOT_integer_certificate']=audit
                    for trial in common_denominator_candidates(point, Z, maximum=16384, denominator_limit=64):
                        bad_integer, exact = oracle.scan(trial, exact=True, deadline=deadline)
                        if bad_integer is None:
                            break
                        if not bad_integer:
                            leaf = restore_shared(case, tuple(map(int, trial)))
                            try:
                                leaf['verification'] = verify_shared_leaf(leaf, deadline=deadline)
                            except TimeoutError:
                                stage['positive_audit_unfinished'] = True
                                break
                            leaf['metrics'] = metrics(leaf)
                            result['verified_shared_leaf'] = leaf
                            break
                    break
                novel = sorted(set(bad)-set(words))
                if not novel:
                    break
                _, extraF, extrab = rows(case, novel)
                inequalities.append(model.addMConstr(extraF.astype(float), q, gp.GRB.GREATER_EQUAL, extrab.astype(float)))
                words.extend(novel); F=np.vstack((F, extraF)); b=np.concatenate((b, extrab))
                # An unrestricted q always has a finite feasible radius. If no
                # q exists, recover its ray in a clean unbounded model instead.
    result['seconds'] = time.monotonic()-started
    result['status'] = ('verified_smaller_shared_leaf' if result['verified_shared_leaf'] else
                        'exact_fixed_teacher_infeasible' if result['exact_proof'] else 'unresolved')
    return result


def run(output, seconds=40, quarter_digits=None, total_seconds=150):
    if not 2 <= seconds <= 90:
        raise ValueError('finite per-projection deadline required')
    if not 2 <= total_seconds <= 160:
        raise ValueError('finite total window deadline required')
    base = contracted_case(); half=base['modulus']//2
    top = tuple(i for i in range(base['width'])
                if (base['left_weights'][i], base['right_weights'][i]) == (half, 0))
    if top != (16, 17, 18):
        raise ValueError('current source chart changed; inspect new geometry before rerunning')
    records = []; started=time.monotonic()
    if quarter_digits is not None:
        cases=list(quarter_window_cases(base, quarter_digits))
        for index,case in enumerate(cases):
            remaining=total_seconds-(time.monotonic()-started)
            if remaining < .1:
                break
            result=search(case, min(seconds, remaining))
            records.append(result)
            atomic_json(output, dict(format='cryptoqubo.current4096-quarter-state-projections.v1',
                                     records=records, proposed_uniform_codes=len(cases),
                                     source=base['parent']['source'], public_catalog_mutated=False,
                                     uniform_linear_recurrence_proved=False))
            print(dict(index=index, target_variables=result['target_disjoint_variables'],
                       code=case['quarter_code'], status=result['status'], seconds=result['seconds']), flush=True)
            if result['verified_shared_leaf']:
                break
        return records
    for size in (2, 3):
        for group in combinations(top, size):
            result = search(parity_case(base, group), seconds)
            records.append(result)
            atomic_json(output, dict(format='cryptoqubo.current4096-half-state-projections.v1', records=records,
                                     source=base['parent']['source'], public_catalog_mutated=False,
                                     uniform_linear_recurrence_proved=False))
            print(dict(merged_axes=group, status=result['status'], seconds=result['seconds']), flush=True)
    return records


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--seconds', type=float, default=40)
    p.add_argument('--quarter-digits', choices=('1,2','1,1,2','1,1,2,2'))
    p.add_argument('--total-seconds', type=float, default=150)
    a=p.parse_args(); run(a.output, a.seconds,
                         tuple(map(int,a.quarter_digits.split(','))) if a.quarter_digits else None,
                         a.total_seconds)

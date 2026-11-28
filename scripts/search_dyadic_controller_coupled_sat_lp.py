"""Release controller-energy restrictions without adding physical states.

Same 512 decoder and repeated (-64+512*d,64) digit, but use all thirteen
energy coordinates and all8192 affine high phases. Retain only the exact256
domain. One representative per actual input unit is sufficient. Shared XOR
prefixes are SEARCH variables, never additional physical QUBO variables.
This is a finite14-variable architecture, not a uniform linear recurrence.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_released_top_pair_lift import released_domain
from scripts.probe_dyadic_repeated_input_lift import make_case,required
from scripts.probe_dyadic_projected_top_pair_lift import expand_phase,expand_polynomial
from scripts.refine_dyadic_partial_zero_faces import validate_seed
from scripts.probe_dyadic_one_state_chart_lift import restore_parent_penalty
from scripts.polish_streaming_fixed_leaf import common_denominator_candidates,atomic_json
from scripts.search_dyadic_joint_phase_sat_lp import run,verify_joint_report,balanced_phase_order
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,restrict_coefficients,verify_shared_leaf,metrics


def make_full_case(parent,d=1,control=False,*,digit_multiplier=1):
    if d not in (0,1):raise ValueError('Boolean new-digit high lift required')
    if type(digit_multiplier) is not int or digit_multiplier not in range(1,16,2) or (control and digit_multiplier!=1):
        raise ValueError('odd digit multiplier1..15, unchanged positive control required')
    full=released_domain(parent,2 if control else 1);g=full['g'];m=g['modulus']
    additions=((m,0),(m,0)) if control else (((-digit_multiplier*(m//8)+m*d)%(2*m),(digit_multiplier*(m//8))%(2*m)),)
    bits=g['phase_matrix'][:,1:].astype(np.int64)
    x=g['output_offset']+bits @ np.asarray(g['output_weights'],dtype=np.int64)
    y=g['input_offset']+bits @ np.asarray(g['input_weights'],dtype=np.int64)
    patterns=np.arange(1<<g['states'],dtype=np.uint64)
    new_bits=((patterns[:,None] >> np.arange(g['states'],dtype=np.uint64))&1).astype(np.int64)
    dx=new_bits @ np.asarray([p[0] for p in additions],dtype=np.int64)
    dy=new_bits @ np.asarray([p[1] for p in additions],dtype=np.int64)
    product=(x[:,None]+dx)*(y[:,None]+dy)
    if np.any((product-1)%m):raise AssertionError('digit does not preserve the lower inverse congruence')
    transition=((((product-1)//m)%2) ^ g['carry'][:,None]).astype(np.int8).reshape(-1)
    inputs=((y[:,None]+dy)%m).reshape(-1)
    groups={a:np.flatnonzero(inputs==a) for a in range(1,m,2)}
    if any(not len(rows) for rows in groups.values()):raise AssertionError('actual unit coverage absent')
    # This exact test prevents the retained domain from hiding valid children.
    words=np.arange(1<<g['old'],dtype=np.uint64)
    old_bits=((words[:,None] >> np.arange(g['old'],dtype=np.uint64))&1).astype(np.int64)
    ax=g['output_offset']+old_bits @ np.asarray(g['output_weights'])
    ay=g['input_offset']+old_bits @ np.asarray(g['input_weights'])
    for constant in (0,1):
        valid=((ax[:,None]+dx+m*constant)*(ay[:,None]+dy)-1)%(2*m)==0
        if np.any(valid & ~g['parent_valid'][:,None]):raise AssertionError('old domain excludes a child witness')
    return dict(g=g,parent=parent,d=d,control=control,additions=additions,transition=transition,groups=groups,
        repeated_digit_multiplier=digit_multiplier,
        case=dict(full=full,reduced=dict(invalid_matrix=full['invalid_matrix']),physical_variables=g['core']+1),
        search_architecture='full_controller_energy',shared_XOR_prefixes=True,
        scope=f'same512 decoders; repeated{digit_multiplier*(m//8)} input digit; ALL8192 affine phases; retained256 domain; arbitrary quadratic controller interactions; ANY actual unit coverage')


def embed_numeric_projection(projection,values):
    """Preserve real coefficients: the integer-polynomial helper truncates floats."""
    width=projection['reduced']['g']['matrix'].shape[1]
    values=np.asarray(values,dtype=float)
    if values.shape!=(width,) or not np.all(np.isfinite(values)):
        raise ValueError('finite aligned real polynomial required')
    basis=np.eye(width,dtype=np.int64)
    embedding=np.asarray([expand_polynomial(projection,row) for row in basis],dtype=float)
    return values @ embedding


def full_seed(case,source):
    projected=make_case(case['parent'],case['d'],case['control'])
    q,phase,_,_,_,_=validate_seed(projected,source)
    q=embed_numeric_projection(projected['case'],q)
    phase=expand_phase(projected['case'],phase);g=case['g'];rhs=required(case,phase)
    energy=g['matrix'].astype(float) @ q
    invalid=case['case']['reduced']['invalid_matrix'].astype(float) @ q
    if np.any(energy<rhs-1e-7) or np.any(invalid<1-1e-7):raise ValueError('projected seed does not embed in full cone')
    groups=[rows[rhs[rows]==0] for rows in case['groups'].values()]
    if any(not len(rows) for rows in groups):raise ValueError('seed has missing actual unit group')
    selected=np.asarray([rows[np.argmin(energy[rows])] for rows in groups],dtype=np.int64)
    return q,phase,rhs,groups,selected,energy[selected]<=1e-7


def full_decoder(case,phase):
    g=case['g'];m=g['modulus']
    if len(phase)!=g['old']+1 or any(v not in (0,1) for v in phase):raise ValueError('aligned Boolean phase required')
    return dict(modulus=2*m,target=1,variables=g['core']+1,auxiliary_bits=0,
        left_offset=(g['output_offset']+m*phase[0])%(2*m),right_offset=g['input_offset'],
        left_weights=tuple((int(w)+m*int(v))%(2*m) for w,v in zip(g['output_weights'],phase[1:]))+
            tuple(a for a,_ in case['additions'])+(m,),
        right_weights=tuple(g['input_weights'])+tuple(b for _,b in case['additions'])+(m,),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction='collective_controller_coupled_repeated_input_lift',parent_modulus=m,
        parent_physical_variables=g['old'],affine_high_lift_phase=tuple(map(int,phase)),
        repeated_digit_multiplier=case.get('repeated_digit_multiplier',1),
        new_digit_decoder_weights=case['additions'],binary_input_preserved=case['control'],
        all_old_controller_energy_interactions_available=True,inherited_parent_zero_chart_required=False,
        all_decoded_valid_parent_representations_available=True,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def full_accept(case,phase,values,selected):
    g=case['g'];matrix=g['matrix'];invalid=case['case']['reduced']['invalid_matrix']
    for q in common_denominator_candidates(values,matrix[selected],maximum=100000,denominator_limit=256):
        energy=matrix.astype(np.int64) @ np.asarray(q,dtype=np.int64)
        if np.any(energy<required(case,phase)):continue
        if any(not np.any(energy[rows]==0) for rows in case['groups'].values()):continue
        if np.any(invalid.astype(np.int64) @ np.asarray(q,dtype=np.int64)<1):continue
        restored,multiplier=restore_parent_penalty(case['case']['full']['repair_g'],q)
        leaf=full_decoder(case,phase)
        leaf['coefficients']=restrict_coefficients(restored,tuple((i,0,1) for i in range(g['core'])),leaf['variables'])
        try:leaf['verification']=verify_shared_leaf(leaf)
        except ValueError:continue
        leaf['metrics']=metrics(leaf);leaf['retained_domain_integer_multiplier']=multiplier
        return leaf
    return None


def make_all_physical_case(parent,d=1,control=False,*,digit_multiplier=1):
    """Also release the common high-orbit coordinate into the energy.

    This does NOT add a physical variable. With a repeated input digit,
    choosing ANY representatives of the two high input units need not choose
    the same lower raw word. Ignoring the common high coordinate is therefore
    a restriction, not an established without-loss-of-generality reduction.
    Group by the actual child input modulo1024, not just its lower512 residue.
    """
    previous=make_full_case(parent,d,control,digit_multiplier=digit_multiplier)
    full=released_domain(parent,3 if control else 2);g=full['g'];m=g['modulus']
    additions=previous['additions']+((m,m),)
    bits=g['phase_matrix'][:,1:].astype(np.int64)
    x=g['output_offset']+bits @ np.asarray(g['output_weights'],dtype=np.int64)
    y=g['input_offset']+bits @ np.asarray(g['input_weights'],dtype=np.int64)
    patterns=np.arange(1<<g['states'],dtype=np.uint64)
    new_bits=((patterns[:,None] >> np.arange(g['states'],dtype=np.uint64))&1).astype(np.int64)
    dx=new_bits @ np.asarray([a for a,_ in additions],dtype=np.int64)
    dy=new_bits @ np.asarray([b for _,b in additions],dtype=np.int64)
    product=(x[:,None]+dx)*(y[:,None]+dy)
    if np.any((product-1)%m):raise AssertionError('coordinate does not preserve the lower inverse congruence')
    transition=((((product-1)//m)%2)^g['carry'][:,None]).astype(np.int8).reshape(-1)
    inputs=((y[:,None]+dy)%(2*m)).reshape(-1)
    groups={a:np.flatnonzero(inputs==a) for a in range(1,2*m,2)}
    if any(not len(rows) for rows in groups.values()):raise AssertionError('actual child input unit absent')
    # Projecting away the last new coordinate recovers the earlier semantic
    # arithmetic, but NOT its independent energy or paired-unit zero choice.
    projected_rows=(g['parent_rows']*(1<<previous['g']['states'])+
        (g['words'] >> np.uint64(g['old'])).astype(np.int64)% (1<<previous['g']['states']))
    if not np.array_equal(transition,previous['transition'][projected_rows]):
        raise AssertionError('common high-orbit arithmetic was not preserved')
    return dict(g=g,parent=parent,d=d,control=control,additions=additions,transition=transition,groups=groups,
        repeated_digit_multiplier=digit_multiplier,
        case=dict(full=full,reduced=dict(invalid_matrix=full['invalid_matrix']),physical_variables=g['core']),
        search_architecture='all_physical_coordinate_energy',shared_XOR_prefixes=True,
        scope=f'same512 decoders; repeated{digit_multiplier*(m//8)} input digit and common512 orbit; ALL8192 affine phases; retained256 domain; EVERY physical coordinate in arbitrary quadratic energy; ANY representative per actual1024 unit')


def embed_numeric_extra_coordinate(values,source_width):
    """Linear coefficient embedding preserves fractions and ignores one bit."""
    basis=np.eye(1+source_width+source_width*(source_width-1)//2,dtype=np.int64)
    aliases=tuple((i,0,1) for i in range(source_width))
    embedding=np.asarray([restrict_coefficients(tuple(map(int,row)),aliases,source_width+1)
                          for row in basis],dtype=float)
    values=np.asarray(values,dtype=float)
    if values.shape!=(len(basis),) or not np.all(np.isfinite(values)):
        raise ValueError('finite aligned polynomial required')
    return values @ embedding


def all_physical_seed(case,source):
    # The old point is used for ranking, not as an accepted new leaf. All odd
    # multipliers have the same semantic feature/cone arithmetic; only actual
    # input-unit partitions change. A new partition may require another phase.
    previous=make_full_case(case['parent'],case['d'],case['control'])
    values,phase,_,_,_,_=full_seed(previous,source)
    values=embed_numeric_extra_coordinate(values,previous['g']['core'])
    g=case['g'];rhs=required(case,phase);energy=g['matrix'].astype(float) @ values
    invalid=case['case']['reduced']['invalid_matrix'].astype(float) @ values
    if np.any(energy<rhs-1e-7) or np.any(invalid<1-1e-7):raise ValueError('old energy does not embed')
    original_phase=phase
    groups=[rows[rhs[rows]==0] for rows in case['groups'].values()]
    if any(not len(rows) for rows in groups):
        from scripts.generate_dyadic_parity_cube_cuts import cube_context
        available=cube_context(case)['admissible']
        if not available:raise ValueError('every finite affine phase misses an actual child unit')
        for alternative in balanced_phase_order(len(phase),phase):
            word=sum(int(v)<<i for i,v in enumerate(alternative))
            if (available>>word)&1:
                phase=alternative;break
        rhs=required(case,phase);groups=[rows[rhs[rows]==0] for rows in case['groups'].values()]
        if any(not len(rows) for rows in groups):raise AssertionError('arithmetic complete-phase census disagrees')
    case['seed_phase_regrouping_was_required']=phase!=original_phase
    case['seed_ranking_polynomial_is_feasible_at_search_phase']=bool(np.all(energy>=rhs-1e-7))
    selected=np.asarray([rows[np.argmin(energy[rows])] for rows in groups],dtype=np.int64)
    return values,phase,rhs,groups,selected,energy[selected]<=1e-7


def all_physical_decoder(case,phase):
    g=case['g'];m=g['modulus']
    if len(phase)!=g['old']+1 or any(v not in (0,1) for v in phase):raise ValueError('aligned Boolean phase required')
    return dict(modulus=2*m,target=1,variables=g['core'],auxiliary_bits=0,
        left_offset=(g['output_offset']+m*phase[0])%(2*m),right_offset=g['input_offset'],
        left_weights=tuple((int(w)+m*int(v))%(2*m) for w,v in zip(g['output_weights'],phase[1:]))+
            tuple(a for a,_ in case['additions']),
        right_weights=tuple(g['input_weights'])+tuple(b for _,b in case['additions']),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction='all_physical_coordinate_energy_repeated_input_lift',parent_modulus=m,
        parent_physical_variables=g['old'],affine_high_lift_phase=tuple(map(int,phase)),
        repeated_digit_multiplier=case.get('repeated_digit_multiplier',1),
        new_digit_decoder_weights=case['additions'],binary_input_preserved=case['control'],
        all_physical_coordinates_in_energy=True,any_representative_per_actual_child_unit=True,
        inherited_parent_zero_chart_required=False,all_decoded_valid_parent_representations_available=True,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def all_physical_accept(case,phase,values,selected):
    g=case['g'];matrix=g['matrix'];invalid=case['case']['reduced']['invalid_matrix']
    for q in common_denominator_candidates(values,matrix[selected],maximum=100000,denominator_limit=256):
        energy=matrix.astype(np.int64) @ np.asarray(q,dtype=np.int64)
        if np.any(energy<required(case,phase)):continue
        if any(not np.any(energy[rows]==0) for rows in case['groups'].values()):continue
        if np.any(invalid.astype(np.int64) @ np.asarray(q,dtype=np.int64)<1):continue
        restored,multiplier=restore_parent_penalty(case['case']['full']['repair_g'],q)
        leaf=all_physical_decoder(case,phase);leaf['coefficients']=tuple(restored)
        try:leaf['verification']=verify_shared_leaf(leaf)
        except ValueError:continue
        leaf['metrics']=metrics(leaf);leaf['retained_domain_integer_multiplier']=multiplier
        return leaf
    return None


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--seed-conflicts',type=Path)
    parser.add_argument('--control',action='store_true');parser.add_argument('--d',type=int,choices=(0,1),default=1)
    parser.add_argument('--seconds',type=float,default=80);parser.add_argument('--maximum-lps',type=int,default=5000)
    parser.add_argument('--minimize-cores-every',type=int,default=0);parser.add_argument('--extra-core-seeds',type=Path)
    parser.add_argument('--cube-cut-seeds',type=Path)
    parser.add_argument('--all-physical-energies',action='store_true')
    parser.add_argument('--digit-multiplier',type=int,choices=range(1,16,2),default=1)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    parent=(json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
        if args.portfolio else compile_shared_inverse_leaf(512))
    seeds=json.loads(args.seed_conflicts.read_text()) if args.seed_conflicts else None
    extra=json.loads(args.extra_core_seeds.read_text()) if args.extra_core_seeds else None
    cubes=json.loads(args.cube_cut_seeds.read_text()) if args.cube_cut_seeds else None
    if args.digit_multiplier!=1 and not args.all_physical_energies:
        parser.error('regrouped target currently requires all physical coordinates in the energy')
    factory=make_all_physical_case if args.all_physical_energies else make_full_case
    record=run(parent,json.loads(args.source.read_text()),args.output,d=args.d,control=args.control,
        seconds=args.seconds,maximum_lps=args.maximum_lps,seed_record=seeds,fair_phases=True,
        case_factory=lambda parent,d,control:factory(parent,d,control,digit_multiplier=args.digit_multiplier),
        seed_factory=all_physical_seed if args.all_physical_energies else full_seed,
        acceptor=all_physical_accept if args.all_physical_energies else full_accept,
        minimize_cores_every=args.minimize_cores_every,extra_core_seeds=extra,cube_cut_seeds=cubes)
    record['independent_replay']=verify_joint_report(parent,record);atomic_json(args.output,record)

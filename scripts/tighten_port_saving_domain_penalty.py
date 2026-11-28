"""Exact finite domain-weight tightening of a constructed COPY-port saving.

One complete half-cube ratio pass replaces the conservative analytic penalty
bound; then optimize max|Q|, NNZ, L1 on that ONE integer coefficient line,
including COPY shifts. No coefficient solver and no uniform-width claim.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.integer_qubo_rechart import _integer_coordinate_parts,boolean_coordinate_gauge,permute_qubo_coordinates,optimal_integer_domain_weight
from scripts.compile_conditional_promoted_carry import exact_parent_ratio
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.audit_joint_collective_incumbent import prefix_coverage


def run(source,reference,output):
    started=time.monotonic();data=json.loads(source.read_text());frozen=json.loads(reference.read_text())
    if data['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest():raise ValueError('different source QUBO')
    record=data['cases'][0];case=record['case'];n=case['width'];d=record['derivations'][0]
    if n!=25 or d['retired_axes'] or len(d['pivots'])!=1:raise ValueError('current25-state invertible port-saving chart required')
    offset,row=d['forms'][0];node=d['pivots'][0];sign=row[node]
    if sign not in (-1,1):raise ValueError('integer-unimodular root required')
    addends=tuple((i,sign*v) for i,v in enumerate(row) if i!=node and v)
    bare,domain,algebra=_integer_coordinate_parts(tuple(frozen['core_coefficients']),node,addends,offset if sign==1 else 1-offset)
    if sign==-1:
        mask=tuple(int(i==node) for i in range(n));bare=boolean_coordinate_gauge(bare,mask);domain=boolean_coordinate_gauge(domain,mask)
    bare=permute_qubo_coordinates(bare,d['kept_old_axes']);domain=permute_qubo_coordinates(domain,d['kept_old_axes'])
    ratio=exact_parent_ratio(domain,bare,n);minimum=ratio['smallest_positive_integer_parent_multiplier']
    shift=tuple(map(int,copy_objective_shift(case)))
    moving,weight,line=optimal_integer_domain_weight(tuple(a+s for a,s in zip(bare,shift)),domain,minimum)
    q=tuple(a-s for a,s in zip(moving,shift))
    bad,audit=HalfCubeOracle(case).scan(q,exact=True)
    if bad or audit['status']!='verified' or set(audit['all_zero_words'])!=set(case['selected']):raise ValueError('whole-cube integer/zero-set audit failed')
    coverage=prefix_coverage(case,audit['all_zero_words'])
    if coverage['missing']:raise ValueError('inverse-prefix coverage failed')
    leaf,physical=export_audited_core(case,q,audit)
    report=dict(format='cryptoqubo.finite-port-domain-polish.v1',status='verified_finite_port_domain_polish',case=case,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_face_sha256=data['source_face_sha256'],
        reference_sha256=data['reference_sha256'],analytic_domain_weight=algebra['integer_domain_penalty_weight'],
        exact_positive_domain_weight=minimum,chosen_domain_weight=weight,exact_ratio_proof=ratio,exact_line_polish=line,
        actual_COPY_norm_included=True,coefficient_solver_used=False,integer_audit=audit,prefix_coverage=coverage,
        best_core_coefficients=q,shared_leaf=leaf,disjoint_leaf=physical,actual_maxQ=physical['max_abs_coefficient'],
        variables=physical['existing_variables'],public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        independent_publication_replay_STILL_REQUIRED=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(variables=report['variables'],maxQ=report['actual_maxQ'],analytic=algebra['integer_domain_penalty_weight'],minimum=minimum,chosen=weight,seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','reference','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.reference,a.output)

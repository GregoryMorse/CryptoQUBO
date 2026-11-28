"""Feasibility-first four-to-three collective carry-coordinate screens.

Use every parity-preserving linear map of four old gate coordinates to
three new coordinates,up to true output permutations. Add native affine
phase corrections to one output. Each candidate faces an unbounded real
LP,then full-cube integer verification. No infeasibility inference from a
timeout or from failure of these finitely many output-coordinate charts.
"""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,product,permutations
from collections import Counter
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_actual_carry_gate_union import run as prepare_union
from scripts.screen_structured_carry_codes import FixedCodeLP,nonlinear_phase_basis
from scripts.synthesize_promoted_carry_relation_cell import verify_parity_family
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def linear_code_maps(nonzero_phase=False,*,rank_deficient_only=False):
    triples=[rows for rows in combinations_with_replacement(range(16),3) if rows[0]^rows[1]^rows[2]==15]
    if rank_deficient_only:triples=[rows for rows in triples if len(BinarySpan(rows).basis)<3]
    if not nonzero_phase:return triples
    return list(dict.fromkeys(tuple(a for j,a in enumerate(rows) if j!=i)+(rows[i],) for rows in triples for i in range(3)))


def popcount_codebooks():
    """ALL symmetric maps of the four old outputs,up to even flips/S3.

    Set the even-popcount-zero code to000 by a global even output flip.
    Then quotient only output permutations;all four correct-parity codes
    remain choices at each of the other four popcounts,including aliases.
    """
    def permute(code,order):return sum((code>>i&1)<<j for j,i in enumerate(order))
    choices=[[c for c in range(8) if c.bit_count()%2==s%2] for s in range(1,5)]
    found=set()
    for values in product(*choices):
        book=(0,*values)
        found.add(min(tuple(permute(c,order) for c in book) for order in permutations(range(3))))
    return sorted(found)


def mapped_codes(old_codes,rows,phase):
    codes=[]
    for p,old in enumerate(old_codes):
        code=sum(((old&row).bit_count()%2)<<j for j,row in enumerate(rows))
        codes.append(code^(((phase>>p)&1)<<2))
    return codes


def run(source,output,subset,*,seconds=45,control=False,maximum_phases=64,family='linear',conditional=False):
    started=time.monotonic();deadline=started+seconds;prepared=prepare_union(source,output,subset,prepare_only=True)
    inputs=prepared['inputs'];particular=prepared['parity_particular'];kernel=prepared['physical_parity_kernel'];old=prepared['actual_gate_codes']
    care=sum(1<<p for p in prepared['actual_input_patterns'])
    if inputs>9 or len(subset)!=4 or not 1<=seconds<=120 or not 1<=maximum_phases<=128:raise ValueError('bounded four-gate local probe required')
    result=dict(format='cryptoqubo.collective-four-gate-linear-chart-LP.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source=source.as_posix(),subset=subset,inputs=inputs,care_patterns=len(prepared['actual_input_patterns']),
        coefficient_bound_NOT_used=True,control=control,failure_NOT_general_infeasibility=True,
        output_code_family=family,conditional_on_parent_care=conditional,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if control:
        oracle=FixedCodeLP(inputs,4,care,conditional=conditional)
        try:point=oracle.probe(particular,old,seconds=max(.1,deadline-time.monotonic()))
        finally:oracle.close()
        if point['status']!='verified_integer_fixed_code_relation':raise ValueError('actual four-output constructive LP control failed')
        result.update(status='known_four_output_fixed_code_control_integer_verified',control_result=point,geometry=prepared)
    else:
        extras=nonlinear_phase_basis(inputs,care,kernel);literal=[sum(1<<p for p in range(1<<inputs) if care>>p&1 and p>>j&1) for j in range(inputs)]
        # Order the small grammar first;this does not claim all phase choices.
        phases=list(dict.fromkeys([0,*extras,*literal,*(a^b for a,b in combinations(extras,2)),*(a^b for a in extras for b in literal)]))[:maximum_phases]
        counts=Counter();tested=0;winning=None;numeric=None;complete=True;oracle=FixedCodeLP(inputs,3,care,conditional=conditional)
        try:
            for extra in phases:
                if family=='symmetric':proposals=[dict(popcount_codebook=book,phase_axis=axis) for book in popcount_codebooks() for axis in (range(3) if extra else (2,))]
                else:proposals=[dict(rows=rows) for rows in linear_code_maps(bool(extra),rank_deficient_only=family=='rank-deficient')]
                for proposal in proposals:
                    if time.monotonic()>=deadline:complete=False;break
                    parity=particular^extra;verify_parity_family(parity,particular,kernel)
                    if family=='symmetric':codes=[proposal['popcount_codebook'][v.bit_count()]^(((extra>>p)&1)<<proposal['phase_axis']) for p,v in enumerate(old)]
                    else:codes=mapped_codes(old,proposal['rows'],extra)
                    point=oracle.probe(parity,codes,seconds=min(.7,max(.01,deadline-time.monotonic())))
                    tested+=1;counts[point['status']]+=1
                    if point['status']=='numeric_fixed_code_feasible_NOT_integer':numeric=dict(**proposal,phase_correction=extra,parity_table=parity,codes=codes,**point)
                    if point.get('integer_cell'):winning=dict(**proposal,phase_correction=extra,parity_table=parity,codes=codes,**point);break
                if winning or not complete:break
        finally:oracle.close()
        positive_status='verified_conditional_three_output_cell_REQUIRES_global_repair_and_leaf' if conditional else 'verified_integer_three_output_collective_cell_REQUIRES_complete_leaf'
        result.update(status=positive_status if winning else 'no_integer_replacement_in_tested_collective_charts',
            nonlinear_phase_directions=len(extras),phase_variants_scheduled=len(phases),all_scheduled_charts_tested=complete and winning is None,
            fixed_code_LPs=tested,outcomes=dict(counts),winning=winning,numeric_feasible_not_integer=numeric,
            geometry=prepared if winning or numeric else None)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('status','inputs','care_patterns','fixed_code_LPs','outcomes','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--subset',type=int,nargs=4,required=True);p.add_argument('--seconds',type=float,default=45);p.add_argument('--control',action='store_true');p.add_argument('--maximum-phases',type=int,default=64)
    p.add_argument('--family',choices=('linear','rank-deficient','symmetric'),default='linear');p.add_argument('--conditional',action='store_true')
    a=p.parse_args();run(a.source,a.output,tuple(a.subset),seconds=a.seconds,control=a.control,maximum_phases=a.maximum_phases,family=a.family,conditional=a.conditional)

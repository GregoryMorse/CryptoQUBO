"""Calibrate actual-parent interval projections,then refine frontier branches."""
from pathlib import Path
import argparse,json,sys,time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_interval_projection import prepare as projection_problem,search
from compiler.band_variance_geometry import prepare as variance_geometry
from compiler.fixed_branch_gray_band import fit
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,SHARED_CATALOG


def run(output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('fresh calibrated projection checkpoint required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests',0)) for s in suites)<8 or
            any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('all eight interval/weighted/spectral native controls required')
    started=time.monotonic();current,parent,B,carry,forms=source(32768);n=parent['variables'];rows=len(B)
    A=np.column_stack((np.ones(rows,dtype=np.int64),B));full=(1<<rows)-1;physical=[full,*map(pack,B.T)]
    affine=BinarySpan(tuple(physical));nonfree=[]
    for f in forms:
        S=A@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S>3)):raise ValueError('teacher count lost exact range')
        if affine.reduce(pack(S//2))[0]:nonfree.append(f)
    prior_path=ROOT/'research_results/compact_campaign_20261001/round2242/band.json'
    prior=json.loads(prior_path.read_bytes())
    if prior['parent_fingerprint']!=inverse_leaf_fingerprint(parent) or prior['point'] is not None or prior.get('seconds') is None:
        raise ValueError('terminal no-gain source-identical weighted-band predecessor required')
    projection=projection_problem(B);integer=prepare(B)
    report=dict(status='actual_chart_projection_calibration_running',source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent),source_predecessor_sha256=sha(prior_path),
        calibration=[],frontier=[],point=None,catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='Known feasible weighted teachers on actual parent calibrate HEURISTIC continuous seeds. '
              'Teacher reference forms/branches are NOT used as seeds. Frontier positives require exact integer replay. '
              'Projection or fixed-branch failures are NOT infeasibility proofs.')
    atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        def attempt(H,q,direction):
            values=direction['theta'];Z=np.column_stack((np.ones(rows),2*B-1));T=Z@np.asarray(values)
            seed=(q+3)/2+(q+2)/2*T/max(1e-12,float(np.max(np.abs(T))))
            projected=search(projection,H,seed,large_weight=q,seconds=.65,iterations=300)
            branch=projected.pop('branches');fitted=fit(integer,H,branch,environment=env,seconds=.8,large_weight=q,fix_inner_branches=q>4)
            return dict(projection=projected,integer=fitted)
        for i,(q,axis) in enumerate(((4,11),(8,34))):
            teacher=None
            for f in nonfree[i:]:
                S=A@np.asarray(f,dtype=np.int64)+q*B[:,axis]
                v=(S>=q).astype(np.int64);u=(S-q*v)//2;H=u^v
                if np.any(H==0) and np.any(H==1):teacher=(f,S,H);break
            if teacher is None:raise ValueError('nonconstant actual-chart teacher not found')
            f,S,H=teacher;geometry=variance_geometry(B,H)
            item=dict(weights=[2,q],reference_count_form=[int(v) for v in f],reference_added_physical_axis=axis,
                teacher_feasible_by_full_integer_replay=True,reference_used_as_seed=False,attempts=[],recovered=False)
            for direction in [d for d in geometry['directions'] if d['output_phase']==0][:2]:
                result=attempt(H,q,direction);item['attempts'].append(result)
                if result['integer']['form'] is not None:item['recovered']=True;break
            report['calibration'].append(item);atomic_json(output,report)
        successes=sum(c['recovered'] for c in report['calibration']);report['calibration_exact_recoveries']=successes
        if not successes:
            report.update(status='projection_calibration_failed_NO_frontier_grind',seconds=time.monotonic()-started)
            atomic_json(output,report);print('PROJECTION_CALIBRATION',successes,'/2;frontier_skipped',flush=True);return
        selected=sorted(prior['records'],key=lambda r:max(d['variance_ratio'] for d in r['direction_profiles']),reverse=True)[:4]
        report['status']='calibrated_frontier_projection_running';atomic_json(output,report)
        for old in selected:
            candidate=old['candidate']
            if candidate['prefix_index']!=-1 or candidate['retained']:raise ValueError('raw source no-retained-count projection portfolio required')
            value=carry
            for p,col in zip(candidate['phase'],physical):
                if p:value^=col
            H=np.unpackbits(np.frombuffer(value.to_bytes((rows+7)//8,'little'),dtype=np.uint8),bitorder='little')[:rows].astype(np.int64)
            geometry=variance_geometry(B,H);item=dict(candidate=candidate,attempts=[])
            closed={(p['weights'][1],p['output_phase']) for p in old['exact_weight_phase_exclusions']}
            for q in (4,8,16):
                for flip in (0,1):
                    if (q,flip) in closed:continue
                    for direction in [d for d in geometry['directions'] if d['output_phase']==flip][:2]:
                        if time.monotonic()-started>=180:break
                        result=attempt(H^flip,q,direction);item['attempts'].append(dict(weights=[2,q],output_phase=flip,result=result))
                        fitted=result['integer']
                        if fitted['form'] is None:continue
                        f=fitted['form'];S=A@np.asarray(f,dtype=np.int64);v=(S>=q).astype(np.int64);u=(S-q*v)//2
                        if np.any((u<0)|(u>1)) or np.any((S-2*u-q*v<0)|(S-2*u-q*v>1)) or not np.array_equal(u^v^flip,H):
                            raise ValueError('projection positive lost full integer output graph')
                        phase=candidate['phase'][:];phase[0]^=flip;rebuilt=pack(u^v)
                        for p,col in zip(phase,physical):
                            if p:rebuilt^=col
                        if rebuilt!=carry:raise ValueError('projection positive lost complete arithmetic carry')
                        m=parent['modulus'];left=parent['left_offset']+B@np.asarray(parent['left_weights'],dtype=np.int64)
                        right=parent['right_offset']+B@np.asarray(parent['right_weights'],dtype=np.int64);pairs=set()
                        for orbit in (0,1):
                            L=(left+m*(A@np.asarray(phase,dtype=np.int64)+u+v+orbit))%(2*m)
                            R=(right+m*orbit)%(2*m)
                            if np.any(L*R%(2*m)!=1):raise ValueError('projection positive arithmetic failed')
                            pairs.update(zip(map(int,L),map(int,R)))
                        if pairs!={(x,pow(x,-1,2*m)) for x in range(1,2*m,2)}:raise ValueError('projection misses inverse witnesses')
                        report.update(status='FULL_CARE_PROJECTION_GAIN_NEEDS_public_typed_composition',
                            point=dict(count_form=f,weights=[2,q],phase=phase,physical_variable_count=n+3,
                                all_physical_outputs_charged=True,complete_carry_and_arithmetic_verified=True),
                            public_typed_certificate_required_before_catalog=True)
                        break
                    if report['point'] is not None:break
                if report['point'] is not None:break
            report['frontier'].append(item);atomic_json(output,report)
            if report['point'] is not None or time.monotonic()-started>=180:break
    if report['point'] is None:report['status']='calibrated_projection_scout_NO_gain_NOT_global_exclusion'
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print('BAND_PROJECTION',report['status'],'teachers',successes,'/2','gain',report['point'] is not None,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output.resolve())

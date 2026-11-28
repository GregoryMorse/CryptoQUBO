"""Refine surviving moment candidates with whitened,weighted two-output cells."""
from pathlib import Path
import argparse,json,sys,time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.band_variance_geometry import prepare as variance_geometry,exclusion
from compiler.fixed_branch_gray_band import fit
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,SHARED_CATALOG


def run(output,*,census_path=None):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('fresh source-bound weighted-band scout required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests',0)) for s in suites)<9 or
            any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('all nine native weighted/whitened/positive-definiteness controls required')
    started=time.monotonic();current,parent,B,carry,_=source(32768);n=parent['variables']
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));full=(1<<len(B))-1;physical=[full,*map(pack,B.T)]
    base=ROOT/'research_results/compact_campaign_20261001'
    census_path=base/'round2238/band.json' if census_path is None else census_path.resolve()
    census=json.loads(census_path.read_bytes())
    anchor_path=base/'round2234/audit.json';anchor=json.loads(anchor_path.read_bytes())
    if (census['parent_fingerprint']!=inverse_leaf_fingerprint(parent) or anchor['parent_fingerprint']!=inverse_leaf_fingerprint(parent)
            or census['point'] is not None or not census.get('moment_census_complete')):
        raise ValueError('completed no-gain source-identical moment census required')
    forms=anchor['prefix_forms'];report=dict(status='whitened_weighted_band_search_running',source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent),source_census_sha256=sha(census_path),records=[],point=None,
        catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='Only the explicit selected phase/prefix candidates in the pinned source census. Weights(2,q),q4/6/8/16. '
              'Positive-definiteness exclusions exact;floating eigenvalues onlyguide. '
              'Fixed-branch LP failures are NOT global exclusions or global phase searches.')
    atomic_json(output,report);problems={}
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for candidate in census['selected_candidates']:
            if time.monotonic()-started>=240:break
            index=candidate['prefix_index'];prefix=None if index<0 else forms[index]
            if (not -1<=index<len(forms) or len(candidate['phase'])!=n+1 or any(type(v)is not int or v not in(0,1) for v in candidate['phase'])
                    or candidate['gamma'] not in(0,1) or len(candidate['retained'])>1):
                raise ValueError('bounded explicit phase/prefix descriptor required')
            h_values=np.zeros(len(B),dtype=np.int64) if prefix is None else (A@np.asarray(prefix,dtype=np.int64))//2
            h=pack(h_values);BB=B if prefix is None else np.column_stack((B,h_values))
            value=carry^(h if candidate['gamma'] else 0)
            for p,col in zip(candidate['phase'],physical):
                if p:value^=col
            for f in candidate['retained']:value^=pack((A@np.asarray(f,dtype=np.int64))//2)
            H=np.unpackbits(np.frombuffer(value.to_bytes((len(B)+7)//8,'little'),dtype=np.uint8),bitorder='little')[:len(B)].astype(np.int64)
            geometry=variance_geometry(BB,H);directions=geometry['directions']
            row=dict(candidate=candidate,variance_status=geometry['status'],
                direction_profiles=[{k:d[k] for k in ('output_phase','variance_ratio','pooled_eigenvalue')} for d in directions],
                exact_weight_phase_exclusions=[],branch_attempts=[])
            for q in (4,6,8,16):
                for flip in (0,1):
                    if time.monotonic()-started>=240:break
                    excluded=exclusion(geometry,q,output_phase=flip)
                    if excluded is not None:
                        row['exact_weight_phase_exclusions'].append(excluded);continue
                    if not directions:continue
                    if index not in problems:problems[index]=prepare(BB)
                    problem=problems[index]
                    if problem['denominator']!=1:
                        row['nonunimodular_range_not_searched']=problem['denominator'];continue
                    selected=[d for d in directions if d['output_phase']==flip][:2];seen=set()
                    for direction in selected:
                        wanted=H^flip;branch=(geometry['Z']@np.asarray(direction['theta'])>0).astype(np.int64)
                        outer=np.flatnonzero(wanted==0)
                        if len(outer) and branch[outer[0]]:branch=1-branch
                        key=pack(branch if q>4 else branch*(1-wanted))
                        if key in seen:continue
                        seen.add(key);result=fit(problem,wanted,branch,environment=env,seconds=.8,large_weight=q,fix_inner_branches=q>4)
                        row['branch_attempts'].append(dict(weights=[2,q],output_phase=flip,result=result))
                        if result['form'] is None:continue
                        f=result['form'];S=problem['A']@np.asarray(f,dtype=np.int64);v=(S>=q).astype(np.int64);u=(S-q*v)//2
                        if np.any((u<0)|(u>1)) or np.any((S-2*u-q*v<0)|(S-2*u-q*v>1)) or not np.array_equal(u^v^flip,H):
                            raise ValueError('weighted two-output positive lost exact code parity or range')
                        phase=candidate['phase'][:];phase[0]^=flip;retained_truth=np.zeros(len(B),dtype=np.int64)
                        rebuilt=pack(u^v)^(h if candidate['gamma'] else 0)
                        for old in candidate['retained']:
                            t=(A@np.asarray(old,dtype=np.int64))//2;retained_truth^=t;rebuilt^=pack(t)
                        for p,col in zip(phase,physical):
                            if p:rebuilt^=col
                        if rebuilt!=carry:raise ValueError('weighted band lost complete carry identity')
                        m=parent['modulus'];left=parent['left_offset']+B@np.asarray(parent['left_weights'],dtype=np.int64)
                        right=parent['right_offset']+B@np.asarray(parent['right_weights'],dtype=np.int64);pairs=set()
                        for orbit in (0,1):
                            L=(left+m*(A@np.asarray(phase,dtype=np.int64)+h_values+u+v+retained_truth+orbit))%(2*m)
                            R=(right+m*((1-candidate['gamma'])*h_values+orbit))%(2*m)
                            if np.any(L*R%(2*m)!=1):raise ValueError('weighted band arithmetic lift failed')
                            pairs.update(zip(map(int,L),map(int,R)))
                        if pairs!={(x,pow(x,-1,2*m)) for x in range(1,2*m,2)}:raise ValueError('weighted band incomplete unit coverage')
                        report.update(status='FULL_CARE_WEIGHTED_BAND_GAIN_NEEDS_public_typed_composition',
                            point=dict(prefix_form=prefix,count_form=f,weights=[2,q],prefix_carry_coefficient=candidate['gamma'],
                                phase=phase,retained_counts=candidate['retained'],physical_variable_count=candidate['physical_variable_cost'],
                                circuit_intermediate_outputs=int(prefix is not None),complete_arithmetic_and_zero_graph_verified=True),
                            public_typed_certificate_required_before_catalog=True)
                        break
                    if report['point'] is not None:break
                if report['point'] is not None:break
            report['records'].append(row);atomic_json(output,report)
            if report['point'] is not None:break
    if report['point'] is None:report['status']='finite_whitened_weighted_band_probe_NO_gain_NOT_global_exclusion'
    report.update(seconds=time.monotonic()-started);atomic_json(output,report)
    print('WHITENED_BAND',report['status'],'candidates',len(report['records']),'gain',report['point'] is not None,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--census',type=Path)
    a=p.parse_args();run(a.output.resolve(),census_path=a.census)

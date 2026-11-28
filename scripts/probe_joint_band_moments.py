"""Second-moment census then seeded two-output Gray-band synthesis."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0,str(ROOT))
from compiler.quadratic_moment_screen import features,analyze,spectral_candidates
from compiler.fixed_branch_gray_band import fit
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,SHARED_CATALOG


def run(output):
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:
        raise ValueError('fresh source-bound joint-band checkpoint required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests',0)) for s in suites)<5 or
            any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('all five moment/spectral/fixed-branch native controls required')
    started=time.monotonic();current,parent,B,carry,_counts=source(32768);n=parent['variables']
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));full=(1<<len(B))-1
    anchor=ROOT/'research_results/compact_campaign_20261001/round2234/audit.json'
    saved=json.loads(anchor.read_bytes())
    if saved['parent_fingerprint']!=inverse_leaf_fingerprint(parent):
        raise ValueError('prefix/case family uses a different actual parent')
    forms=saved['prefix_forms'];physical=[full,*map(pack,B.T)];affine=BinarySpan(tuple(physical));known={}
    for f in forms:
        S=A@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S>3)): raise ValueError('verified prefix lost its exact range')
        col=pack(S//2);label=affine.reduce(col)[0]
        if label: known.setdefault(label,(f,col))
    cases=[('whole_carry',carry,[0]*(n+1),[])]
    for i in range(n):
        phase=[0]*(n+1);phase[i+1]=1
        cases.append((f'physical_phase_{i}',carry^physical[i+1],phase,[]))
    for i,(f,col) in enumerate(known.values()):
        cases.append((f'known_count_{i}',carry^col,[0]*(n+1),[f]))
    report=dict(status='joint_band_moment_census_running',source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent),case_family_sha256=sha(anchor),
        parent_variables=n,complete_parent_rows=len(B),records=[],candidate_searches=[],point=None,
        catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='Declared raw/one-axis/one-known-count phases on parent and110literal count prefixes. '
              'Moment equality excludes these fixed-label affine count bands,NOT arbitrary multi-output QUBOs. '
              'Nonzero moments/eigenvectors are NOT feasibility proofs;branch failures are NOT global exclusions.')
    atomic_json(output,report);pool=[];unpack=lambda v:np.unpackbits(np.frombuffer(v.to_bytes((len(B)+7)//8,'little'),dtype=np.uint8),bitorder='little')[:len(B)].astype(np.int64)
    for index in range(-1,len(forms)):
        if time.monotonic()-started>=140: break
        h_values=np.zeros(len(B),dtype=np.int64) if index<0 else (A@np.asarray(forms[index],dtype=np.int64))//2
        h=pack(h_values);BB=B if index<0 else np.column_stack((B,h_values));data=features(BB)
        row=dict(prefix_index=index,cases=0,equal_degree2_moment_cases=0,
            first_nonzero_degree_census={'1':0,'2':0,'none':0},spectral_eligible=0,best_score=0.)
        local=[];seen=set()
        for name,truth,original_phase,retained in cases:
            for gamma in ((0,) if index<0 else (0,1)):
                value=truth^(h if gamma else 0);phase=original_phase[:]
                if value>(value^full): value^=full;phase[0]^=1
                if value in seen: continue
                seen.add(value);row['cases']+=1;result=analyze(data,value)
                degree=result['first_nonzero_moment_degree'];row['first_nonzero_degree_census'][str(degree) if degree is not None else 'none']+=1
                row['equal_degree2_moment_cases']+=int(result['two_bit_affine_count_band_excluded'])
                score=result['normalized_spin_contrast_Frobenius'];row['best_score']=max(row['best_score'],score)
                if score>0:
                    row['spectral_eligible']+=1
                    local.append(dict(prefix_index=index,name=name,gamma=gamma,phase=phase,retained=retained,
                        score=score,physical_variable_cost=n+int(index>=0)+2+len(retained)+1,
                        first_nonzero_moment_degree=degree))
        local.sort(key=lambda v:(v['physical_variable_cost'],-v['score'],v['name'],v['gamma']))
        pool.extend(local[:6] if index<0 else local[:2]);report['records'].append(row);atomic_json(output,report)
    report['moment_census_complete']=len(report['records'])==len(forms)+1
    raw=sorted((v for v in pool if v['prefix_index']<0),key=lambda v:(v['physical_variable_cost'],-v['score']))[:6]
    augmented=sorted((v for v in pool if v['prefix_index']>=0),key=lambda v:(v['physical_variable_cost'],-v['score']))
    selected=raw[:];used=set()
    for candidate in augmented:
        if candidate['prefix_index'] not in used:
            selected.append(candidate);used.add(candidate['prefix_index'])
        if len(selected)>=18: break
    report['selected_candidates']=selected;report['status']='joint_band_spectral_seed_search_running';atomic_json(output,report)
    if selected:
        import gurobipy as gp
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            for candidate in selected:
                if time.monotonic()-started>=240: break
                index=candidate['prefix_index'];prefix=None if index<0 else forms[index]
                h_values=np.zeros(len(B),dtype=np.int64) if prefix is None else (A@np.asarray(prefix,dtype=np.int64))//2
                h=pack(h_values);BB=B if prefix is None else np.column_stack((B,h_values))
                value=carry^(h if candidate['gamma'] else 0)
                for p,col in zip(candidate['phase'],physical):
                    if p:value^=col
                for f in candidate['retained']:value^=pack((A@np.asarray(f,dtype=np.int64))//2)
                H=unpack(value);attempt=dict(candidate=candidate,branch_attempts=[])
                spectral=spectral_candidates(BB,H,directions=2,scales=8);attempt['spectral']=spectral
                positive=spectral['positive'];extra_phase=0
                if positive is not None: extra_phase=positive['output_phase']
                if positive is None:
                    problem=prepare(BB);attempt['minor_denominator']=problem['denominator']
                    if problem['denominator']==1:
                        moment=analyze(features(BB),value);eigenvalues,vectors=np.linalg.eigh(moment['centered_spin_contrast'].astype(float))
                        order=sorted(range(len(eigenvalues)),key=lambda j:abs(eigenvalues[j]),reverse=True)[:2]
                        X=2*BB-1;seen_branches=set()
                        for flip in (0,1):
                            wanted=H^flip;outer=np.flatnonzero(wanted==0)
                            for axis in order:
                                if time.monotonic()-started>=240:break
                                branch=(X@vectors[:,axis]>0).astype(np.int64)
                                if len(outer) and branch[outer[0]]:branch=1-branch
                                key=(flip,pack(branch*(1-wanted)))
                                if key in seen_branches:continue
                                seen_branches.add(key);fit_result=fit(problem,wanted,branch,environment=env,seconds=.8)
                                attempt['branch_attempts'].append(dict(output_phase=flip,eigen_axis=axis,result=fit_result))
                                if fit_result['form'] is not None:
                                    positive=fit_result;extra_phase=flip;break
                            if positive is not None:break
                if positive is not None:
                    f=positive['form'];AA=np.column_stack((np.ones(len(BB),dtype=np.int64),BB));S=AA@np.asarray(f,dtype=np.int64)
                    output=((S//2)^(S//4))&1
                    if np.any((S<0)|(S>7)) or not np.array_equal(output^extra_phase,H):
                        raise ValueError('spectral/fixed-branch positive failed independent exact range/labels')
                    phase=candidate['phase'][:];phase[0]^=extra_phase;retained_truth=np.zeros(len(B),dtype=np.int64)
                    rebuilt=pack(output)^(h if candidate['gamma'] else 0)
                    for old in candidate['retained']:
                        v=(A@np.asarray(old,dtype=np.int64))//2;retained_truth^=v;rebuilt^=pack(v)
                    for p,col in zip(phase,physical):
                        if p:rebuilt^=col
                    if rebuilt!=carry:raise ValueError('two-output band lost complete carry identity')
                    m=parent['modulus'];left=parent['left_offset']+B@np.asarray(parent['left_weights'],dtype=np.int64)
                    right=parent['right_offset']+B@np.asarray(parent['right_weights'],dtype=np.int64)
                    pairs=set()
                    for orbit in (0,1):
                        L=(left+m*(A@np.asarray(phase,dtype=np.int64)+h_values+((S//2)&1)+((S//4)&1)+retained_truth+orbit))%(2*m)
                        R=(right+m*((1-candidate['gamma'])*h_values+orbit))%(2*m)
                        if np.any(L*R%(2*m)!=1):raise ValueError('two-output band arithmetic lift failed')
                        pairs.update(zip(map(int,L),map(int,R)))
                    if pairs!={(x,pow(x,-1,2*m)) for x in range(1,2*m,2)}:raise ValueError('band misses inverse unit pairs')
                    report.update(status='FULL_CARE_JOINT_BAND_GAIN_NEEDS_public_typed_composition',
                        point=dict(prefix_form=prefix,new_count_form=f,prefix_carry_coefficient=candidate['gamma'],
                            phase=phase,retained_counts=candidate['retained'],physical_variable_count=candidate['physical_variable_cost'],
                            circuit_intermediate_outputs=int(prefix is not None),
                            all_physical_outputs_charged=True,complete_carry_and_arithmetic_verified=True),
                        public_typed_certificate_required_before_catalog=True)
                report['candidate_searches'].append(attempt);atomic_json(output,report)
                if report['point'] is not None:break
    if report['point'] is None:report['status']='finite_moment_and_spectral_band_probe_NO_gain_NOT_global_exclusion'
    report.update(label_cases=sum(r['cases'] for r in report['records']),
        exact_degree2_moment_exclusions=sum(r['equal_degree2_moment_cases'] for r in report['records']),
        seconds=time.monotonic()-started)
    atomic_json(output,report)
    print('JOINT_BAND',report['status'],'moment_exclusions',report['exact_degree2_moment_exclusions'],
          '/',report['label_cases'],'gain',report['point'] is not None,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output.resolve())

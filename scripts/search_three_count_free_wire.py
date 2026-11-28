"""Three-count rewrites with ANY centered integer-affine Boolean readout."""
from pathlib import Path
from itertools import combinations,product
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.integer_count_range import prepare
from compiler.three_count_wire_completion import context,geometry,witness,count_recipes,linear_space
from compiler.zero_chart_dyadic_lift import chart
from scripts.scan_non_dyadic_count_packets import propose
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,
    verify_shared_leaf_certificate,inverse_leaf_fingerprint)


def run(output,modulus,*,repeated_only=False,mass=3,resume=None):
    if(output.exists()or modulus not in(16384,32768)
       or sha(SHARED_CATALOG)!='d9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh exact free-wire circuit census required')
    if mass not in(3,5)or(mass==5 and repeated_only):raise ValueError('distinct extension modes required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if(sum(int(s.get('tests',0))for s in suites)<12
       or any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped'))):
        raise ValueError('all exact linear/packet controls must pass')
    started=time.monotonic();leaf=compile_shared_inverse_leaf(modulus);payload=leaf['affine_port_lift']
    parent=copy.deepcopy(payload['parent']);parent['verification']=verify_shared_leaf_certificate(parent)
    zeros,_,_=chart(parent);words=np.asarray(zeros,dtype=np.uint64);n=parent['variables']
    B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    values=[A@np.asarray(f,dtype=np.int64)for f in payload['forms']]
    if any(np.any((v<0)|(v>3))or 2*f[0]+sum(f[1:])!=3 for f,v in zip(payload['forms'],values)):
        raise ValueError('current centered0..3 counts required')
    old=np.column_stack([v//2 for v in values]);problem=prepare(B);ctx=context(problem,old)
    if mass==5:
        if linear_space([(v,0)for v in ctx['delta']],ctx['k'])['nullity']!=0:
            raise ValueError('primitive-mass pruning requires independent old-state affine classes')
        recipes=count_recipes(payload['forms'],mass=5,primitive=True)
    elif repeated_only:
        recipes=count_recipes(payload['forms'],repeated_only=True)
    else:
        recipes=[]
        for triple in combinations(range(len(values)),3):
            for flips in product((0,1),repeat=2):
                parts=[payload['forms'][j]if not flip else[3-payload['forms'][j][0],*[-v for v in payload['forms'][j][1:]]]
                       for j,flip in zip(triple,(0,*flips))]
                recipes.append(dict(count_indices=list(triple),count_complements=[0,*flips],
                                    total_form=list(map(int,np.sum(parts,axis=0)))))
    report=dict(status='free_wire_census_running',modulus=modulus,source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf),parent_fingerprint=inverse_leaf_fingerprint(parent),
        complete_parent_rows=len(B),current_count_forms=len(values),unimodular_minor_denominator=problem['denominator'],
        declared_cases=len(recipes)*(6 if mass==5 else 4),repeated_only=repeated_only,total_mass=mass,cases=[],height_words_checked=0,
        complete=False,proposal=None,catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope=('PrimitiveFIVE-count recipes,includingweightedrepetitions,excluding every lower-mass-three profile plus3.'if mass==5 else
               'ADDITIONAL repeated CURRENT count recipes (including2A+B,3A),excluding ALL exact sumforms already represented bydistinct triples.'if repeated_only else'THREE DISTINCT CURRENT count forms.')
              +' All complements modulo exactglobalreflection,plus ANY integer-affine Boolean wire with center1,plusq-(3mass-1)/2,outputs(q,q+1),q2..7formass5;ANYphysicalphase/3+oldsubset. Not arbitrary counts,noncenteredwires,otherparentcharts or allQUBOs.')
    reused={}
    if resume is not None:
        resume=resume.resolve();previous=json.loads(resume.read_bytes());replay_started=time.monotonic()
        for key in('modulus','source_catalog_sha256','source_fingerprint','parent_fingerprint',
                   'complete_parent_rows','current_count_forms','unimodular_minor_denominator',
                   'declared_cases','repeated_only','total_mass'):
            if previous.get(key)!=report[key]:raise ValueError('source-bound census checkpoint differs: '+key)
        if previous['proposal']is not None:raise ValueError('do not treat an unreviewed positive as an exhausted census')
        last_form=last_U=None
        for record in previous['cases']:
            if record.get('status')=='large_linear_space_not_enumerated_NOT_infeasibility':continue
            indices,flips=record['count_indices'],record['count_complements']
            if(len(indices)!=mass or len(flips)!=mass or any(type(j)is not int or not 0<=j<len(values)for j in indices)
               or any(type(v)is not int or v not in(0,1)for v in flips)):
                raise ValueError('aligned saved count recipe required')
            parts=[payload['forms'][j]if not flip else[3-payload['forms'][j][0],*[-v for v in payload['forms'][j][1:]]]
                   for j,flip in zip(indices,flips)]
            total=tuple(map(int,np.sum(parts,axis=0)))
            if total!=last_form:last_form,last_U=total,A@np.asarray(total,dtype=np.int64)
            checked=geometry(ctx,last_U,record['gap'],total_mass=mass)
            if checked!=record['geometry']:raise ValueError('saved GF2/domain certificate differs from fresh source replay')
            closed=checked['status']!='exact_GF2_affine_space'or not checked['productive_old_subsets']
            if not closed and record['height_enumeration_complete']:
                if checked['nullity']>12:raise ValueError('saved height enumeration exceeds its exact finite guard')
                candidates=[checked['particular']]
                for vector in checked['nullspace']:candidates.extend([w^vector for w in tuple(candidates)])
                if any(witness(ctx,last_U,record['gap'],word,total_mass=mass)is not None for word in candidates):
                    raise ValueError('saved negative height census contains a positive')
                closed=True
            if closed:
                key=(total,record['gap'])
                if key in reused:raise ValueError('duplicate saved exact recipe case')
                reused[key]=record
        report.update(resume=str(resume.relative_to(ROOT)),resume_sha256=sha(resume),
            exact_closed_cases_replayed=len(reused),resume_replay_seconds=time.monotonic()-replay_started,
            exact_closed_cases_reused=0,native_solver_state_restored=False)
    atomic_json(output,report);search_started=time.monotonic();stop=False
    for recipe_number,recipe in enumerate(recipes):
        for _once in range(1):
            total_form=np.asarray(recipe['total_form'],dtype=np.int64)
            U=A@total_form
            for gap in(range(2,8)if mass==5 else(2,3,4,5)):
                if time.monotonic()-search_started>60:stop=True;break
                cached=reused.get((tuple(map(int,total_form)),gap))
                if cached is not None:
                    report['cases'].append(copy.deepcopy(cached));report['exact_closed_cases_reused']+=1
                    continue
                result=geometry(ctx,U,gap,total_mass=mass)
                record=dict(count_indices=recipe['count_indices'],count_complements=recipe['count_complements'],gap=gap,geometry=result,
                            height_words_checked=0,height_enumeration_complete=False)
                report['cases'].append(record)
                if result['status']!='exact_GF2_affine_space':continue
                if not result['productive_old_subsets']:
                    record['status']='exact_no3plus_old_subset_in_full_linear_space';continue
                if result['nullity']>12:
                    record['status']='large_linear_space_not_enumerated_NOT_infeasibility';continue
                candidates=[result['particular']]
                for vector in result['nullspace']:candidates.extend([w^vector for w in tuple(candidates)])
                candidates.sort(key=lambda w:(-(w>>ctx['d']).bit_count(),w))
                for word in candidates:
                    if time.monotonic()-search_started>60 or report['height_words_checked']>=100000:
                        stop=True;break
                    report['height_words_checked']+=1;record['height_words_checked']+=1
                    found=witness(ctx,U,gap,word,total_mass=mass)
                    if found is None:continue
                    form=total_form+np.asarray(found['wire_form'],dtype=np.int64);form[0]+=gap-(3*mass-1)//2
                    record['winner']=dict(completion_word=word,**found,form=list(map(int,form)))
                    report['proposal']=propose(parent,payload,found['selected'],list(map(int,form)),
                        (gap,gap+1),found['affine_delta'],words)
                    report['status']='exact_free_wire_bridge_prototype_NEEDS_NEW_ambiguous_certificate'
                    stop=True;break
                if not stop:
                    record['height_enumeration_complete']=True
                    record['status']='exact_no_integer_Booleanwire_in_full_linear_space'
                if stop:break
            if stop:break
        # A complete final receipt is always written below. Periodic writes
        # prevent quadratic JSON-serialization work as the census grows.
        if recipe_number%32==0 or stop:atomic_json(output,report)
        if stop:break
    if report['proposal']is None:
        unresolved=[r for r in report['cases']if r.get('status')=='large_linear_space_not_enumerated_NOT_infeasibility'
                    or(r['geometry']['status']=='exact_GF2_affine_space'and r['geometry']['productive_old_subsets']
                       and not r['height_enumeration_complete'])]
        report['complete']=not stop and len(report['cases'])==report['declared_cases']and not unresolved
        report['status']=('exact_THIS_three_count_centered_free_wire_grammar_exhausted'if report['complete']
                          else'free_wire_census_unresolved_NOT_infeasibility')
    report.update(seconds=time.monotonic()-started,census_seconds=time.monotonic()-search_started)
    atomic_json(output,report)
    print('FREE_WIRE_CENSUS',modulus,report['status'],'cases',len(report['cases']),
          'height_words',report['height_words_checked'],'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--repeated-only',action='store_true');p.add_argument('--mass',type=int,default=3)
    p.add_argument('--resume',type=Path)
    a=p.parse_args();run(a.output.resolve(),a.modulus,repeated_only=a.repeated_only,mass=a.mass,resume=a.resume)

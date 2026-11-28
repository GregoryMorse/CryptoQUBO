"""Coefficient-free heuristic matching of verified six-coordinate cells.

For a globally nonnegative primitive q,the sum of its energies over the
complete good graph is zero IFF every good row is a zero. Precomputed
integer first/second moments make coordinate replacement and swaps cheap.
Zero-score hits are separately replayed and integer-safe compiled;positive
residual scores are NOT infeasibility certificates.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.small_cut_facets import cut_to_quadratic
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.search_projected_native_relation_cells import build_bank


def complement(q,mask):
    b=np.asarray([mask>>j&1 for j in range(6)],dtype=np.int64);s=1-2*b;J=np.zeros((6,6),dtype=np.int64)
    for(i,j),v in zip(combinations(range(6),2),q[6:-1]):J[i,j]=J[j,i]=v
    h=np.asarray(q[:6],dtype=np.int64);c=int(q[-1]+h@b+sum(int(v)*int(b[i])*int(b[j])for(i,j),v in zip(combinations(range(6),2),q[6:-1])))
    return tuple([*map(int,s*(h+J@b)),*(int(J[i,j]*s[i]*s[j])for i,j in combinations(range(6),2)),c])


def role_templates(representatives,technology):
    families={e['family']for e in technology['entries']if e['proved_outside_adjacent_root_sum_cone']}
    edges=tuple(combinations(range(7),2));where={p:i for i,p in enumerate(edges)};seen=set();result=[]
    cube=features(np.arange(64,dtype=np.uint64),6)[1].astype(np.int64)
    for rep in representatives['representatives']:
        if rep['class']not in families:continue
        for pivot in range(7):
            order=[pivot,*[i for i in range(7)if i!=pivot]]
            a=[rep['coefficients'][where[tuple(sorted((order[i],order[j])))]]for i,j in edges]
            original=cut_to_quadratic(a,rep['rhs'],7)
            for mask in range(64):
                q=complement(original,mask)
                if q[-1]<=0:continue
                if np.min(cube@np.asarray(q,dtype=np.int64))<0:raise ValueError('technology symmetry lost full primitive positivity')
                for slot in range(6):
                    # The correct row paired with the target differs ONLY
                    # in its mandatory anchor coordinate. q(e_slot)=0.
                    if q[slot]+q[-1]:continue
                    key=(q,slot)
                    if key in seen:continue
                    seen.add(key);result.append(dict(family=rep['class'],origin=pivot,switch_mask=mask,anchor_slot=slot,coefficients=q))
    return result


def quadratic_moments(good):
    G=np.asarray(good,dtype=np.int64)
    if G.ndim!=2 or len(G)>4096 or G.shape[1]>1024 or np.any((G!=0)&(G!=1)):raise ValueError('bounded Boolean feature dictionary required')
    # Products/sums are integers <=4096 and represented exactly in binary64.
    # They guide search only;a hit receives a separate direct integer audit.
    gram=np.rint(G.T.astype(float)@G.astype(float)).astype(np.int64)
    return G.sum(axis=0,dtype=np.int64),gram


def score(q,sums,gram,selected,rows):
    value=int(q[-1])*rows+sum(int(q[i])*int(sums[selected[i]])for i in range(6))
    value+=sum(int(v)*int(gram[selected[i],selected[j]])for(i,j),v in zip(combinations(range(6),2),q[6:-1]))
    if value<0:raise ValueError('nonnegative cell has a negative aggregate score')
    return value


def descend(q,slot,anchor,sums,gram,rows,selected,rng,deadline):
    selected=list(map(int,selected));J=np.zeros((6,6),dtype=np.int64)
    for(i,j),v in zip(combinations(range(6),2),q[6:-1]):J[i,j]=J[j,i]=v
    if selected[slot]!=anchor or len(set(selected))!=6:raise ValueError('distinct coordinates with fixed mandatory anchor required')
    current=score(q,sums,gram,selected,rows);plateau=0
    for _ in range(16):
        if not current or time.monotonic()>=deadline:break
        before=current
        for i in rng.permutation([j for j in range(6)if j!=slot]):
            values=int(q[i])*sums+gram[:,selected]@J[i]
            for j in range(6):
                if j!=i:values[selected[j]]=1<<50
            minimum=int(np.min(values));choices=np.flatnonzero(values==minimum);candidate=int(rng.choice(choices))
            selected[i]=candidate;current=score(q,sums,gram,selected,rows)
            if not current:break
        if not current:break
        # Pair swaps avoid the coordinate-descent permutation trap.
        swap=None;best=current
        for i,j in combinations([k for k in range(6)if k!=slot],2):
            trial=selected.copy();trial[i],trial[j]=trial[j],trial[i];cost=score(q,sums,gram,trial,rows)
            if cost<best:swap=trial;best=cost
        if swap is not None:selected=swap;current=best
        plateau=plateau+1 if current>=before else 0
        if plateau>=2:break
    return selected,current


def search(good,anchor,templates,*,seconds=50,seed=1163,initial=None,output=None):
    started=time.monotonic();deadline=started+seconds;sums,gram=quadratic_moments(good);rng=np.random.default_rng(seed)
    count=good.shape[1];best=None;per_role={};attempts=0
    while time.monotonic()<deadline:
        index=attempts%len(templates);template=templates[index];q=template['coefficients'];slot=template['anchor_slot']
        if initial is not None and attempts==0:selected=list(initial)
        elif index in per_role and attempts%4:
            selected=per_role[index][1].copy();choices=[i for i in range(6)if i!=slot]
            for i in rng.choice(choices,size=2,replace=False):
                available=[j for j in range(count)if j not in selected];selected[i]=int(rng.choice(available))
        else:
            selected=list(map(int,rng.choice([j for j in range(count)if j!=anchor],size=5,replace=False)));selected.insert(slot,anchor)
        selected,cost=descend(q,slot,anchor,sums,gram,len(good),selected,rng,deadline);attempts+=1
        if index not in per_role or cost<per_role[index][0]:per_role[index]=(cost,selected.copy())
        if best is None or cost<best['aggregate_good_energy']:
            best=dict(template=template,selected_features=selected.copy(),aggregate_good_energy=cost,attempt=attempts)
            if output:atomic_json(output,dict(status='heuristic_moment_match_unfinished_NOT_infeasibility',best=best,attempts=attempts,seconds=time.monotonic()-started))
        if not cost:break
    return dict(status='zero_aggregate_match_REQUIRES_direct_audit'if best and not best['aggregate_good_energy']else'heuristic_positive_residual_NOT_infeasibility',
                best=best,attempts=attempts,template_roles=len(templates),seconds=time.monotonic()-started,seed=seed)


def run(source,roots,checkpoint,representatives,technology,output,mode,seconds=60):
    if output.exists()or not 1<=seconds<=100:raise ValueError('fresh bounded technology-matching experiment required')
    native,wrong,forms=build_bank(source,roots,checkpoint,mode);F=np.asarray(forms,dtype=np.int64);n=native.shape[1]
    D=np.column_stack([np.ones(len(native),dtype=np.int64),native]);W=np.column_stack([np.ones(len(wrong),dtype=np.int64),wrong]);G=D@F.T;bad=W@F.T;target=18
    mandatory=np.flatnonzero(G[target]!=bad[target])
    if len(mandatory)!=1:raise ValueError('this matcher requires a uniquely forced target anchor')
    anchor=int(mandatory[0]);polarity=bad[target].copy();G^=polarity
    if np.any((G!=0)&(G!=1)):raise ValueError('non-Boolean source feature')
    templates=role_templates(json.loads(representatives.read_text()),json.loads(technology.read_text()))
    result=search(G,anchor,templates,seconds=seconds,output=output)
    result.update(format='cryptoqubo.nonroot-relation-moment-matching.v1',mode=mode,feature_forms=forms,feature_polarities=list(map(int,polarity)),
                  source_checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  root_dictionary_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),technology_sha256=hashlib.sha256(technology.read_bytes()).hexdigest(),
                  representatives_sha256=hashlib.sha256(representatives.read_bytes()).hexdigest(),target_row=target,mandatory_feature=anchor,
                  good_rows=len(G),feature_count=len(forms),public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if result['best'] and not result['best']['aggregate_good_energy']:
        chosen=result['best']['selected_features'];q=tuple(map(int,result['best']['template']['coefficients']))
        primitive_words=G[:,chosen]@np.asarray([1<<i for i in range(6)],dtype=np.int64)
        E=features(primitive_words.astype(np.uint64),6)[1].astype(np.int64)@np.asarray(q,dtype=np.int64)
        if np.any(E)or q[-1]<1:raise ValueError('zero moment score fails direct complete good/target audit')
        actual=[]
        for i in chosen:
            c,*row=map(int,F[i]);actual.append((1-c,tuple(-v for v in row))if polarity[i]else(c,tuple(row)))
        compiled,weights=extend_on_affine_forms(q,actual);audit=verify_integer_safe_substitution(q,actual,compiled,weights)
        goodwords=np.asarray([sum(int(v)<<i for i,v in enumerate(row))for row in native],dtype=np.uint64)
        badwords=np.asarray([sum(int(v)<<i for i,v in enumerate(row))for row in wrong],dtype=np.uint64)
        ZE=features(goodwords,n)[1].astype(np.int64)@np.asarray(compiled,dtype=np.int64);WE=features(badwords,n)[1].astype(np.int64)@np.asarray(compiled,dtype=np.int64)
        if np.any(ZE)or np.any(WE<0)or WE[target]<1:raise ValueError('native nonroot cell lost good graph or target exclusion')
        result.update(status='globally_nonnegative_nonroot_partial_cell_HIT_NOT_full_leaf',native_coefficients=list(compiled),domain_weights=list(weights),
                      scalar_identity_audit=audit,native_maxQ=max(map(abs,compiled)),covered_wrong_rows=list(map(int,np.flatnonzero(WE))),new_physical_variables=0)
    atomic_json(output,result);print(result['status'],'features',len(forms),'attempts',result['attempts'],'best aggregate',result['best']['aggregate_good_energy'],'maxQ',result.get('native_maxQ'),flush=True)


def control(output,technology):
    data=json.loads(technology.read_text());q=tuple(next(e['coefficients']for e in data['entries']if e['family']==6))
    cube=features(np.arange(64,dtype=np.uint64),6)[1].astype(np.int64);old=cube@np.asarray(q,dtype=np.int64);mask=int(np.flatnonzero(old>0)[0]);q=complement(q,mask)
    words=np.flatnonzero(cube@np.asarray(q,dtype=np.int64)==0);G=features(words.astype(np.uint64),6)[0].astype(np.int64)
    slot=next(i for i in range(6)if q[i]+q[-1]==0)
    template=dict(coefficients=q,anchor_slot=slot,family=6)
    result=search(G,slot,[template],seconds=2,initial=list(range(6)))
    if result['best']['aggregate_good_energy']:raise ValueError('nonroot moment identity control failed')
    # Verify the bitwise complement formula on all64points independently.
    original=tuple(next(e['coefficients']for e in data['entries']if e['family']==6))
    if not np.array_equal(cube@np.asarray(q,dtype=np.int64),(cube@np.asarray(original,dtype=np.int64))[np.arange(64)^mask]):raise ValueError('literal switching identity failed')
    atomic_json(output,dict(status='nonroot_moment_and_literal_switch_controls_passed',positive=result))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','roots','checkpoint'):p.add_argument('--'+name,type=Path)
    p.add_argument('--technology',type=Path,default=Path('compiler/data/six_coordinate_relation_cells.json'));p.add_argument('--representatives',type=Path,default=Path('compiler/data/smapo_cut7_orbit_representatives.json'))
    p.add_argument('--output',type=Path,required=True);p.add_argument('--mode',choices=('native','affine'),default='affine');p.add_argument('--seconds',type=float,default=60);p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output,a.technology)
    elif a.source and a.roots and a.checkpoint:run(a.source,a.roots,a.checkpoint,a.representatives,a.technology,a.output,a.mode,a.seconds)
    else:p.error('complete feature source or controls required')

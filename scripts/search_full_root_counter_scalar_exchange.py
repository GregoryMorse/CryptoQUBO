"""Exact counter-plus-scalar lookup over every AND/Maj of a full root pool.

Build one bounded NumPy hash index for all root triples. Hashes only screen;
every match is resolved in the full224bit quadratic quotient,then rechecked
with complete care truth and integer count ranges. No public catalog changes.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_short_count_counter_exchanges import PackedAffineReducer
from scripts.search_mixed_counter_scalar_exchange import quadratic_remainder_basis,full_quadratic_remainder,verify_mixed_phase
from scripts.search_cross_chart_affine_cells import QuadraticLookup
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def unpack(row):return int.from_bytes(row.tobytes(),'little')


def hash_rows(values):
    if values.dtype!=np.uint64 or values.shape[-1]!=4:raise ValueError('four exact quadratic quotient chunks required')
    result=values[...,0].copy()
    for j,r in((1,13),(2,29),(3,47)):
        v=values[...,j];result^=(v<<np.uint64(r))|(v>>np.uint64(64-r))
    return result


def scalar_hash_index(pair):
    """Bounded full AND and majority indexes;encoded indices have10bits each."""
    R=len(pair)
    if not 3<=R<=850 or pair.shape!=(R,R,4)or pair.dtype!=np.uint64:raise ValueError('finite complete root-pair table required')
    H=hash_rows(pair);i,j=np.triu_indices(R,1);and_hash=H[i,j];and_code=(i|(j<<10)).astype(np.uint32)
    order=np.argsort(and_hash,kind='quicksort');and_hash=and_hash[order];and_code=and_code[order]
    total=R*(R-1)*(R-2)//6;raw=np.empty(total,dtype=np.uint64);codes=np.empty(total,dtype=np.uint32);cursor=0
    for a in range(R-2):
        b,c=np.triu_indices(R-a-1,1);b+=a+1;c+=a+1;size=len(b)
        raw[cursor:cursor+size]=H[a,b]^H[a,c]^H[b,c]
        codes[cursor:cursor+size]=(a|(b<<10)|(c<<20)).astype(np.uint32);cursor+=size
    if cursor!=total:raise ValueError('full root-triple coverage count differs')
    order=np.argsort(raw,kind='quicksort').astype(np.uint32);sorted_hash=raw[order];del raw
    # Keeping indirect codes avoids another full400MB sorted-code allocation.
    return (and_hash,and_code),(sorted_hash,codes,order),dict(AND_pairs=len(and_hash),majority_triples=total,
        retained_hash_index_bytes=int(and_hash.nbytes+and_code.nbytes+sorted_hash.nbytes+codes.nbytes+order.nbytes))


def exact_scalar_hit(pair,target,codes,kind):
    for code in codes:
        code=int(code);a=code&1023;b=code>>10&1023
        if kind=='and':value=pair[a,b];ids=(a,b)
        else:
            c=code>>20&1023;value=pair[a,b]^pair[a,c]^pair[b,c];ids=(a,b,c)
        if np.array_equal(value,target):return ids
    return None


def scalar_matches(pair,targets,and_index,maj_index):
    found={};nonzero=np.flatnonzero(np.any(targets!=0,axis=1))
    for kind,index in(('and',and_index),('majority',maj_index)):
        active=np.asarray([int(i)for i in nonzero if int(i)not in found],dtype=np.int64)
        if not len(active):break
        hashes=hash_rows(targets[active]);keys=index[0];positions=np.searchsorted(keys,hashes)
        hits=np.flatnonzero((positions<len(keys))&(keys[np.minimum(positions,len(keys)-1)]==hashes))
        for at in hits:
            left,right=np.searchsorted(keys,hashes[at],side='left'),np.searchsorted(keys,hashes[at],side='right')
            codes=index[1][int(left):int(right)]if kind=='and'else index[1][index[2][int(left):int(right)]]
            ids=exact_scalar_hit(pair,targets[active[at]],codes,kind)
            if ids is not None:found[int(active[at])]=(kind,ids)
    return found


def classify_costs(A,N,minor,counter_forms,cq,root_forms,pair,and_index,maj_index,path,metadata):
    count=len(counter_forms);matches=scalar_matches(pair,cq,and_index,maj_index)
    costs=np.full(count,2,dtype=np.uint8);scalar=np.zeros_like(counter_forms);phases=np.zeros_like(counter_forms,dtype=np.uint8)
    indices=np.full((count,3),-1,dtype=np.int16);kinds=np.full(count,2,dtype=np.int8)
    affine=np.flatnonzero(~np.any(cq!=0,axis=1));costs[affine]=0;kinds[affine]=-1
    for at,(kind,ids)in matches.items():
        scalar[at]=root_forms[list(ids)].astype(np.int64).sum(axis=0);costs[at]=1;kinds[at]=int(kind=='majority');indices[at,:len(ids)]=ids
    selected=np.flatnonzero(costs<2)
    for start in range(0,len(selected),512):
        ids=selected[start:start+512];S=A@counter_forms[ids].T;T=A@scalar[ids].T
        if np.any((T<0)|(T>3)):raise ValueError('classified scalar count leaves the actual care0..3domain')
        h=((S//2)&1)^((S//4)&1);residual=h^(T//2);phase=N@residual[minor]%2
        if not np.array_equal(A@phase%2,residual):raise ValueError('classified one-state cell differs from counter output class')
        phases[ids]=phase.T.astype(np.uint8)
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():raise ValueError('fresh immutable technology cost bank required')
    meta=dict(format='cryptoqubo.verified-count-technology-costs.v1',**metadata,
        affine_cost0=int(np.sum(costs==0)),scalar_cost1=int(np.sum(costs==1)),counter_cost2=int(np.sum(costs==2)),
        costs_are_verified_upper_bounds_NOT_global_lower_bounds=True,public_modular_catalog_mutated=False)
    np.savez_compressed(path,quotients=cq,count_forms=counter_forms,scalar_forms=scalar,costs=costs,
        equivalent_scalar_phase=phases,scalar_root_indices=indices,kinds=kinds,metadata=np.asarray(json.dumps(meta)))
    return dict(path=path.as_posix(),sha256=sha(path),**{k:meta[k]for k in('affine_cost0','scalar_cost1','counter_cost2')})


def run(source,problem,carry,counter_bank,pair_bank,output,*,seconds=220,classification_output=None):
    if not 30<=seconds<=260:raise ValueError('bounded complete-root mixed lookup required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());known=json.loads(carry.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];C=f['C'];meta=json.loads(str(f['metadata']))
    g=promoted_geometry(data['parent_base'])
    if(meta['source_sha256']!=sha(source)or not np.array_equal(A,np.asarray([[1,*(w>>j&1 for j in range(data['inputs']))]for w in data['input_words']],dtype=np.int64))
            or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))or not np.array_equal(A@N,C)
            or tuple(g['words'])!=tuple(data['input_words'])or g['carry']!=bit_column(data['carry_bits'])
            or known['parent_carry_sha256']!=data['source_parent_carry_sha256']):raise ValueError('fresh actual source care and integer minor required')
    with np.load(counter_bank,allow_pickle=False)as f:
        counter_q=f['quotients'];counter_forms=f['count_forms'];target_q=f['targets'];masks=f['subset_masks'];counter_meta=json.loads(str(f['metadata']))
    if(counter_meta['source_sha256']!=sha(source)or counter_meta['problem_sha256']!=sha(problem)or counter_meta['carry_sha256']!=sha(carry)
            or len(counter_forms)>30000 or len(counter_forms)!=len(counter_q)):
        raise ValueError('bounded source-bound counter bank required')
    with np.load(pair_bank,allow_pickle=False)as f:pair=f['pair'];forms=f['root_forms'];pair_meta=json.loads(str(f['metadata']))
    if(pair_meta['source_sha256']!=sha(source)or pair_meta['source_root_problem_sha256']!=sha(problem)
            or pair_meta['root_result_sha256']!=counter_meta['roots_sha256']):raise ValueError('complete root pool and counter source differ')
    root_values=A@forms.T
    if np.any((root_values!=0)&(root_values!=1)):raise ValueError('complete root pool contains a non-Boolean care function')
    old=[]
    for cell in known['cells']:
        coeff=np.asarray([sum(c for c,_ in cell['forms']),*(sum(row[j]for _,row in cell['forms'])for j in range(A.shape[1]-1))],dtype=np.int64)
        S=A@coeff
        if np.any((S<0)|(S>3)):raise ValueError('known teacher cell is not0..3')
        old.append(S//2)
    old=np.asarray(old,dtype=np.int64).T;reducer=PackedAffineReducer(A)
    expected=np.column_stack([old@np.asarray([int(mask)>>j&1 for j in range(old.shape[1])],dtype=np.int64)%2 for mask in masks])
    if not np.array_equal(reducer.reduce(expected),target_q)or any(int(mask).bit_count()<4 for mask in masks):raise ValueError('old target functions changed')
    basis=quadratic_remainder_basis(A);pivots=sorted(v[0].bit_length()-1 for v in basis)
    project=lambda q:sum((q>>p&1)<<i for i,p in enumerate(pivots))
    if len(pivots)!=224 or len(BinarySpan(project(v)for _,v in basis).basis)!=224:raise ValueError('exact quadratic projection is not injective')
    for start in range(0,len(counter_forms),1024):
        S=A@counter_forms[start:start+1024].T
        if np.any((S<0)|(S>7)):raise ValueError('exported counter leaves actual care0..7')
        h=((S//2)&1)^((S//4)&1)
        if not np.array_equal(reducer.reduce(h),counter_q[start:start+1024]):raise ValueError('exported counter truth differs on actual care')
    for row in counter_q:
        if full_quadratic_remainder(unpack(row),basis):raise ValueError('counter is outside the full quadratic care space')
    # Rebuild every root-pair quotient from actual affine coefficient masks.
    columns=[bit_column(A[:,j])for j in range(1,A.shape[1])];affine=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]))
    table=np.zeros((len(columns),len(columns),4),dtype=np.uint64)
    for i,j in combinations(range(len(columns)),2):
        value=project(affine.reduce(columns[i]&columns[j])[0]);table[i,j]=table[j,i]=[(value>>(64*k))&((1<<64)-1)for k in range(4)]
    lookup=QuadraticLookup(table);root_masks=np.asarray([sum((int(v)&1)<<j for j,v in enumerate(row[1:]))for row in forms],dtype=np.uint64)
    if np.any(lookup.evaluate(root_masks)):raise ValueError('real Boolean root does not have zero quadratic refinement')
    flat=pair.reshape(-1,4);R=len(forms)
    for start in range(0,len(flat),8192):
        at=np.arange(start,min(start+8192,len(flat)));wanted=lookup.evaluate(root_masks[at//R]^root_masks[at%R])
        if not np.array_equal(wanted,flat[start:start+8192]):raise ValueError('root pair bank differs from freshly rebuilt bilinear identity')
    def packed_projection(rows):
        values=[project(unpack(row))for row in rows]
        return np.asarray([[(v>>(64*k))&((1<<64)-1)for k in range(4)]for v in values],dtype=np.uint64)
    cq=packed_projection(counter_q);tq=packed_projection(target_q)
    result=dict(format='cryptoqubo.complete-root-mixed-counter-scalar-search.v1',status='full_root_mixed_search_unresolved_NOT_infeasibility',
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),counter_bank_sha256=sha(counter_bank),pair_bank_sha256=sha(pair_bank),
        counter_functions=len(cq),scalar_roots=R,old_target_classes=len(tq),actual_care_rows=len(A),
        all_counter_functions_and_root_pair_entries_freshly_verified=True,projected_care_bits=224,
        queried_counter_functions=0,queried_target_functions=0,hash_hits=0,false_hash_hits=0,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='This complete exported counter grammar plus every AND2/Maj3 of the supplied848Boolean-affine roots;not arbitrary scalar cells,all counters,or general QUBOs.')
    atomic_json(output,result);and_index,maj_index,index_info=scalar_hash_index(pair);result.update(index_info,index_build_seconds=time.monotonic()-started)
    if classification_output is not None:
        result['technology_cost_bank']=classify_costs(A,N,minor,counter_forms,cq,forms,pair,and_index,maj_index,classification_output,
            dict(source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),
                 counter_bank_sha256=sha(counter_bank),pair_bank_sha256=sha(pair_bank),quadratic_quotient_bits=224))
        result.update(status='verified_conditional_cell_cost_upper_bounds_NOT_a_modular_leaf',seconds=time.monotonic()-started)
        atomic_json(output,result);print(result['technology_cost_bank'],flush=True);return result
    found=False
    for start in range(0,len(cq),256):
        if time.monotonic()>=deadline:break
        targets=(cq[start:start+256,None,:]^tq[None,:,:]).reshape(-1,4);hashes=hash_rows(targets)
        for kind,index in(('and',and_index),('majority',maj_index)):
            keys=index[0];positions=np.searchsorted(keys,hashes);bounded=np.minimum(positions,len(keys)-1)
            hits=np.flatnonzero((positions<len(keys))&(keys[bounded]==hashes));result['hash_hits']+=len(hits)
            for at in hits:
                value=hashes[at];left,right=np.searchsorted(keys,value,side='left'),np.searchsorted(keys,value,side='right')
                codes=index[1][int(left):int(right)]if kind=='and'else index[1][index[2][int(left):int(right)]]
                ids=exact_scalar_hit(pair,targets[at],codes,kind)
                if ids is None:result['false_hash_hits']+=1;continue
                counter_index=start+int(at)//len(tq);mask=int(masks[int(at)%len(tq)]);scalar=forms[list(ids)].astype(np.int64).sum(axis=0)
                phase=verify_mixed_phase(A,N,minor,old,counter_forms[counter_index],scalar,mask)
                result.update(status='verified_mixed_counter_scalar_exchange_REQUIRES_native_compilation',
                    coupled_counter_form=list(map(int,counter_forms[counter_index])),scalar_count_form=list(map(int,scalar)),
                    scalar_kind=kind,scalar_root_indices=ids,counter_bank_index=counter_index,
                    selected_old_outputs=[j for j in range(old.shape[1])if mask>>j&1],physical_affine_phase=list(map(int,phase)),
                    outputs=old.shape[1]-mask.bit_count()+3,strict_new_output_saving=mask.bit_count()-3,
                    all_actual_care_count_range_and_output_parity_checked=True)
                found=True;break
            if found:break
        result['queried_counter_functions']=min(start+256,len(cq));result['queried_target_functions']=result['queried_counter_functions']*len(tq)
        result['seconds']=time.monotonic()-started;atomic_json(output,result)
        if found:break
    else:result['status']='complete_generated_counter_plus_full_root_scalar_scan_no_gain'
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','counter_functions','queried_target_functions','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','counter-bank','pair-bank','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=220)
    p.add_argument('--classification-output',type=Path)
    a=p.parse_args();run(a.source,a.problem,a.carry,a.counter_bank,a.pair_bank,a.output,seconds=a.seconds,classification_output=a.classification_output)

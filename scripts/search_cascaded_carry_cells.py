"""Search two-level cells without assuming their intermediate is affine.

First compute u=floor(S/2),0<=S<=3 on the parent care. Then compute
v=AND(u,a) or Maj(u,a,b),with a,b any verified affine Boolean roots.
The decoder uses u XOR v. Quadratic membership of the latter is tested
exactly: products u*a,u*b must have equal remainders modulo all degree<=2
care functions. This avoids enumerating all root pairs just to reject them.
No maxQ2 or uniform compiler assertion follows from this finite search.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_short_count_counter_exchanges import PackedAffineReducer
from scripts.search_mixed_counter_scalar_exchange import quadratic_remainder_basis
from scripts.search_full_root_counter_scalar_exchange import hash_rows
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def pack_columns(values):
    values=np.asarray(values,dtype=np.uint8)
    if values.ndim!=2 or not np.isin(values,(0,1)).all():raise ValueError('Boolean truth matrix required')
    raw=np.packbits(values.T,axis=1,bitorder='little')
    padded=np.zeros((values.shape[1],8*((len(values)+63)//64)),dtype=np.uint8)
    padded[:,:raw.shape[1]]=raw
    return padded.view(np.uint64)


def cascade_truth(A,form,roots,a,b,flip):
    S=A@form
    if np.any((S<0)|(S>3)):raise ValueError('first count outside0..3')
    u=S//2;x=roots[:,a]
    if flip:x=1-x
    T=u+x if b<0 else u+x+roots[:,b]
    if np.any((T<0)|(T>3)):raise ValueError('cascaded count outside0..3')
    return u,T//2


def verify_exchange(A,N,minor,carry_bits,bank,seed,root_forms,desc,mask,extra=None,reuse=False):
    g,a,b,flip=desc;old=[index for j,index in enumerate(seed)if not(mask>>j&1)]
    output_forms=[bank['scalar_forms'][index].copy()for index in old]
    if extra is not None:output_forms.append(bank['scalar_forms'][extra].copy())
    root_values=A@root_forms.T
    if np.any((root_values!=0)&(root_values!=1)):raise ValueError('second-cell root not Boolean')
    u,v=cascade_truth(A,bank['scalar_forms'][g],root_values,a,b,flip)
    outputs=[];terms=[];inputs=A.shape[1]-1
    if reuse and g not in old:raise ValueError('reuse requires an actually retained old scalar')
    for form in output_forms if reuse else [*output_forms,bank['scalar_forms'][g]]:
        S=A@form
        if np.any((S<0)|(S>3)):raise ValueError('retained count outside0..3')
        axis=len(outputs);outputs.append(S//2)
        terms.append((int(form[0]),list(map(int,form[1:])),[(axis,-2)]))
    u_axis=old.index(g)if reuse else len(outputs)-1
    form=root_forms[a].copy()
    if flip:form=-form;form[0]+=1
    if b>=0:form=form+root_forms[b]
    v_axis=len(outputs);outputs.append(v)
    terms.append((int(form[0]),list(map(int,form[1:])),[(u_axis,1),(v_axis,-2)]))
    if not np.array_equal(outputs[u_axis],u):raise ValueError('cascaded first state mismatch')
    if len(outputs)>=len(seed):raise ValueError('not a strict state saving')
    residual=np.bitwise_xor.reduce(np.asarray(outputs,dtype=np.int64),axis=0)^carry_bits
    phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('cascade does not encode the full arithmetic carry')
    width=inputs+len(outputs);q=[0]*(width*(width+1)//2+1);equations=[]
    for c,row,axes in terms:
        full=[*row,*([0]*len(outputs))]
        for axis,value in axes:full[inputs+axis]+=value
        q=[a+b for a,b in zip(q,adjacent_root_penalty(c,full))]
        equations.append(dict(constant=c,input_coefficients=row,output_terms=axes))
    return dict(outputs=len(outputs),physical_affine_phase=list(map(int,phase)),integer_equation_terms=equations,
        integer_cell=dict(coefficients=q),all_actual_care_ranges_and_carry_parity_verified=True,
        global_nonnegativity_by_integer_adjacent_root_identities=True,
        retained_first_state_reused_without_duplication=reuse)


def run(source,problem,carry,cost_bank,pair_bank,pair_audit,seed_report,output,*,maximum_seeds=40,seconds=100,maximum_functions=150000,emit_conditional_bank=None,include_free_scalars=False):
    if not 8<=maximum_seeds<=512 or not 10<=seconds<=180:raise ValueError('bounded cascaded search required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());known=json.loads(carry.read_text());saved=json.loads(seed_report.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    with np.load(cost_bank,allow_pickle=False)as f:bank={k:f[k]for k in f.files if k!='metadata'};bm=json.loads(str(f['metadata']))
    with np.load(pair_bank,allow_pickle=False)as f:pair=f['pair'];forms=f['root_forms'];pm=json.loads(str(f['metadata']))
    previous_pair_audit=json.loads(pair_audit.read_text())
    if(meta['source_sha256']!=sha(source)or bm['source_sha256']!=sha(source)or bm['problem_sha256']!=sha(problem)
            or bm['carry_sha256']!=sha(carry)or pm['source_sha256']!=sha(source)or pm['source_root_problem_sha256']!=sha(problem)
            or saved['technology_bank_sha256']!=sha(cost_bank)
            or previous_pair_audit['pair_bank_sha256']!=sha(pair_bank)
            or not previous_pair_audit['all_counter_functions_and_root_pair_entries_freshly_verified']
            or previous_pair_audit['source_sha256']!=sha(source)
            or previous_pair_audit['problem_sha256']!=sha(problem)
            or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))):
        raise ValueError('matching actual-care roots,weighted bank,and teacher required')
    roots=A@forms.T
    if np.any((roots!=0)&(roots!=1)):raise ValueError('Boolean root full-care replay failed')
    root_packed=pack_columns(roots)
    reducer=PackedAffineReducer(A);basis=quadratic_remainder_basis(A);pivots=sorted(p.bit_length()-1 for p,_ in basis)
    if len(pivots)!=224:raise ValueError('reviewed complete quadratic quotient required')
    qb=[(p.bit_length()-1,np.asarray([(row>>(64*j))&((1<<64)-1)for j in range(reducer.chunks)],dtype=np.uint64))for p,row in basis]
    def project(rows):
        out=np.zeros((len(rows),4),dtype=np.uint64)
        for j,p in enumerate(pivots):out[:,j//64]|=((rows[:,p//64]>>np.uint64(p%64))&1)<<np.uint64(j%64)
        return out
    def remainder(rows):
        out=rows.copy()
        for p,row in qb:
            active=((out[:,p//64]>>np.uint64(p%64))&1).astype(bool);out[active]^=row
        return out
    seed=saved['known_seed_indices'];old=[]
    for index in seed:
        S=A@bank['scalar_forms'][index]
        if np.any((S<0)|(S>3)):raise ValueError('known seed count range failed')
        old.append(S//2)
    old=np.asarray(old,dtype=np.int64).T;carry_bits=np.asarray(data['carry_bits'],dtype=np.int64)
    r=np.bitwise_xor.reduce(old,axis=1)^carry_bits;phase=N@r[minor]%2
    if not np.array_equal(A@phase%2,r):raise ValueError('known carry lost complete care identity')
    masks=[mask for mask in range(1,1<<len(seed))if mask.bit_count()>=3]
    tq=project(reducer.reduce(np.column_stack([old@np.asarray([mask>>j&1 for j in range(len(seed))])%2 for mask in masks])))
    wanted={row.tobytes():mask for row,mask in sorted(zip(tq,masks),key=lambda z:int(z[1]).bit_count())}
    scalar=np.flatnonzero(bank['costs']==1);Q=bank['quotients'];existing={row.tobytes()for row in Q}
    target=np.bitwise_xor.reduce(Q[seed],axis=0)
    # Deterministic relevance ranking,not a completeness claim about all seeds.
    overlap=[int.from_bytes((Q[i]&target).tobytes(),'little').bit_count()for i in scalar]
    ordered=sorted(zip(overlap,map(int,scalar)),reverse=True)
    chosen=list(dict.fromkeys([*seed,*(i for _,i in ordered)]))[:maximum_seeds]
    if emit_conditional_bank is not None and chosen!=seed:raise ValueError('conditional fanout export requires exactly the eight retained teacher controls')
    exported_q=[];exported_desc=[]
    candidates={};tested=0;pairs_considered=0;all_done=True;gain=None;storage_capped=False;retained_reuse_queries=0
    for pos,g in enumerate(chosen):
        if time.monotonic()>=deadline:all_done=False;break
        S=A@bank['scalar_forms'][g]
        if np.any((S<0)|(S>3)):raise ValueError('seed scalar outside care0..3')
        u=S//2;ug=np.packbits(u.astype(np.uint8),bitorder='little').view(np.uint64)
        if not np.array_equal(project(reducer.reduce(u[:,None]))[0],Q[g]):raise ValueError('seed scalar quotient binding failed')
        product=reducer.reduce_packed(root_packed&ug);pq=project(product);rem=remainder(product);groups={}
        for i,row in enumerate(rem):groups.setdefault(row.tobytes(),[]).append(i)
        reuse_wanted={}
        if g in seed:
            axis=seed.index(g)
            for mask in range(1,1<<len(seed)):
                if mask>>axis&1 or mask.bit_count()<2:continue
                code=np.bitwise_xor.reduce(Q[[index for j,index in enumerate(seed)if mask>>j&1]],axis=0)
                key=code.tobytes()
                if key not in reuse_wanted or mask.bit_count()>reuse_wanted[key].bit_count():reuse_wanted[key]=mask
        saved_at_start=len(candidates);per_seed_limit=max(1,maximum_functions//len(chosen))
        seed_q=[];seed_desc=[]
        def retain(codes,aa,bb):
            nonlocal gain,pairs_considered,storage_capped,retained_reuse_queries
            pairs_considered+=len(codes)
            if emit_conditional_bank is not None:
                for flip in (False,True):
                    seed_q.append(codes^Q[g]if flip else codes)
                    seed_desc.append(np.column_stack([np.full(len(codes),seed.index(g)),aa,bb,np.full(len(codes),int(flip))]).astype(np.int32))
                return
            for flip in (False,True):
                values=codes^Q[g]if not flip else codes
                for code,a,b in zip(values,aa,bb):
                    key=code.tobytes();desc=(g,int(a),int(b),flip)
                    # For a reused u the output code is v,not u XOR v.
                    reuse_code=code^Q[g];reuse_mask=reuse_wanted.get(reuse_code.tobytes())
                    retained_reuse_queries+=bool(reuse_wanted)
                    if reuse_mask is not None:
                        audit=verify_exchange(A,N,minor,carry_bits,bank,seed,forms,desc,reuse_mask,reuse=True)
                        gain=dict(cascade_descriptor=desc,old_target_mask=reuse_mask,**audit);return
                    mask=wanted.get(key)
                    if mask is not None:
                        audit=verify_exchange(A,N,minor,carry_bits,bank,seed,forms,desc,mask)
                        gain=dict(cascade_descriptor=desc,old_target_mask=mask,**audit);return
                    if key not in existing and key not in candidates:
                        if len(candidates)>=maximum_functions or len(candidates)-saved_at_start>=per_seed_limit:
                            storage_capped=True;continue
                        candidates[key]=desc
        valid=np.asarray([i for i,row in enumerate(rem)if not np.any(row)],dtype=int)
        retain(pq[valid],valid,np.full(len(valid),-1,dtype=int))
        if gain is not None:break
        for group in groups.values():
            if len(group)<2:continue
            a,b=np.triu_indices(len(group),1);ids=np.asarray(group);a=ids[a];b=ids[b]
            retain(pair[a,b]^pq[a]^pq[b],a,b)
            if gain is not None:break
        tested=pos+1
        if emit_conditional_bank is not None:
            rows=np.concatenate(seed_q);desc=np.concatenate(seed_desc)
            unique,first=np.unique(rows,axis=0,return_index=True)
            exported_q.append(unique);exported_desc.append(desc[first])
        if gain is not None:break
    # One extra existing scalar costs1;test every old subset of size>=4.
    scalar_hash=hash_rows(Q[scalar]);order=np.argsort(scalar_hash);keys=scalar_hash[order]
    items=list(candidates.items());mixed=0;eligible=[(row,mask)for row,mask in zip(tq,masks)if mask.bit_count()>=4]
    if gain is None:
        T=np.asarray([q for q,_ in eligible]);M=[mask for _,mask in eligible]
        for start in range(0,len(items),64):
            if time.monotonic()>=deadline:all_done=False;break
            block=items[start:start+64];rows=np.asarray([np.frombuffer(key,dtype=np.uint64)for key,_ in block]);queries=(rows[:,None,:]^T[None,:,:]).reshape(-1,4)
            hashes=hash_rows(queries);positions=np.searchsorted(keys,hashes);mixed+=len(queries)
            hits=np.flatnonzero((positions<len(keys))&(keys[np.minimum(positions,len(keys)-1)]==hashes))
            for at in hits:
                left,right=np.searchsorted(keys,hashes[at],side='left'),np.searchsorted(keys,hashes[at],side='right')
                for where in range(int(left),int(right)):
                    extra=int(scalar[order[where]])
                    if not np.array_equal(Q[extra],queries[at]):continue
                    index,mask_at=divmod(int(at),len(T));desc=block[index][1];mask=M[mask_at]
                    audit=verify_exchange(A,N,minor,carry_bits,bank,seed,forms,desc,mask,extra)
                    gain=dict(cascade_descriptor=desc,extra_scalar_index=extra,old_target_mask=mask,**audit);break
                if gain is not None:break
            if gain is not None:break
    result=dict(format='cryptoqubo.cascaded-two-cell-carry-search.v1',status='bounded_cascaded_scan_no_gain',
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(cost_bank),
        pair_bank_sha256=sha(pair_bank),selected_seed_indices=chosen,seeds_completed=tested,
        verified_roots=len(forms),candidate_pair_checks=pairs_considered,new_two_state_function_classes=len(candidates),
        extra_scalar_exact_complement_queries=mixed,
        retained_first_state_reuse_queries=retained_reuse_queries,
        complete_selected_seed_direct_replacement_grammar=emit_conditional_bank is None and all_done and gain is None and tested==len(chosen),
        complete_selected_seed_extra_scalar_grammar=emit_conditional_bank is None and all_done and not storage_capped and gain is None and tested==len(chosen),
        bounded_diverse_function_storage=storage_capped,
        inherited_full_root_pair_audit_sha256=sha(pair_audit),
        general_all_cascades_or_QUBO_impossibility_NOT_claimed=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if gain is not None:result.update(status='verified_cascaded_carry_REQUIRES_native_composition',**gain)
    if emit_conditional_bank is not None:
        if emit_conditional_bank.exists():raise ValueError('fresh conditional fanout bank required')
        rows=np.concatenate(exported_q);desc=np.concatenate(exported_desc)
        if include_free_scalars:
            free=np.flatnonzero(bank['costs']==1)
            rows=np.concatenate([rows,Q[free]])
            desc=np.concatenate([desc,np.column_stack([np.full(len(free),len(seed)),free,np.full(len(free),-2),np.zeros(len(free))]).astype(np.int32)])
        bank_meta=dict(format='cryptoqubo.conditional-retained-state-cells.v1',source_sha256=sha(source),problem_sha256=sha(problem),
            carry_sha256=sha(carry),technology_bank_sha256=sha(cost_bank),pair_bank_sha256=sha(pair_bank),
            complete_eight_control_root_gate_grammar=tested==len(seed)and all_done,
            additional_verified_free_one_state_cells=int(len(free))if include_free_scalars else 0,
            all_second_cells_are_AND_or_Maj_of_one_retained_control_and_verified_free_roots=True,
            conditional_cost_is_one_ONLY_when_controller_is_retained=True,public_modular_catalog_mutated=False)
        emit_conditional_bank.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(emit_conditional_bank,quotients=rows,descriptors=desc,root_forms=forms,seed_forms=bank['scalar_forms'][seed],free_scalar_forms=bank['scalar_forms'],metadata=np.asarray(json.dumps(bank_meta)))
        result.update(status='conditional_retained_state_cell_bank_exported',conditional_bank=dict(path=emit_conditional_bank.as_posix(),sha256=sha(emit_conditional_bank),functions=len(rows),metadata=bank_meta))
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','seeds_completed','new_two_state_function_classes','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','cost-bank','pair-bank','pair-audit','seed-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-seeds',type=int,default=40);p.add_argument('--seconds',type=float,default=100)
    p.add_argument('--emit-conditional-bank',type=Path)
    p.add_argument('--include-free-scalars',action='store_true')
    a=p.parse_args();run(a.source,a.problem,a.carry,a.cost_bank,a.pair_bank,a.pair_audit,a.seed_report,a.output,maximum_seeds=a.maximum_seeds,seconds=a.seconds,emit_conditional_bank=a.emit_conditional_bank,include_free_scalars=a.include_free_scalars)

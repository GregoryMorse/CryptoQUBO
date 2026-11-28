"""Price the complete AND/Maj root family against an exact capacity dual.

Weighted signature lookup tables evaluate all101mmajorities cheaply.
The maximum pricing violation is exhaustive;retained columns are an explicit
bounded diverse top-score shortlist,not the entire priced family. New cells
are integer-root globally nonnegative one-state counts,fully checked on care.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_weighted_carry_capacity import check_capacity
from scripts.search_short_count_counter_exchanges import PackedAffineReducer
from scripts.search_mixed_counter_scalar_exchange import quadratic_remainder_basis
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def capacity_signatures(pair,rows):
    if len(rows)>224:raise ValueError('reviewed signature capacity supports at most224nonzero dual rows')
    result=np.zeros((*pair.shape[:-1],(len(rows)+7)//8),dtype=np.uint8)
    for j,bit in enumerate(rows):result[...,j//8]|=(((pair[...,bit//64]>>np.uint64(bit%64))&np.uint64(1)).astype(np.uint8))<<np.uint8(j%8)
    return result


def capacity_tables(weights):
    return[np.asarray([sum(weights[j]*((mask>>(j-start))&1)for j in range(start,min(start+8,len(weights))))for mask in range(256)],dtype=np.int64)
           for start in range(0,len(weights),8)]


def signature_scores(signatures,tables):
    if signatures.shape[-1]!=len(tables):raise ValueError('complete bytewise weighted capacity signature required')
    result=np.zeros(signatures.shape[:-1],dtype=np.int64)
    for j,table in enumerate(tables):result+=table[signatures[...,j]]
    return result


def run(source,problem,cost_bank,capacity,seed_report,pair_bank,pair_audit,output,bank_output,*,maximum_columns=4096,seconds=90):
    started=time.monotonic();deadline=started+seconds
    if not 128<=maximum_columns<=8192 or not 20<=seconds<=150:raise ValueError('bounded capacity-pricing budget required')
    data=json.loads(source.read_text());cert=json.loads(capacity.read_text());seed=json.loads(seed_report.read_text());audited=json.loads(pair_audit.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];meta=json.loads(str(f['metadata']))
    with np.load(cost_bank,allow_pickle=False)as f:bank={k:f[k]for k in f.files if k!='metadata'};old_meta=json.loads(str(f['metadata']))
    with np.load(pair_bank,allow_pickle=False)as f:pair=f['pair'];forms=f['root_forms'];pair_meta=json.loads(str(f['metadata']))
    if(cert['status']!='exact_nonnegative_capacity_certificate_verified_FOR_THIS_BANK'or cert['technology_bank_sha256']!=sha(cost_bank)
            or seed['technology_bank_sha256']!=sha(cost_bank)or old_meta['source_sha256']!=sha(source)
            or old_meta['problem_sha256']!=sha(problem)or meta['source_sha256']!=sha(source)
            or pair_meta['source_sha256']!=sha(source)or pair_meta['source_root_problem_sha256']!=sha(problem)
            or audited['pair_bank_sha256']!=sha(pair_bank)or not audited['all_counter_functions_and_root_pair_entries_freshly_verified']):
        raise ValueError('exact capacity,complete pair audit,and source bindings required')
    target=np.bitwise_xor.reduce(bank['quotients'][seed['known_seed_indices']],axis=0)
    rows=cert['capacity_rows'];weights=cert['capacity_weights'];D=cert['capacity_denominator']
    exact=check_capacity(bank['quotients'],bank['costs'],target,rows,weights,D)
    root_values=A@forms.T
    if np.any((root_values!=0)&(root_values!=1)):raise ValueError('root pool is not Boolean on the entire source care')
    R=len(forms);signatures=capacity_signatures(pair,rows);tables=capacity_tables(weights);candidates={};violations=0;maximum=0;trials=0
    def retain(values,scores,ids,kind,count):
        nonlocal violations,maximum,trials
        trials+=len(scores);maximum=max(maximum,int(scores.max(initial=0)));violations+=int(np.count_nonzero(scores>D))
        valid=np.flatnonzero(scores>D)
        if not len(valid):return
        if len(valid)>count:valid=valid[np.argpartition(scores[valid],-count)[-count:]]
        for at in valid:
            indices=ids(int(at));q=pair[indices[0],indices[1]].copy()
            if len(indices)==3:q^=pair[indices[0],indices[2]]^pair[indices[1],indices[2]]
            key=q.tobytes();score=int(scores[at]);prior=candidates.get(key)
            if prior is None or score>prior[0]:candidates[key]=(score,kind,indices,q)
        if len(candidates)>2*maximum_columns:
            keep=sorted(candidates,key=lambda key:(-candidates[key][0],key))[:maximum_columns];keep=set(keep)
            for key in list(candidates):
                if key not in keep:del candidates[key]
    i,j=np.triu_indices(R,1);sig=signatures[i,j];score=signature_scores(sig,tables)
    retain(sig,score,lambda at:(int(i[at]),int(j[at])),'and',1024)
    complete=True
    for a in range(R-2):
        if time.monotonic()>=deadline:complete=False;break
        b,c=np.triu_indices(R-a-1,1);b+=a+1;c+=a+1;sig=signatures[a,b]^signatures[a,c]^signatures[b,c]
        score=signature_scores(sig,tables)
        retain(sig,score,lambda at,a=a,b=b,c=c:(a,int(b[at]),int(c[at])),'majority',16)
    chosen=sorted(candidates.values(),key=lambda v:(-v[0],v[1],v[2]))[:maximum_columns]
    existing={row.tobytes():i for i,row in enumerate(bank['quotients'])};new=[];reducer=PackedAffineReducer(A);basis=quadratic_remainder_basis(A)
    pivots=sorted(p.bit_length()-1 for p,_ in basis);project=lambda v:sum((v>>p&1)<<j for j,p in enumerate(pivots))
    for score,kind,ids,q in chosen:
        if q.tobytes()in existing:
            if bank['costs'][existing[q.tobytes()]]>1:raise ValueError('violator contradicts complete one-state classification')
            raise ValueError('violator contradicts exact capacity certificate for an existing one-state column')
        form=forms[list(ids)].astype(np.int64).sum(axis=0);T=A@form
        if np.any((T<0)|(T>3)):raise ValueError('priced scalar leaves0..3on actual care')
        raw=int.from_bytes(reducer.reduce((T//2)[:,None])[0].tobytes(),'little');projected=project(raw)
        expected=np.asarray([(projected>>(64*j))&((1<<64)-1)for j in range(4)],dtype=np.uint64)
        if not np.array_equal(expected,q):raise ValueError('priced column does not match complete scalar truth')
        measured=sum(weight*((int(q[bit//64])>>(bit%64))&1)for bit,weight in zip(rows,weights))
        if measured!=score or score<=D:raise ValueError('priced capacity violation failed integer replay')
        new.append((q,form,kind,ids,score))
    result=dict(format='cryptoqubo.full-root-capacity-pricing.v1',status=('capacity_violating_scalar_columns_verified'if new else
                'complete_pricing_no_violating_scalar'if complete else'partial_pricing_no_verified_column_NOT_infeasibility'),
        source_sha256=sha(source),problem_sha256=sha(problem),parent_technology_bank_sha256=sha(cost_bank),capacity_sha256=sha(capacity),
        pair_bank_sha256=sha(pair_bank),exact_capacity_replayed=exact,denominator=D,maximum_priced_numerator=maximum,
        scalar_cells_priced=trials,scalar_realizations_violating_capacity=violations,pricing_scan_complete=complete,
        retained_new_one_state_columns=len(new),retained_columns_are_a_bounded_shortlist_NOT_all_violators=True,
        all_retained_columns_freshly_whole_care_integer_verified=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if new:
        if bank_output.exists():raise ValueError('fresh immutable enriched technology bank required')
        count=len(new);extra=dict(quotients=np.asarray([v[0]for v in new],dtype=np.uint64),count_forms=np.asarray([v[1]for v in new],dtype=np.int64),
            scalar_forms=np.asarray([v[1]for v in new],dtype=np.int64),costs=np.ones(count,dtype=np.uint8),equivalent_scalar_phase=np.zeros((count,A.shape[1]),dtype=np.uint8),
            scalar_root_indices=np.asarray([(*v[3],-1)if len(v[3])==2 else v[3]for v in new],dtype=np.int16),
            kinds=np.asarray([int(v[2]=='majority')for v in new],dtype=np.int8))
        updated={key:np.concatenate((values,extra[key]),axis=0)for key,values in bank.items()}
        metadata=dict(old_meta,capacity_pricing_parent_sha256=sha(cost_bank),capacity_pricing_certificate_sha256=sha(capacity),
            added_verified_one_state_columns=count,additional_columns_NOT_limited_to_old_counter_grammar=True,
            scalar_cost1=int(np.sum(updated['costs']==1)))
        bank_output.parent.mkdir(parents=True,exist_ok=True);np.savez_compressed(bank_output,**updated,metadata=np.asarray(json.dumps(metadata)))
        result['enriched_bank']=dict(path=bank_output.as_posix(),sha256=sha(bank_output),functions=len(updated['costs']))
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','scalar_cells_priced','maximum_priced_numerator','retained_new_one_state_columns','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','cost-bank','capacity','seed-report','pair-bank','pair-audit','output','bank-output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-columns',type=int,default=4096);p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.source,a.problem,a.cost_bank,a.capacity,a.seed_report,a.pair_bank,a.pair_audit,a.output,a.bank_output,maximum_columns=a.maximum_columns,seconds=a.seconds)

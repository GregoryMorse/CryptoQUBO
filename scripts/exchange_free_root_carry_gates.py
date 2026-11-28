"""Exact cross-window AND/Maj gate exchange on verified free affine roots.

The conditional-function bank did not include every triple of the new free
roots. Enumerate them all using precomputed pair cosets,then price one/two
new gates against every subset of the known eight. No coefficient solve.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,*,seconds=90,emit_bank=None):
    started=time.monotonic();deadline=started+seconds;saved=json.loads(source.read_text());data=json.loads((ROOT/saved['source']).read_text())
    if hashlib.sha256((ROOT/saved['source']).read_bytes()).hexdigest()!=saved['source_sha256']:raise ValueError('source care changed')
    n=data['inputs'];words=data['input_words'];N=len(words);B=np.asarray([[(w>>j)&1 for j in range(n)]for w in words],dtype=np.int64)
    affine=BinarySpan(((1<<N)-1,*(bit_column(B[:,j])for j in range(n))));pool={}
    for group in saved['coordinate_feature_groups']:
        for c,row in group['forms']:
            row=tuple(row);values=c+B@np.asarray(row,dtype=np.int64)
            if np.any((values!=0)&(values!=1)):raise ValueError('free affine root failed actual parent Boolean replay')
            if values[0]:c=1-c;row=tuple(-a for a in row);values=1-values
            col=bit_column(values)
            if col in(0,(1<<N)-1):continue
            form=(int(c),row);quality=sum(abs(a)for a in(c,*row))
            if col not in pool or quality<pool[col][0]:pool[col]=(quality,form)
    roots=[(col,q,form)for col,(q,form)in sorted(pool.items())];R=len(roots)
    if R>256:raise ValueError('finite256root cap required')
    original=[]
    for j in range(8):
        group=data['feature_groups'][data['atoms'][j*data['outputs']]['feature']]
        vals=[c+B@np.asarray(row,dtype=np.int64)for c,row in group['forms']];col=bit_column(sum(vals)>=2)
        original.append(dict(kind='majority',forms=group['forms'],column=col,quotient=affine.reduce(col)[0]))
    wanted={}
    for count in range(2,9):
        for subset in combinations(range(8),count):
            value=0
            for j in subset:value^=original[j]['quotient']
            if value and(value not in wanted or len(subset)>len(wanted[value])):wanted[value]=subset
    bank={};best=list(original);trace=[];pair_values=[[0]*R for _ in range(R)]
    def add(value,kind,indices):
        nonlocal best
        if not value:return
        quality=(sum(roots[j][1]for j in indices),len(indices),indices);prior=bank.get(value)
        if prior is None or quality<prior[0]:bank[value]=(quality,kind,indices)
        subset=wanted.get(value)
        if subset is not None and 9-len(subset)<len(best):
            best=[node for j,node in enumerate(original)if j not in subset]+[dict(kind=kind,forms=[roots[j][2]for j in indices],root_indices=indices,quotient=value)]
            trace.append(dict(replaced=subset,new_gates=1,outputs=len(best)))
    for i,j in combinations(range(R),2):
        value=affine.reduce(roots[i][0]&roots[j][0])[0];pair_values[i][j]=pair_values[j][i]=value;add(value,'and',(i,j))
    triple_complete=True;triples=0
    for i,j,k in combinations(range(R),3):
        triples+=1
        if triples%4096==0 and time.monotonic()>=deadline-3:triple_complete=False;break
        add(pair_values[i][j]^pair_values[i][k]^pair_values[j][k],'majority',(i,j,k))
    two_complete=True;subsets_tested=0
    for value,subset in sorted(wanted.items(),key=lambda p:len(p[1])):
        if 10-len(subset)>=len(best):continue
        for number,(a,node)in enumerate(bank.items()):
            if number%4096==0 and time.monotonic()>=deadline-2:two_complete=False;break
            other=bank.get(value^a)
            if other is not None and a!=value^a:
                nodes=[]
                for key,entry in((a,node),(value^a,other)):
                    _,kind,indices=entry;nodes.append(dict(kind=kind,forms=[roots[j][2]for j in indices],root_indices=indices,quotient=key))
                best=[node for j,node in enumerate(original)if j not in subset]+nodes
                trace.append(dict(replaced=subset,new_gates=2,outputs=len(best)));break
        subsets_tested+=1
        if not two_complete:break
    result=dict(format='cryptoqubo.free-affine-root-gate-exchange.v1',status='no_smaller_carry_in_completed_root_gate_exchanges',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),roots=R,distinct_gate_cosets=len(bank),
        AND_pairs=R*(R-1)//2,majority_triples_examined=triples,all_triples_scanned=triple_complete,
        two_gate_exchange_complete=two_complete,old_subsets_priced=subsets_tested,outputs=len(best),trace=trace,
        source_root_pool_is_bounded_NOT_all_affine_roots=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if emit_bank is not None:
        if not triple_complete or N%64 or emit_bank.exists():raise ValueError('fresh destination and complete word-aligned gate bank required')
        entries=list(bank.items());ids={value:i for i,(value,_) in enumerate(entries)};target=affine.reduce(bit_column(data['carry_bits']))[0]
        known=[ids[node['quotient']] for node in original];check=0
        for i in known:check^=entries[i][0]
        if check!=target:raise ValueError('known eight-carry start escaped full cross-window bank')
        packed=np.frombuffer(b''.join(value.to_bytes(N//8,'little') for value,_ in entries),dtype='<u8').reshape(len(entries),N//64)
        axes=np.asarray([(*entry[2],*([-1]*(3-len(entry[2])))) for _,entry in entries],dtype=np.int16)
        emit_bank.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(emit_bank,quotients=packed,kinds=np.asarray([int(entry[1]=='majority') for _,entry in entries],dtype=np.uint8),
            root_indices=axes,root_forms=np.asarray([[form[0],*form[1]] for _,_,form in roots],dtype=np.int64),
            target=np.frombuffer(target.to_bytes(N//8,'little'),dtype='<u8'),known_indices=np.asarray(known,dtype=np.int64),
            root_source=np.asarray(source.as_posix()),root_source_sha256=np.asarray(hashlib.sha256(source.read_bytes()).hexdigest()))
        result.update(code_bank=emit_bank.as_posix(),code_bank_sha256=hashlib.sha256(emit_bank.read_bytes()).hexdigest(),
            all_gate_functions_saved_without_truth_feature_matrix=True)
    if len(best)<8:
        k=len(best);width=n+k;q=[0]*(width*(width+1)//2+1);parity=0
        for j,node in enumerate(best):
            values=[c+B@np.asarray(row,dtype=np.int64)for c,row in node['forms']]
            col=bit_column(sum(values)==2)if node['kind']=='and'else bit_column(sum(values)>=2)
            if affine.reduce(col)[0]!=node['quotient']:raise ValueError('selected root gate lost its exact coset')
            parity^=col;term=affine_count_gate_penalty(node['forms'],n+j,width);q=[a+b for a,b in zip(q,term)]
        rem,phase=affine.reduce(bit_column(data['carry_bits'])^parity)
        if rem:raise ValueError('root-gate exchange lost the actual arithmetic carry')
        from scripts.compile_conditional_promoted_carry import audit_affine_root_care
        sparse=[(w,parity>>i&1)for i,w in enumerate(words)];gates=[dict(kind=node['kind'],forms=node['forms'])for node in best]
        audit=audit_affine_root_care(tuple(q),n,k,gates,sparse)
        result.update(status='verified_smaller_root_carry_REQUIRES_complete_leaf',
            cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=[phase>>i&1 for i in range(n+1)],
                integer_cell=dict(coefficients=q),nonnegative_affine_root_sum=gates,balance_top_phase=True,parity_by_live_pattern=sparse),integer_carry_audit=audit)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result[k]for k in('status','roots','distinct_gate_cosets','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90);p.add_argument('--emit-bank',type=Path);a=p.parse_args();run(a.source,a.output,seconds=a.seconds,emit_bank=a.emit_bank)

"""Transfer nonlinear technology cells through a small real-affine mismatch.

Align two certified dyadic parent cares by their complete unit-prefix labels.
A Boolean-affine source function need not be affine in the destination chart.
Its real-affine residual lies in a small EXACT vector space. Three signed
source roots with residuals summing to zero give a destination integer-affine
count in0..3,even when none of those roots transfers individually. The count
therefore supplies one globally nonnegative quotient-bit cell.

Enumerate residual-class triples,not unconstrained coefficient vectors. Every
positive program is rechecked on the complete destination care. Finite scan
limits are explicit and negatives never claim general QUBO infeasibility.
"""
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.compile_conditional_promoted_carry import audit_integer_count_care
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def prefix_labels(data):
    base=data['parent_base'];n=base['width'];m=base['modulus']
    labels=[(base['left_offset']+sum(a*(w>>i&1)for i,a in enumerate(base['left_weights']))-(m//8)*(w>>n))%(m//4)for w in data['input_words']]
    if len(set(labels))!=len(labels)or set(labels)!=set(range(1,m//4,2)):raise ValueError('complete one-to-one unit-prefix chart required')
    return labels


class QuadraticLookup:
    """Exact GF2 clique-map batches with two half-word lookup tables."""
    def __init__(self,table):
        self.n=len(table);self.low=self.n//2;self.high=self.n-self.low;self.chunks=table.shape[2]
        if not 2<=self.n<=34 or table.dtype!=np.uint64 or not np.array_equal(table,table.transpose(1,0,2)):raise ValueError('bounded symmetric quadratic table required')
        def within(axes):
            result=np.zeros((1<<len(axes),self.chunks),dtype=np.uint64)
            for i,axis in enumerate(axes):
                older=np.arange(1<<i,dtype=np.uint64);polar=np.zeros((1<<i,self.chunks),dtype=np.uint64)
                for j in range(i):polar^=((older>>j)&1)[:,None]*table[axis,axes[j]]
                result[1<<i:1<<(i+1)]=result[:1<<i]^polar
            return result
        self.qlo=within(list(range(self.low)));self.qhi=within(list(range(self.low,self.n)))
        self.cross=np.zeros((self.high,1<<self.low,self.chunks),dtype=np.uint64)
        for j in range(self.high):
            for i in range(self.low):self.cross[j,1<<i:1<<(i+1)]=self.cross[j,:1<<i]^table[i,self.low+j]

    def evaluate(self,masks):
        masks=np.asarray(masks,dtype=np.uint64);lo=(masks&((1<<self.low)-1)).astype(np.int64);hi=masks>>self.low
        result=self.qlo[lo]^self.qhi[hi.astype(np.int64)]
        for j in range(self.high):result^=self.cross[j,lo]*((hi>>j)&1)[:,None]
        return result


def unpack(row):return sum(int(v)<<(64*i)for i,v in enumerate(row))


def signed_type_rule(a,b,c):
    for s,t in product((1,-1),repeat=2):
        if all(x+s*y+t*z==0 for x,y,z in zip(a,b,c)):return s,t
    return None


def physical_program_score(base,forms,divisors=None):
    """Exact COPY/offset score for these balanced parallel-carry programs.

    COPY locations of old active ports,promoted orbit input,and three free
    high orbit bits are unchanged by top-phase balancing. Port ordering does
    not affect this score. Admission still requires the full native proof.
    """
    n=base['width'];inputs=n+1;k=len(forms);linear=np.zeros(inputs,dtype=np.int64);linear[:n]=base['seed'][:n]
    J=np.zeros((inputs,inputs),dtype=np.int64)
    for index,(i,j)in enumerate(combinations(range(n),2)):J[i,j]=base['seed'][n+index]
    constant=int(base['seed'][-1])+1;out=[];cross=[]
    divisors=[2]*k if divisors is None else list(divisors)
    if len(divisors)!=k or any(type(D)is not int or not 2<=D<=8 for D in divisors):raise ValueError('bounded literal output divisors required')
    for (c,row),D in zip(forms,divisors):
        if len(row)!=inputs or any(type(v)is not int for v in(c,*row))or sum(map(abs,(c,*row)))>=1<<20:raise ValueError('bounded literal score form required')
        v=np.asarray(row,dtype=np.int64);linear+=c*v+v*(v-1)//2;J+=np.triu(v[:,None]*v[None,:],1)
        out.append(D*(D+1)//2-D*c);cross.extend(map(int,-D*v));constant+=c*(c-1)//2
    active=[i for i,(a,b)in enumerate(zip(base['left_weights'],base['right_weights']))if a and b]+[n]
    linear[active]+=1;copies=len(active)+3
    values=[constant,*map(int,linear),*out,*(int(J[i,j])for i,j in combinations(range(inputs),2)),*cross]
    return (2+inputs+k+3+copies,max(2,max(map(abs,values))),sum(v!=0 for v in values)+3+2*copies+1,
        sum(map(abs,values))+3+3*copies+1)


def run(source_data,source_problem,source_roots,dest_data,dest_problem,known_carry,output,*,seconds=110,maximum_masks=350000,emit_bank=None,per_block=0,skip_common=False):
    from sympy import Matrix
    if not 15<=seconds<=180 or not 1000<=maximum_masks<=500000 or not 0<=per_block<=8192:raise ValueError('bounded cross-chart search budget required')
    started=time.monotonic();deadline=started+seconds
    src=json.loads(source_data.read_text());dst=json.loads(dest_data.read_text());old=json.loads(known_carry.read_text());roots=json.loads(source_roots.read_text())
    if roots['source_problem_sha256']!=hashlib.sha256(source_problem.read_bytes()).hexdigest():raise ValueError('source-bound root pool required')
    with np.load(source_problem,allow_pickle=False)as f:SA=f['A'];smeta=json.loads(str(f['metadata']))
    with np.load(dest_problem,allow_pickle=False)as f:DA=f['A'];DN=f['inverse'];minor=f['minor_rows'];dmeta=json.loads(str(f['metadata']))
    if smeta['source_sha256']!=hashlib.sha256(source_data.read_bytes()).hexdigest()or dmeta['source_sha256']!=hashlib.sha256(dest_data.read_bytes()).hexdigest():raise ValueError('care and exact affine problems differ')
    n=dst['inputs'];g=promoted_geometry(dst['parent_base']);words=dst['input_words']
    if src['inputs']!=n or tuple(g['words'])!=tuple(words)or bit_column(dst['carry_bits'])!=g['carry']or old['parent_carry_sha256']!=dst['source_parent_carry_sha256']:raise ValueError('matching actual same-width composed parents required')
    sx={x:i for i,x in enumerate(prefix_labels(src))};order=[sx[x]for x in prefix_labels(dst)];SA=SA[order]
    if not np.array_equal(DN@DA[minor],np.eye(n+1,dtype=np.int64)):raise ValueError('destination unimodular minor mismatch')
    transfer=DN@SA[minor];residual=SA-DA@transfer;nz=np.flatnonzero(np.any(residual!=0,axis=0))
    if len(nz)>8:raise ValueError('cross-chart mismatch exceeds reviewed small-space bound')
    _,pivot_rows=Matrix(residual[:,nz].T.tolist()).rref();r=len(pivot_rows)
    coeff=np.asarray(roots['root_coefficients'],dtype=np.int64)
    if coeff.shape[1]!=n+1 or len(coeff)>2048:raise ValueError('bounded aligned source root pool required')
    truth=SA@coeff.T
    if np.any((truth!=0)&(truth!=1)):raise ValueError('source root failed full aligned care replay')
    beta=coeff@transfer.T;codes=coeff@residual[list(pivot_rows)].T if r else np.zeros((len(coeff),0),dtype=np.int64)
    groups={}
    for i,code in enumerate(codes):groups.setdefault(tuple(map(int,code)),[]).append(i)
    keys=sorted(groups);masks=np.asarray([sum((int(v)&1)<<j for j,v in enumerate(row[1:]))for row in beta],dtype=np.uint64)
    witnesses={};blocks=0;proposed=0;complete=True;exhaustive=True;guard=None;shortlisted=0
    def retain(values,indices,rule):
        nonlocal proposed,complete,guard,exhaustive,shortlisted
        unique,first=np.unique(values,return_index=True);proposed+=len(values)
        if per_block and len(unique)>per_block:
            selected=np.linspace(0,len(unique)-1,per_block,dtype=np.int64);unique=unique[selected];first=first[selected]
            exhaustive=False;shortlisted+=1
        for mask,at in zip(unique,first):
            mask=int(mask)
            if mask in witnesses:continue
            if len(witnesses)>=maximum_masks:complete=False;guard='unique-mask-memory-cap';return False
            witnesses[mask]=(*indices(int(at)),*rule)
        return True
    for ia,ib,ic in combinations_with_replacement(range(len(keys)),3):
        if time.monotonic()>=deadline-15:complete=False;guard='generation-deadline';break
        ka,kb,kc=keys[ia],keys[ib],keys[ic];rule=signed_type_rule(ka,kb,kc)
        if rule is None:continue
        I=np.asarray(groups[ka],dtype=np.int64);J=np.asarray(groups[kb],dtype=np.int64);K=np.asarray(groups[kc],dtype=np.int64);blocks+=1
        if ia==ib==ic and not any(ka):
            if skip_common:exhaustive=False;continue
            # The all-common block is large; enumerate its multisets in
            # bounded triangular slices instead of a534^3Cartesian array.
            for at,i in enumerate(I):
                jj,kk=np.triu_indices(len(I)-at,0);j=I[jj+at];k=I[kk+at];values=masks[i]^masks[j]^masks[k]
                if not retain(values,lambda x,i=i,j=j,k=k:(int(i),int(j[x]),int(k[x])),rule):break
                if time.monotonic()>=deadline-15:complete=False;guard='common-block-deadline';break
            if not complete:break
        else:
            size=len(I)*len(J)*len(K)
            if size>8000000:complete=False;guard='Cartesian-block-memory-cap';break
            values=(masks[I,None,None]^masks[J][None,:,None]^masks[K][None,None,:]).ravel()
            def indices(at):
                i,remainder=divmod(at,len(J)*len(K));j,k=divmod(remainder,len(K));return int(I[i]),int(J[j]),int(K[k])
            if not retain(values,indices,rule):break
    # Exact injective quadratic care coordinates in the destination chart.
    raw=[g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in combinations(range(n),2)];space=BinarySpan(raw);pivots=sorted(space.basis)
    def compact(v):return sum((v>>p&1)<<i for i,p in enumerate(pivots))
    if len(BinarySpan(compact(v[0])for v in space.basis.values()).basis)!=len(pivots):raise ValueError('destination quadratic projection not injective')
    chunks=(len(pivots)+63)//64;table=np.zeros((n,n,chunks),dtype=np.uint64)
    for (i,j),v in zip(combinations(range(n),2),raw):
        code=compact(v);table[i,j]=table[j,i]=[(code>>(64*k))&((1<<64)-1)for k in range(chunks)]
    lookup=QuadraticLookup(table);bank={};old_columns=[]
    def add(form,value):
        if not value:return
        c,row=form;quality=(max(map(abs,(c,*row))),sum(map(abs,(c,*row))),sum(v!=0 for v in row))
        if value not in bank or quality<bank[value][0]:bank[value]=(quality,(int(c),tuple(map(int,row))))
    for cell in old['cells']:
        form=(sum(c for c,_ in cell['forms']),tuple(sum(row[j]for _,row in cell['forms'])for j in range(n)))
        S=DA@np.asarray((form[0],*form[1]),dtype=np.int64);v=compact(g['span'].reduce(bit_column(S//2))[0]);old_columns.append(v);add(form,v)
    target=compact(g['span'].reduce(g['carry'])[0])
    if __import__('functools').reduce(int.__xor__,old_columns,0)!=target:raise ValueError('original destination circuit lost actual carry')
    items=list(witnesses.items());labelled=0
    for start in range(0,len(items),8192):
        rows=lookup.evaluate([v for v,_ in items[start:start+8192]])
        for (mask,witness),packed in zip(items[start:start+8192],rows):
            value=unpack(packed)
            if not value:continue
            i,j,k,s,t=witness;v=beta[i]+s*beta[j]+t*beta[k];v=v.copy();v[0]+=int(s<0)+int(t<0)
            if int(DA[0]@v)>=2:v=-v;v[0]+=3
            add((int(v[0]),tuple(map(int,v[1:]))),value);labelled+=1
    wanted={}
    for mask in range(1,1<<len(old_columns)):
        value=0
        for i,col in enumerate(old_columns):
            if mask>>i&1:value^=col
        if value and(value not in wanted or mask.bit_count()>wanted[value].bit_count()):wanted[value]=mask
    baseline=set()
    for value in old_columns:
        if value:baseline.symmetric_difference_update((value,))
    best=set(baseline);trace=[];score_cache={}
    def program_score(program):
        key=tuple(sorted(program))
        if key not in score_cache:score_cache[key]=physical_program_score(dst['parent_base'],[bank[v][1]for v in key])
        return score_cache[key]
    old_forms=[]
    for cell in old['cells']:
        old_forms.append((sum(c for c,_ in cell['forms']),tuple(sum(row[j]for _,row in cell['forms'])for j in range(n))))
    original_score=physical_program_score(dst['parent_base'],old_forms);best_score=program_score(best)
    def consider(subset,added):
        nonlocal best,best_score
        program=set(baseline)
        for i,v in enumerate(old_columns):
            if v and subset>>i&1:program.symmetric_difference_update((v,))
        for v in added:program.symmetric_difference_update((v,))
        if len(program)>len(best):return
        score=program_score(program)
        if score<best_score:best=program;best_score=score;trace.append(dict(outputs=len(best),score=score,old_subset=subset,new_cells=len(added)))
    for value,subset in wanted.items():
        if subset.bit_count()>=2 and value in bank:consider(subset,[value])
    two_complete=True;pair_checks=0
    for target_subset,subset in sorted(wanted.items(),key=lambda x:-x[1].bit_count()):
        if subset.bit_count()<3 or len(old_columns)-subset.bit_count()+2>len(best):continue
        for at,value in enumerate(bank):
            pair_checks+=1
            if at%8192==0 and time.monotonic()>=deadline:two_complete=False;break
            other=target_subset^value
            if other!=value and other in bank:consider(subset,[value,other])
        if not two_complete:break
    result=dict(format='cryptoqubo.cross-chart-integer-count-resynthesis.v1',status='finite_cross_chart_cell_scan_no_reduction',
        source_care_sha256=hashlib.sha256(source_data.read_bytes()).hexdigest(),destination_care_sha256=hashlib.sha256(dest_data.read_bytes()).hexdigest(),
        source_roots_sha256=hashlib.sha256(source_roots.read_bytes()).hexdigest(),known_carry_sha256=hashlib.sha256(known_carry.read_bytes()).hexdigest(),
        real_affine_mismatch_rank=r,nonaffine_source_columns=list(map(int,nz)),root_residual_classes=len(groups),source_roots=len(coeff),
        common_roots=len(groups.get((0,)*r,[])),residual_type_blocks=blocks,root_triples_proposed=proposed,distinct_input_parity_masks=len(witnesses),
        labelled_nonaffine_cells=labelled,distinct_carry_cosets=len(bank),generation_complete=complete and exhaustive,generation_guard=guard,
        per_block_shortlist=per_block,shortlisted_blocks=shortlisted,all_common_block_deliberately_omitted=skip_common,
        two_new_cell_exchange_complete=two_complete,two_cell_complement_checks=pair_checks,initial_outputs=len(old_columns),outputs=len(best),trace=trace,
        original_physical_score=original_score,best_physical_score=best_score,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if emit_bank is not None:
        if emit_bank.exists():raise ValueError('fresh immutable cross-chart cell bank required')
        emit_bank.parent.mkdir(parents=True,exist_ok=True)
        entries=list(bank.items());np.savez_compressed(emit_bank,
            columns=np.asarray([[(v>>(64*j))&((1<<64)-1)for j in range(chunks)]for v,_ in entries],dtype=np.uint64),
            integer_affine_forms=np.asarray([[c,*row]for _,(_, (c,row))in entries],dtype=np.int64),
            target=np.asarray([(target>>(64*j))&((1<<64)-1)for j in range(chunks)],dtype=np.uint64),
            metadata=np.asarray(json.dumps(dict(destination_care=dest_data.as_posix(),known_carry=known_carry.as_posix(),destination_problem=dest_problem.as_posix()))))
        result.update(cell_bank=emit_bank.as_posix(),cell_bank_sha256=hashlib.sha256(emit_bank.read_bytes()).hexdigest())
    if best_score<original_score:
        forms=[bank[v][1]for v in sorted(best)];k=len(forms);width=n+k;q=[0]*(width*(width+1)//2+1);parity=np.zeros(len(words),dtype=np.int64)
        for j,(c,row)in enumerate(forms):
            S=DA@np.asarray((c,*row),dtype=np.int64)
            if np.any(S<0)or np.any(S>3):raise ValueError('selected cross-chart form failed whole destination range')
            parity^=S//2;full=[*row,*([0]*k)];full[n+j]=-2;term=adjacent_root_penalty(c,full);q=[a+b for a,b in zip(q,term)]
        residual_parity=parity^np.asarray(dst['carry_bits'],dtype=np.int64);phase=DN@residual_parity[minor]%2
        if not np.array_equal((DA@phase)%2,residual_parity):raise ValueError('selected cross-chart program failed whole actual arithmetic carry')
        sparse=[(w,int(parity[i]))for i,w in enumerate(words)];audit=audit_integer_count_care(tuple(q),n,k,forms,sparse)
        result.update(status='verified_composed_root_carry_REQUIRES_compilation',parent_base=dst['parent_base'],cells=[dict(kind='integer_count_0_to_3',form=f)for f in forms],
            reference_sha256=old['reference_sha256'],parent_carry_sha256=old['parent_carry_sha256'],parent_proof_sha256=old['parent_proof_sha256'],
            cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=list(map(int,phase)),integer_cell=dict(coefficients=q),
                nonnegative_integer_count_sum=forms,balance_top_phase=True,parity_by_live_pattern=sparse),integer_carry_audit=audit)
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print({k:result.get(k)for k in('status','real_affine_mismatch_rank','distinct_carry_cosets','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source-data','source-problem','source-roots','dest-data','dest-problem','known-carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--maximum-masks',type=int,default=350000);p.add_argument('--emit-bank',type=Path)
    p.add_argument('--per-block',type=int,default=0);p.add_argument('--skip-common',action='store_true')
    a=p.parse_args();run(a.source_data,a.source_problem,a.source_roots,a.dest_data,a.dest_problem,a.known_carry,a.output,
        seconds=a.seconds,maximum_masks=a.maximum_masks,emit_bank=a.emit_bank,per_block=a.per_block,skip_common=a.skip_common)

"""Vectorized, exact one-gate exchanges over newly enumerated affine roots.

All quadratic care cosets are injectively projected to their pivot coordinates.
A linear 64-bit hash screens triangle XORs in NumPy; every hash match is then
checked in the COMPLETE projected space. Thus hashing cannot accept a false
identity. A completed scan covers every AND pair and majority triple of the
returned root pool, not all possible roots or arbitrary multi-gate replacements.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_current_rank_root_carry import root_truth
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.compile_conditional_promoted_carry import audit_affine_root_care
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json

MASK64=(1<<64)-1


def linear_hash(value):
    """GF2-linear screen, not a substitute for exact coset equality."""
    result=0
    for shift,rotation in((0,0),(64,13),(128,29),(192,47),(256,7),(320,19),(384,37),(448,53),(512,11)):
        chunk=(value>>shift)&MASK64
        result^=((chunk<<rotation)|(chunk>>(64-rotation if rotation else 64)))&MASK64
    if value>>576:raise ValueError('bounded quadratic hash width exceeded')
    return result


def triangle_matches(pair,wanted,*,deadline):
    """Yield exact (indices,value) matches; final stats distinguish completion."""
    R=len(pair);H=np.asarray([[linear_hash(v)for v in row]for row in pair],dtype=np.uint64)
    keys=np.asarray(sorted({linear_hash(v)for v in wanted}),dtype=np.uint64);examined=0;hash_hits=0;false_hits=0
    for i in range(R-2):
        if time.monotonic()>=deadline:yield None,dict(complete=False,triples_examined=examined,hash_hits=hash_hits,false_hash_hits=false_hits);return
        j,k=np.triu_indices(R-i-1,1);j+=i+1;k+=i+1
        values=H[i,j]^H[i,k]^H[j,k];positions=np.searchsorted(keys,values)
        bounded=np.minimum(positions,len(keys)-1);hits=np.flatnonzero((positions<len(keys))&(keys[bounded]==values));examined+=len(values);hash_hits+=len(hits)
        for at in hits:
            a,b=int(j[at]),int(k[at]);value=pair[i][a]^pair[i][b]^pair[a][b]
            if value in wanted:yield (i,a,b),value
            else:false_hits+=1
    yield None,dict(complete=True,triples_examined=examined,hash_hits=hash_hits,false_hash_hits=false_hits)


def run(source,carry,root_problem,root_result,bank_path,output,*,seconds=110,emit_pairs=None):
    if not 10<=seconds<=180:raise ValueError('bounded exact root exchange scan required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());old=json.loads(carry.read_text());found=json.loads(root_result.read_text())
    if(found['source_problem_sha256']!=hashlib.sha256(root_problem.read_bytes()).hexdigest()
            or data['source_parent_carry_sha256']!=old['parent_carry_sha256']
            or composed_base_identity(data['parent_base'])!=composed_base_identity(old['parent_base'])
            or old['status']!='verified_composed_root_carry_REQUIRES_compilation'):
        raise ValueError('source-bound root pool and actual known carry required')
    with np.load(root_problem,allow_pickle=False)as f:
        A=f['A'];C=f['C'];inverse=f['inverse'];chosen=f['minor_rows'];metadata=json.loads(str(f['metadata']))
    if(metadata['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or not np.array_equal(inverse@A[chosen],np.eye(A.shape[1],dtype=np.int64))or not np.array_equal(A@inverse,C)):
        raise ValueError('unimodular root problem failed independent integer replay')
    base=data['parent_base'];g=promoted_geometry(base);words=tuple(data['input_words']);n=data['inputs'];N=len(words)
    B=np.asarray([[(w>>j)&1 for j in range(n)]for w in words],dtype=np.int64)
    if tuple(g['words'])!=words or bit_column(data['carry_bits'])!=g['carry']or not np.array_equal(A,np.column_stack((np.ones(N,dtype=np.int64),B))):
        raise ValueError('complete care/arithmetic and exported affine matrix differ')
    with np.load(bank_path,allow_pickle=False)as f:known_forms=f['root_forms']
    pool={}
    def add(row):
        form,column=root_truth((int(row[0]),tuple(map(int,row[1:]))),B)
        if column:
            prior=pool.get(column)
            if prior is None or sum(map(abs,(form[0],*form[1])))<sum(map(abs,(prior[0],*prior[1]))):pool[column]=form
    for row in known_forms:add(row)
    initial=len(pool)
    for row in found['root_coefficients']:
        if len(row)!=n+1 or any(type(v)is not int for v in row):raise ValueError('literal aligned integer roots required')
        add(row)
    if len(pool)>2048:raise ValueError('bounded 2048-root scan cap exceeded;do not silently truncate')
    roots=list(pool.values());columns=list(pool);R=len(roots)
    raw_quad=[g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in combinations(range(n),2)]
    space=BinarySpan(raw_quad);pivots=sorted(space.basis)
    def project(value):return sum((value>>p&1)<<i for i,p in enumerate(pivots))
    if len(BinarySpan(project(v[0])for v in space.basis.values()).basis)!=len(pivots):raise ValueError('care projection is not injective')
    table=[[0]*n for _ in range(n)]
    for (i,j),value in zip(combinations(range(n),2),raw_quad):table[i][j]=table[j][i]=project(value)
    masks=[sum((a&1)<<i for i,a in enumerate(row))for _,row in roots];pair=[[0]*R for _ in range(R)]
    for i,a in enumerate(masks):
        transforms=[0]*n
        for k in range(n):
            for bit in range(n):
                if a>>bit&1:transforms[k]^=table[bit][k]
        for j in range(i):
            b=masks[j];value=0
            while b:
                bit=b&-b;b^=bit;value^=transforms[bit.bit_length()-1]
            pair[i][j]=pair[j][i]=value
    original=[]
    for cell in old['cells']:
        values=[c+B@np.asarray(row,dtype=np.int64)for c,row in cell['forms']]
        original.append(project(g['span'].reduce(bit_column(sum(values)>=2))[0]))
    if len(original)!=8 or __import__('functools').reduce(int.__xor__,original,0)!=project(g['span'].reduce(g['carry'])[0]):raise ValueError('known eight-output control lost carry identity')
    # Replay several independent full-truth root products against the compressed
    # bilinear construction; the construction itself follows all coefficient
    # pairs, with an explicitly injective restriction of the exact care space.
    replayed=0
    replay_pairs=set(combinations(range(min(R,20)),2))
    replay_pairs.update((i,j)for i in range(min(R,20))for j in range(max(i+1,R-10),R))
    replay_pairs.update(combinations(range(max(0,R-10),R),2))
    for i,j in sorted(replay_pairs):
        if pair[i][j]!=project(g['span'].reduce(columns[i]&columns[j])[0]):raise ValueError('compressed root product failed full truth replay')
        replayed+=1
    wanted={}
    for count in range(2,9):
        for subset in combinations(range(8),count):
            value=0
            for i in subset:value^=original[i]
            if value and(value not in wanted or len(subset)>len(wanted[value])):wanted[value]=subset
    pair_bank_sha=None
    if emit_pairs is not None:
        if emit_pairs.exists():raise ValueError('fresh immutable pair-bank destination required')
        chunks=(len(pivots)+63)//64
        array=np.asarray([[(v>>(64*j))&MASK64 for j in range(chunks)]for row in pair for v in row],dtype=np.uint64).reshape(R,R,chunks)
        wanted_values=list(wanted)
        meta=dict(source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),carry=carry.as_posix(),
            carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),root_result_sha256=hashlib.sha256(root_result.read_bytes()).hexdigest(),
            source_root_problem_sha256=hashlib.sha256(root_problem.read_bytes()).hexdigest(),care_rank=len(pivots),roots=R)
        emit_pairs.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(emit_pairs,pair=array,root_forms=np.asarray([[c,*row]for c,row in roots],dtype=np.int64),
            wanted=np.asarray([[(v>>(64*j))&MASK64 for j in range(chunks)]for v in wanted_values],dtype=np.uint64),
            subset_masks=np.asarray([sum(1<<i for i in wanted[v])for v in wanted_values],dtype=np.uint16),metadata=np.asarray(json.dumps(meta)))
        pair_bank_sha=hashlib.sha256(emit_pairs.read_bytes()).hexdigest()
    best=None;matches=[]
    def accept(indices,value,kind):
        nonlocal best
        subset=wanted[value];quality=(9-len(subset),sum(abs(a)for j in indices for a in(roots[j][0],*roots[j][1])),indices)
        matches.append(dict(indices=indices,kind=kind,replaced=subset,outputs=quality[0]))
        if best is None or quality<best[0]:best=(quality,indices,subset,kind)
    for i,j in combinations(range(R),2):
        if pair[i][j]in wanted:accept((i,j),pair[i][j],'and')
    stats={}
    for indices,value in triangle_matches(pair,wanted,deadline=deadline):
        if indices is None:stats=value
        else:accept(indices,value,'majority')
    report=dict(format='cryptoqubo.enumerated-affine-root-exchange.v1',status='no_smaller_carry_in_completed_enumerated_root_scan'if stats.get('complete')else'partial_root_exchange_NOT_infeasibility',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),known_carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        root_problem_sha256=hashlib.sha256(root_problem.read_bytes()).hexdigest(),root_result_sha256=hashlib.sha256(root_result.read_bytes()).hexdigest(),
        roots=R,known_roots=initial,new_roots=R-initial,full_quadratic_care_rank=len(pivots),
        complete_AND_pairs=R*(R-1)//2,distinct_AND_cosets=len({v for row in pair for v in row})-1,triangle_scan=stats,full_truth_product_spot_replays=replayed,
        emitted_pair_bank=None if emit_pairs is None else emit_pairs.as_posix(),pair_bank_sha256=pair_bank_sha,
        root_pool_enumeration_status=found['status'],matches=matches,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='Every AND2 pair and,if complete,every Maj3 triple of this independently replayed finite root pool replacing subsets of the eight known outputs. Not arbitrary multiple-new-gate exchanges or all affine roots.')
    if best is not None:
        quality,indices,subset,kind=best;descriptors=[v for i,v in enumerate(old['cells'])if i not in subset]
        descriptors.append(dict(kind=kind,forms=[roots[i]for i in indices]));k=len(descriptors);width=n+k;q=[0]*(width*(width+1)//2+1);parity=0
        for j,cell in enumerate(descriptors):
            values=[c+B@np.asarray(row,dtype=np.int64)for c,row in cell['forms']]
            col=bit_column(sum(values)==2)if cell['kind']=='and'else bit_column(sum(values)>=2);parity^=col
            term=affine_count_gate_penalty(cell['forms'],n+j,width);q=[a+b for a,b in zip(q,term)]
        remainder,phase=g['span'].reduce(g['carry']^parity)
        if remainder:raise ValueError('best hash-screened exchange failed FULL carry truth identity')
        sparse=[(w,parity>>i&1)for i,w in enumerate(words)];audit=audit_affine_root_care(tuple(q),n,k,descriptors,sparse)
        report.update(status='verified_composed_root_carry_REQUIRES_compilation',outputs=k,cells=descriptors,parent_base=base,
            reference_sha256=old['reference_sha256'],parent_carry_sha256=old['parent_carry_sha256'],parent_proof_sha256=old['parent_proof_sha256'],
            cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=[phase>>i&1 for i in range(n+1)],integer_cell=dict(coefficients=q),
                nonnegative_affine_root_sum=descriptors,balance_top_phase=True,parity_by_live_pattern=sparse),integer_carry_audit=audit)
    report['seconds']=time.monotonic()-started;atomic_json(output,report);print({k:report.get(k)for k in('status','roots','new_roots','outputs','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','root-problem','root-result','bank','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--emit-pairs',type=Path)
    a=p.parse_args();run(a.source,a.carry,a.root_problem,a.root_result,a.bank,a.output,seconds=a.seconds,emit_pairs=a.emit_pairs)

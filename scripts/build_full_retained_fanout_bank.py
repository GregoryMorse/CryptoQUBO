"""Admit ALL two-level retained-control gate outputs,including cubic ones.

The exact parent-affine quotient is spanned by ordinary quadratic products
and teacher-output times parent-input products. On this parent it has rank294,
so five machine words retain every possible higher-order cancellation.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.search_short_count_counter_exchanges import PackedAffineReducer
from scripts.search_cross_chart_affine_cells import QuadraticLookup
from scripts.search_cascaded_carry_cells import pack_columns
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def full_function_space(A,old):
    affine=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]))
    columns=[bit_column(A[:,j])for j in range(1,A.shape[1])]
    products=[affine.reduce(columns[i]&columns[j])[0]for i,j in combinations(range(len(columns)),2)]
    mixed=[affine.reduce(bit_column(old[:,k])&v)[0]for k in range(old.shape[1])for v in columns]
    return affine,columns,products,BinarySpan([*products,*mixed])


def run(source,problem,carry,technology,pair_bank,seed_report,output,bank_output):
    started=time.monotonic();data=json.loads(source.read_text());saved=json.loads(seed_report.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    with np.load(technology,allow_pickle=False)as f:forms=f['scalar_forms'];costs=f['costs'];tm=json.loads(str(f['metadata']))
    with np.load(pair_bank,allow_pickle=False)as f:roots=f['root_forms'];rm=json.loads(str(f['metadata']))
    if(meta['source_sha256']!=sha(source)or tm['source_sha256']!=sha(source)or tm['problem_sha256']!=sha(problem)
            or tm['carry_sha256']!=sha(carry)or saved['technology_bank_sha256']!=sha(technology)
            or rm['source_sha256']!=sha(source)or rm['source_root_problem_sha256']!=sha(problem)
            or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))):raise ValueError('matching actual-care teacher and free-root source required')
    seed=saved['known_seed_indices'];S=A@forms[seed].T;root_values=A@roots.T
    if np.any((S<0)|(S>3))or np.any((root_values!=0)&(root_values!=1)):raise ValueError('source Boolean graph range failed')
    old=S//2;affine,columns,products,full=full_function_space(A,old);pivots=sorted(full.basis);chunks=(len(pivots)+63)//64
    if chunks>8:raise ValueError('bounded full fanout quotient exceeds512bits')
    def project_int(value):return sum((value>>p&1)<<j for j,p in enumerate(pivots))
    if len(BinarySpan(project_int(row[0])for row in full.basis.values()).basis)!=len(pivots):raise ValueError('full fanout projection is not injective')
    def project(rows):
        out=np.zeros((len(rows),chunks),dtype=np.uint64)
        for j,p in enumerate(pivots):out[:,j//64]|=((rows[:,p//64]>>np.uint64(p%64))&1)<<np.uint64(j%64)
        return out
    table=np.zeros((len(columns),len(columns),chunks),dtype=np.uint64)
    for (i,j),value in zip(combinations(range(len(columns)),2),products):
        code=project_int(value);table[i,j]=table[j,i]=[(code>>(64*k))&((1<<64)-1)for k in range(chunks)]
    lookup=QuadraticLookup(table);masks=np.asarray([sum((int(v)&1)<<j for j,v in enumerate(row[1:]))for row in roots],dtype=np.uint64)
    if np.any(lookup.evaluate(masks)):raise ValueError('Boolean affine roots fail the exact bilinear refinement identity')
    aa,bb=np.triu_indices(len(roots),1);pair=lookup.evaluate(masks[aa]^masks[bb]);reducer=PackedAffineReducer(A)
    packed_roots=pack_columns(root_values);blocks=[];descriptors=[];stats=[]
    for control in range(len(seed)):
        u=old[:,control];raw_product=reducer.reduce_packed(packed_roots&pack_columns(u[:,None])[0]);pu=project(raw_product)
        # Every product is in the complete advertised space,not a quadratic-only proxy.
        for row in raw_product:
            if full.reduce(int.from_bytes(row.tobytes(),'little'))[0]:raise ValueError('fanout product outside freshly rebuilt full space')
        qg=project(reducer.reduce(u[:,None]))[0]
        both=np.concatenate([pu,pair^pu[aa]^pu[bb]])
        a=np.concatenate([np.arange(len(roots)),aa]);b=np.concatenate([np.full(len(roots),-1),bb])
        codes=np.concatenate([both,both^qg]);desc=np.column_stack([np.full(len(codes),control),np.tile(a,2),np.tile(b,2),np.repeat([0,1],len(both))]).astype(np.int32)
        unique,first=np.unique(codes,axis=0,return_index=True);blocks.append(unique);descriptors.append(desc[first])
        stats.append(dict(controller=control,raw_candidate_functions=len(codes),distinct_functions=len(unique)))
    free=np.flatnonzero(costs==1);freeq=[]
    for start in range(0,len(free),256):
        values=A@forms[free[start:start+256]].T
        if np.any((values<0)|(values>3)):raise ValueError('free scalar fails complete actual care range')
        freeq.append(project(reducer.reduce(values//2)))
    blocks.append(np.concatenate(freeq));descriptors.append(np.column_stack([np.full(len(free),len(seed)),free,np.full(len(free),-2),np.zeros(len(free))]).astype(np.int32))
    Q=np.concatenate(blocks);desc=np.concatenate(descriptors)
    bm=dict(format='cryptoqubo.conditional-retained-state-cells.v1',source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),
        technology_bank_sha256=sha(technology),pair_bank_sha256=sha(pair_bank),complete_eight_control_root_gate_grammar=True,
        projection_pivots=pivots,full_affine_quotient_rank=len(pivots),ordinary_quadratic_quotient_rank=len(BinarySpan(products).basis),
        all_cubic_outputs_admitted_and_joint_cancellation_preserved=True,individually_quadratic_restriction=False,
        conditional_cost_is_one_ONLY_when_controller_is_retained=True,additional_verified_free_one_state_cells=len(free),public_modular_catalog_mutated=False)
    bank_output.parent.mkdir(parents=True,exist_ok=True)
    if bank_output.exists():raise ValueError('fresh immutable complete-fanout bank required')
    np.savez_compressed(bank_output,quotients=Q,descriptors=desc,root_forms=roots,seed_forms=forms[seed],free_scalar_forms=forms,metadata=np.asarray(json.dumps(bm)))
    result=dict(format='cryptoqubo.full-retained-fanout-bank-generation.v1',status='complete_all_root_gate_fanout_functions_exported',
        bank_sha256=sha(bank_output),functions=len(Q),quotient_rank=len(pivots),per_controller=stats,
        pairwise_root_products_freshly_rebuilt_by_exact_bilinear_identity=True,full_projection_injective=True,
        no_individually_quadratic_filter=True,metadata=bm,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print({k:result[k]for k in('status','functions','quotient_rank','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','technology','pair-bank','seed-report','output','bank-output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.problem,a.carry,a.technology,a.pair_bank,a.seed_report,a.output,a.bank_output)

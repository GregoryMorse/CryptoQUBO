"""Export a source-bound exact joint affine-count technology-cell problem.

Each cell's integer coefficients are inverse*b,where b in{0,1,2,3} are
values on a unimodular affine minor. The full range constraints are C*b
in[0,3]. Quadratic carry geometry depends only on the odd input coefficients.
The eight known cells provide an integer-checked feasible initial circuit.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.export_current_affine_root_problem import root_problem
from scripts.polish_streaming_fixed_leaf import atomic_json


def pack_vectors(values,dimension):
    chunks=(dimension+63)//64
    return np.asarray([[(v>>(64*j))&((1<<64)-1)for j in range(chunks)]for v in values],dtype=np.uint64)


def joint_problem(words,width,carry,seed_coefficients,*,minimum=0):
    A,minor,inverse,C=root_problem(words,width);B=A[:,1:];N=len(words)
    columns=[bit_column(B[:,j])for j in range(width)];span=BinarySpan(((1<<N)-1,*columns))
    quadratic=[span.reduce(columns[i]&columns[j])[0]for i,j in combinations(range(width),2)]
    space=BinarySpan(quadratic);pivots=sorted(space.basis)
    def compact(v):return sum((v>>p&1)<<i for i,p in enumerate(pivots))
    if len(BinarySpan(compact(v[0])for v in space.basis.values()).basis)!=len(pivots):raise ValueError('noninjective quadratic care projection')
    target=span.reduce(bit_column(carry))[0]
    if space.reduce(target)[0]:raise ValueError('carry outside full quadratic care space')
    seed=[];parity=np.zeros(N,dtype=np.int64)
    for coeff in seed_coefficients:
        coeff=np.asarray(coeff,dtype=np.int64);values=A@coeff
        if np.any(values<0)or np.any(values>3):raise ValueError('seed count is not0..3 on complete actual care')
        if values[0]>=2:coeff=-coeff;coeff[0]+=3;values=3-values
        b=values[list(minor)]
        if not np.array_equal(inverse@b,coeff)or not np.array_equal(C@b,values):raise ValueError('seed lost by unimodular coordinates')
        parity^=values//2;mask=sum((int(v)&1)<<i for i,v in enumerate(coeff[1:]));seed.append((mask,b,coeff))
    if span.reduce(bit_column(parity)^bit_column(carry))[0]:raise ValueError('seed does not implement complete carry modulo physical phase')
    seed.sort(key=lambda x:x[0])
    return dict(A=A,C=C,inverse=inverse,minor_rows=np.asarray(minor,dtype=np.int64),carry=np.asarray(carry,dtype=np.int8),
        quadratic=pack_vectors([compact(v)for v in quadratic],len(pivots)),target=pack_vectors([compact(target)],len(pivots))[0],
        seed_values=np.asarray([v for _,v,_ in seed],dtype=np.int8),seed_coefficients=np.asarray([v for _,_,v in seed],dtype=np.int64),
        minimum=np.asarray(minimum,dtype=np.int64),dimension=np.asarray(len(pivots),dtype=np.int64))


def run(source,carry,root_problem_path,output,box,*,control=False,lower_report=None,lower_replay=None):
    if control:
        words=list(range(8));n=3;carry_values=[int(w.bit_count()>=2)for w in words]
        seed=[(0,1,1,0),(0,1,0,1),(0,0,1,1)];arrays=joint_problem(words,n,carry_values,seed,minimum=1)
        meta=dict(control=True,care_rows=8,inputs=3,minimum_cells=1,seed_cells=3)
    else:
        data=json.loads(source.read_text());old=json.loads(carry.read_text());base=data['parent_base'];g=promoted_geometry(base)
        if(data['source_parent_carry_sha256']!=old['parent_carry_sha256']or composed_base_identity(base)!=composed_base_identity(old['parent_base'])
                or tuple(g['words'])!=tuple(data['input_words'])or g['carry']!=bit_column(data['carry_bits'])):
            raise ValueError('actual complete source/carry binding mismatch')
        with np.load(root_problem_path,allow_pickle=False)as f:meta0=json.loads(str(f['metadata']));A0=f['A'];C0=f['C'];inverse0=f['inverse']
        if meta0['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('unimodular problem uses different care')
        seed=[]
        for cell in old['cells']:
            if cell['kind']not in('and','majority')or len(cell['forms'])!=(2 if cell['kind']=='and'else 3):raise ValueError('actual count-cell seed required')
            seed.append((sum(c for c,_ in cell['forms']),*(sum(row[j]for _,row in cell['forms'])for j in range(data['inputs']))))
        minimum=0;bound=None
        if lower_report is not None:
            if lower_replay is None:raise ValueError('fresh independently replayed lower bound required')
            bound=json.loads(lower_report.read_text());replay=json.loads(lower_replay.read_text())
            if(bound['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or bound['outputs']!=4 or not bound['fixed_all_old_outputs']
                    or replay['status']!='fresh_actual_parent_carry_geometry_and_RUP_proof_verified'
                    or replay['submitted_report_sha256']!=hashlib.sha256(lower_report.read_bytes()).hexdigest()
                    or replay['known_carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()
                    or replay['proof_sha256']!=hashlib.sha256(lower_report.with_suffix('.drup').read_bytes()).hexdigest()):
                raise ValueError('reviewed four-cell exclusion provenance mismatch')
            minimum=5
        arrays=joint_problem(data['input_words'],data['inputs'],data['carry_bits'],seed,minimum=minimum)
        if not np.array_equal(arrays['A'],A0)or not np.array_equal(arrays['C'],C0)or not np.array_equal(arrays['inverse'],inverse0):raise ValueError('fresh exact affine minor differs')
        meta=dict(control=False,source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            carry=carry.as_posix(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
            root_problem_sha256=hashlib.sha256(root_problem_path.read_bytes()).hexdigest(),inputs=data['inputs'],care_rows=len(data['input_words']),
            seed_cells=len(seed),minimum_cells=minimum,lower_bound_replay=None if lower_replay is None else lower_replay.as_posix(),
            lower_bound_replay_sha256=None if lower_replay is None else hashlib.sha256(lower_replay.read_bytes()).hexdigest())
    meta.update(format='cryptoqubo.joint-unimodular-affine-cell-problem.v1',seed_integer_ranges_and_complete_carry_replayed=True,
        all_parameters_counted_as_offline_search_NOT_QUBO_auxiliaries=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    box.parent.mkdir(parents=True,exist_ok=True)
    if box.exists():raise ValueError('fresh immutable joint problem destination required')
    np.savez_compressed(box,**arrays,metadata=np.asarray(json.dumps(meta)))
    meta.update(problem=box.as_posix(),problem_sha256=hashlib.sha256(box.read_bytes()).hexdigest(),quadratic_care_rank=int(arrays['dimension']))
    atomic_json(output,meta);print(meta,flush=True);return meta


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','root-problem','lower-report','lower-replay'):p.add_argument('--'+name,type=Path)
    for name in('output','box'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--control',action='store_true');a=p.parse_args()
    run(a.source,a.carry,a.root_problem,a.output,a.box,control=a.control,lower_report=a.lower_report,lower_replay=a.lower_replay)

"""Four-input/two-output graph cells from the COMPLETE CUT(6) facet family.

Every zero-field6-spin quadratic is an affine functional on CUT(6).
Its nonempty zero set is a face. The known368 facets are the switching
orbits of odd integer forms with absolute weights111000,111110,211111.
Their energies (sum(b_i*s_i)**2-1)/8 are globally nonnegative. Enumerate
all4**8 complement-symmetric deterministic output pairs, not a guessed
gate alphabet. A positive polynomial is independently checked on64 words.
Completeness is additionally checked by an optional exact PPL hull replay.
"""
from itertools import combinations,product
from math import gcd
import hashlib,json
import numpy as np
from sympy import Matrix,zeros,gcdex
from sympy.matrices.normalforms import hermite_normal_form
from compiler.popcount_affine_cell_catalog import BITS,AFFINE,HIGH,map_to
from sat_qubo.modular_cache import _zero_auxiliary_vector,_zero_auxiliary_terms

SOURCES=[
 'https://comopt.ifi.uni-heidelberg.de/software/SMAPO/cut/cut.html',
 'https://www.di.ens.fr/reports/1994/liens-93-26.A4.pdf']


def form_q(b):
    if len(b)!=6 or sum(b)%2!=1:raise ValueError('six-spin odd integer form required')
    total=sum(b)
    return list(map(int,_zero_auxiliary_vector((total*total-1)//8,
        [(v*v-total*v)//2 for v in b],{(i,j):b[i]*b[j]for i,j in combinations(range(6),2)})))


def forms():
    values=set()
    for support_size in(3,5):
        for support in combinations(range(6),support_size):
            for signs in product((-1,1),repeat=support_size-1):
                b=[0]*6;b[support[0]]=1
                for i,s in zip(support[1:],signs):b[i]=s
                values.add(tuple(b))
    for doubled in range(6):
        for signs in product((-1,1),repeat=5):
            b=[1,*signs];b[doubled]*=2;values.add(tuple(b))
    return sorted(values)


def scalar(q,n,word):
    c,L,P=_zero_auxiliary_terms(q,n)
    return c+sum(v*(word>>i&1)for i,v in enumerate(L))+sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in P.items())


def rank_mod(matrix,p=1000003):
    work=[list(row)for row in matrix];rank=0
    for j in range(len(work[0])):
        at=next((i for i in range(rank,len(work))if work[i][j]%p),None)
        if at is None:continue
        work[rank],work[at]=work[at],work[rank];inverse=pow(work[rank][j]%p,-1,p)
        pivot=[v*inverse%p for v in work[rank]]
        for i in range(rank+1,len(work)):
            if work[i][j]%p:
                t=work[i][j]%p;work[i]=[(a-t*b)%p for a,b in zip(work[i],pivot)]
        rank+=1
        if rank==len(work):break
    return rank


def facets():
    result=[];vertices=[[1,*[((word<<1)>>i&1)^((word<<1)>>j&1)for i,j in combinations(range(6),2)]]for word in range(32)]
    if rank_mod(vertices)!=16:raise ValueError('cut vertex affine hull is not15 dimensional')
    for b in forms():
        q=form_q(b);mask=0
        for word in range(64):
            e=scalar(q,6,word);S=sum(v*(1-2*(word>>i&1))for i,v in enumerate(b))
            if e!=(S*S-1)//8 or e<0:raise ValueError('global odd-form facet energy failed literal audit')
            if not(word&1)and not e:mask|=1<<(word>>1)
        if rank_mod([vertices[i]for i in range(32)if mask>>i&1])!=15:
            raise ValueError('supplied valid inequality is not a facet')
        result.append(dict(weights=list(b),coefficients=q,zero_cut_mask=mask))
    if len(result)!=368 or len({r['zero_cut_mask']for r in result})!=368:
        raise ValueError('CUT6 facet switching orbits incomplete or duplicated')
    return result


def exact_hull(facet_rows):
    """Independent rational V->H enumeration; optional dependency, no floats."""
    import ppl
    gs=ppl.Generator_System()
    for word in range(32):
        point=[((word<<1)>>i&1)^((word<<1)>>j&1)for i,j in combinations(range(6),2)]
        gs.insert(ppl.point(ppl.Linear_Expression(point,0)))
    poly=ppl.C_Polyhedron(gs);actual=set()
    def normalize(row):
        divisor=gcd(*row)
        if not divisor:raise ValueError('zero hull inequality')
        return tuple(v//divisor for v in row)
    for c in poly.minimized_constraints():
        if c.is_equality():raise ValueError('unexpected affine hull equation')
        actual.add(normalize([int(c.inhomogeneous_term()),*map(int,c.coefficients())]))
    expected=set()
    for r in facet_rows:
        b=r['weights'];expected.add(normalize([(sum(b)**2-1)//4,*[-b[i]*b[j]for i,j in combinations(range(6),2)]]))
    if actual!=expected:raise ValueError('published facet forms disagree with exact rational cut hull')
    return dict(exact_rational_hull_vertices=32,exact_rational_hull_facets=len(actual),all_facets_matched=True,
                numerical_facet_rounding_used=False)


def replay_hull_receipt(facet_rows,receipt):
    if(receipt.get('status')!='exact_rational_CUT6_hull_enumerated'or receipt.get('vertices')!=32
            or receipt.get('dimension')!=15 or receipt.get('facets')!=368 or not receipt.get('shared_site_packages_disabled')
            or not receipt.get('all_dependencies_loaded_from_task_directory')or receipt.get('floating_point_hull_used')is not False):
        raise ValueError('isolated exact rational cut-hull receipt required')
    expected=set()
    for r in facet_rows:
        b=r['weights'];row=[(sum(b)**2-1)//4,*[-b[i]*b[j]for i,j in combinations(range(6),2)]];d=gcd(*row)
        expected.add(tuple(v//d for v in row))
    actual=receipt['inequalities']
    if len(actual)!=368 or {tuple(r)for r in actual}!=expected:raise ValueError('exact hull inequalities do not match every primitive form')
    return dict(exact_rational_hull_vertices=32,exact_rational_hull_facets=368,all_facets_matched=True,
        numerical_facet_rounding_used=False,isolated_worker_receipt=receipt)


def graph_mask(code):
    return sum(1<<(i+8*(code>>(2*i)&3))for i in range(8))


def graph_truths(code):
    F=np.zeros((16,2),dtype=np.int64)
    for x in range(16):
        base=(15^x)if x&1 else x;out=(code>>(2*(base>>1)))&3
        if x&1:out^=3
        F[x]=[out&1,out>>1]
    return F


def graph_census(facet_rows):
    masks=[r['zero_cut_mask']for r in facet_rows];accepted=[]
    for code in range(65536):
        care=graph_mask(code);closure=(1<<32)-1
        for mask in masks:
            if mask&care==care:closure&=mask
        if closure==care:accepted.append(code)
    return accepted


def polynomial_for(mask,containing,facet_rows):
    current=(1<<32)-1;q=[0]*22;used=[]
    while current!=mask:
        choices=[]
        for i in containing:
            new=current&facet_rows[i]['zero_cut_mask']
            if new==current:continue
            candidate=[a+b for a,b in zip(q,facet_rows[i]['coefficients'])]
            score=(new.bit_count(),max(map(abs,candidate)),sum(v!=0 for v in candidate),sum(map(abs,candidate)),i)
            choices.append((score,new,candidate,i))
        if not choices:raise ValueError('face witness cannot exclude a wrong output')
        _score,current,q,i=min(choices);used.append(i)
    divisor=gcd(*q)or 1;q=[v//divisor for v in q]
    return q,used,divisor


def material(code,q,*,truth_table=None):
    F=graph_truths(code)if truth_table is None else np.asarray(truth_table,dtype=np.int64)
    if F.shape!=(16,2)or np.any((F!=0)&(F!=1)):
        raise ValueError('complete Boolean four-input/two-output truth table required')
    anf=F.copy()
    for i in range(4):
        for word in range(16):
            if word>>i&1:anf[word]-=anf[word^(1<<i)]
    M=Matrix(anf[HIGH].tolist());B=hermite_normal_form(M);rank=B.cols
    if rank:
        X,parameters=B.gauss_jordan_solve(M)
        if parameters.rows or any(v.q!=1 for v in X):raise ValueError('cell lattice coordinates not integral')
        if rank==2:
            Y,parameters=M.gauss_jordan_solve(B)
            if parameters.rows or any(v.q!=1 for v in Y)or abs(Y.det())!=1:raise ValueError('cell lattice map not unimodular')
        else:
            s,t,g=gcdex(*map(int,X))
            if g!=1:raise ValueError('rank-one lattice primitive generators failed')
            Y=Matrix([[s],[t]])
    else:X=zeros(0,2);Y=zeros(2,0)
    if M!=B*X or B!=M*Y:raise ValueError('independent affine lattice identities failed')
    raw=json.dumps([[int(v)for v in row]for row in B.tolist()],separators=(',',':'))
    key=hashlib.sha256(raw.encode()).hexdigest()
    return dict(code=code,F=F,M=M,B=B,X=X,Y=Y,key=key,q=q,
        score=(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)),code))


def verify_cell(code,q):
    expected=graph_truths(code);zero=[];invalid=[]
    for word in range(64):
        e=scalar(q,6,word);valid=(word>>4&1)==expected[word&15,0]and(word>>5&1)==expected[word&15,1]
        if e<0 or(e==0)!=valid:raise ValueError('whole64-word deterministic cell graph failed')
        (zero if valid else invalid).append(e)
    _c,L,P=_zero_auxiliary_terms(q,6)
    if any(2*L[i]+sum(v for ij,v in P.items()if i in ij)for i in range(6)):
        raise ValueError('claimed zero-field cell has a nonzero Ising field')
    return dict(native_assignments=64,graph_zero_words=len(zero),invalid_gap=min(invalid),zero_Ising_fields=True)


def build(*,replay_exact_hull=False,hull_receipt=None):
    primitives=facets();hull=(replay_hull_receipt(primitives,hull_receipt)if hull_receipt is not None else
        exact_hull(primitives)if replay_exact_hull else None)
    groups={};accepted=[];face_masks=[r['zero_cut_mask']for r in primitives]
    for code in range(65536):
        mask=graph_mask(code);containing=[i for i,F in enumerate(face_masks)if F&mask==mask]
        closure=(1<<32)-1
        for i in containing:closure&=face_masks[i]
        if closure!=mask:continue
        q,used,divisor=polynomial_for(mask,containing,primitives)
        row=material(code,q);row.update(facets=used,divisor=divisor)
        groups.setdefault(row['key'],[]).append(row);accepted.append(code)
    entries=[];maps=[]
    for key,group in sorted(groups.items()):
        representative=min(group,key=lambda r:r['score']);q=representative['q'];code=representative['code']
        entries.append(dict(id=key,graph_code=code,variables=6,input_variables=4,new_output_variables=2,
            coefficients=q,maxQ=max(map(abs,q)),nnz=sum(v!=0 for v in q),L1=sum(map(abs,q)),
            positive_facet_ids=representative['facets'],common_divisor=representative['divisor'],
            raw_members=len(group),integer_carry_lattice_basis=[[int(v)for v in row]for row in representative['B'].tolist()],
            verification=verify_cell(code,q)))
        for row in group:
            maps.append(dict(graph_code=row['code'],representative_id=key,
                member_from_representative=map_to(row,representative),representative_from_member=map_to(representative,row)))
    return dict(schema='cryptoqubo.zero-field-four-input-two-output-technology.v1',sources=SOURCES,
        primitive_facets=primitives,cut_hull_verification=hull,
        facet_completeness_uses_known_CUT6_classification=hull is None,
        all_complement_symmetric_functional_graphs_tested=65536,feasible_graphs=len(accepted),
        accepted_graph_codes=accepted,affine_classes=len(entries),entries=entries,equivalence_witnesses=maps,
        coefficient_optimizer_used=False,global_modular_inverse_compiler_claimed=False,
        scope='CompleteZERO-FIELD6-spin deterministic4-input2-output graphs. NOTallnonzero-fieldorrelationalcells.')


def verify(payload):
    if payload.get('schema')!='cryptoqubo.zero-field-four-input-two-output-technology.v1':raise ValueError('unsupported graph technology')
    primitive=facets()
    if primitive!=payload['primitive_facets']:raise ValueError('primitive facet identities changed')
    if(payload.get('cut_hull_verification')or {}).get('isolated_worker_receipt'):
        replay_hull_receipt(primitive,payload['cut_hull_verification']['isolated_worker_receipt'])
    if graph_census(primitive)!=payload['accepted_graph_codes']:
        raise ValueError('complete65536-graph closure census changed')
    entries={r['id']:r for r in payload['entries']}
    for e in entries.values():
        q=[sum(primitive[i]['coefficients'][j]for i in e['positive_facet_ids'])for j in range(22)]
        if [v//e['common_divisor']for v in q]!=e['coefficients']:raise ValueError('cell is not the declared positive facet sum')
        if verify_cell(e['graph_code'],e['coefficients'])!=e['verification']:raise ValueError('cell graph certificate changed')
        row=material(e['graph_code'],e['coefficients'])
        if row['key']!=e['id']:raise ValueError('cell affine module identity changed')
    actual=[]
    for row in payload['equivalence_witnesses']:
        e=entries[row['representative_id']];member=graph_truths(row['graph_code']);rep=graph_truths(e['graph_code'])
        for src,dst,w in((member,rep,row['member_from_representative']),(rep,member,row['representative_from_member'])):
            U=np.asarray(w['carry_matrix'],dtype=np.int64);D=np.asarray(w['affine_correction'],dtype=np.int64)
            if U.shape!=(2,2)or D.shape!=(5,2)or np.any(AFFINE@D+dst@U!=src):raise ValueError('full truth identity changed')
        actual.append(row['graph_code'])
    if sorted(actual)!=payload['accepted_graph_codes']or len(actual)!=payload['feasible_graphs']:
        raise ValueError('positive graph census coverage changed')
    return dict(primitive_facets_replayed=368,verified_classes=len(entries),raw_graphs_covered=len(actual),
        exact_integer_forward_reverse_maps=2*len(actual),all_native_cell_assignments_checked=True)

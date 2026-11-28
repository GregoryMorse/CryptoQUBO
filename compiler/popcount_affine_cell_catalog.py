"""Exact affine-coordinate classes of four-input, two-output count quotients.

Every positive integer weight tuple with total<=7, every allowed offset,
and every input NOT pattern is included:896 literal cells. Integer HNF
proposes classes. Explicit integer forward/reverse truth identities verify
that their two carry columns have identical affine readout spans, uniformly
over EVERY modulus. This is cell-technology pruning, not a modular leaf.
"""
from itertools import product
from hashlib import sha256
import json
import numpy as np
from sympy import Matrix,zeros,gcdex
from sympy.matrices.normalforms import hermite_normal_form
from compiler.popcount_relation_cell import quotient_penalty,truths
from sat_qubo.modular_cache import _zero_auxiliary_terms


BITS=np.asarray([[(w>>i)&1 for i in range(4)]for w in range(16)],dtype=np.int64)
AFFINE=np.column_stack((np.ones(16,dtype=np.int64),BITS))
HIGH=[w for w in range(16)if w.bit_count()>=2]


def specifications():
    for weights in product(range(1,5),repeat=4):
        if sum(weights)>7:continue
        for offset in range(8-sum(weights)):
            for flips in range(16):yield dict(input_weights=list(weights),offset=offset,flips=flips)


def carry(spec):
    return truths(BITS,[0,1,2,3],weights=spec['input_weights'],offset=spec['offset'],flips=spec['flips'])[:,1:]


def material(spec):
    F=carry(spec);anf=F.copy()
    for i in range(4):
        for w in range(16):
            if w>>i&1:anf[w]-=anf[w^(1<<i)]
    M=Matrix(anf[HIGH].tolist());B=hermite_normal_form(M);rank=B.cols
    if rank:
        X,parameters=B.gauss_jordan_solve(M)
        if parameters.rows or any(v.q!=1 for v in X):raise ValueError('integer cell lattice coordinates failed')
        if rank==2:
            Y,parameters=M.gauss_jordan_solve(B)
            if parameters.rows or any(v.q!=1 for v in Y)or abs(Y.det())!=1:
                raise ValueError('cell lattice transform is not unimodular')
        else:
            a,b=map(int,X);s,t,g=gcdex(a,b)
            if g!=1:raise ValueError('cell lattice rank-one generators lost primitive coverage')
            Y=Matrix([[s],[t]])
    else:X=zeros(0,2);Y=zeros(2,0)
    if M!=B*X or B!=M*Y:raise ValueError('independent integer lattice generator identities failed')
    raw=json.dumps([[int(v)for v in row]for row in B.tolist()],separators=(',',':'));key=sha256(raw.encode()).hexdigest()
    q=quotient_penalty(4,[0,1,2,3],weights=spec['input_weights'],flips=spec['flips'],offset=spec['offset'])
    score=(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)),spec['input_weights'],spec['offset'],spec['flips'])
    return dict(spec=spec,F=F,M=M,B=B,X=X,Y=Y,key=key,q=q,score=score)


def map_to(source,target):
    """source carry = target carry*U + (1,input bits)*D, over integers."""
    U=np.asarray((target['Y']*source['X']).tolist(),dtype=np.int64)
    difference=source['F']-target['F']@U
    D=np.vstack((difference[0],*[difference[1<<i]-difference[0]for i in range(4)]))
    if np.any(AFFINE@D+target['F']@U!=source['F']):raise ValueError('full16-row affine technology map failed')
    return dict(carry_matrix=U.tolist(),affine_correction=D.tolist())


def verify_graph(spec,q):
    c,L,P=_zero_auxiliary_terms(q,6);minimum=None
    for word in range(64):
        energy=c+sum(v*(word>>i&1)for i,v in enumerate(L))+sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in P.items())
        count=spec['offset']+sum(w*(((word>>i)&1)^(spec['flips']>>i&1))for i,w in enumerate(spec['input_weights']))
        residual=count-2*(word>>4)
        if energy!=residual*(residual-1)//2:raise ValueError('counter polynomial is not the exact adjacent-integer root')
        if energy:minimum=energy if minimum is None else min(minimum,energy)
    return dict(native_assignments=64,graph_zero_words=16,minimum_invalid_energy=minimum)


def build():
    rows=[material(spec)for spec in specifications()];groups={}
    for row in rows:groups.setdefault(row['key'],[]).append(row)
    entries=[];witnesses=[]
    for key,group in sorted(groups.items()):
        representative=min(group,key=lambda r:r['score']);spec=representative['spec'];q=representative['q']
        entries.append(dict(id=key,**spec,variables=6,input_variables=4,new_output_variables=2,
            quotient_output_weights=[2,4],implicit_parity_is_NOT_a_physical_variable=True,
            coefficients=q,maxQ=max(map(abs,q)),nnz=sum(v!=0 for v in q),
            L1=sum(map(abs,q)),integer_carry_lattice_basis=[[int(v)for v in row]for row in representative['B'].tolist()],
            raw_members=len(group),verification=verify_graph(spec,q)))
        for row in group:
            verify_graph(row['spec'],row['q'])
            witnesses.append(dict(spec=row['spec'],representative_id=key,
                member_from_representative=map_to(row,representative),
                representative_from_member=map_to(representative,row)))
    return dict(schema='cryptoqubo.popcount_affine_technology_cells.v2',
        description='Verified6-variable4-input2-output count quotients;parityisaffine;NOTmodularinverseleaves.',
        raw_specifications=len(rows),affine_classes=len(entries),entries=entries,equivalence_witnesses=witnesses,
        all_raw_graphs_exhaustively_verified=True,coefficient_optimizer_used=False,
        equivalence_scope='Exactinteger-affinecarryspanidentitiesonALL16inputpatterns;validmoduloeveryinteger. '
                          'DoesnotpreserverawQcoefficientsorglobalassembledcoefficientoptimality.',
        uniform_linear_inverse_compiler_claimed=False)


def verify(payload):
    if payload.get('schema')!='cryptoqubo.popcount_affine_technology_cells.v2':raise ValueError('unsupported cell catalog')
    entries={e['id']:e for e in payload['entries']}
    if len(entries)!=payload['affine_classes']:raise ValueError('duplicate technology class')
    for e in entries.values():
        spec={k:e[k]for k in('input_weights','offset','flips')}
        reconstructed=material(spec)
        if reconstructed['key']!=e['id']or [[int(v)for v in row]for row in reconstructed['B'].tolist()]!=e['integer_carry_lattice_basis']:
            raise ValueError('technology class is not bound to its exact integer carry lattice')
        expected=quotient_penalty(4,[0,1,2,3],weights=spec['input_weights'],offset=spec['offset'],flips=spec['flips'])
        if expected!=e['coefficients']or verify_graph(spec,expected)!=e['verification']:
            raise ValueError('cell polynomial or graph certificate changed')
    actual=[]
    for row in payload['equivalence_witnesses']:
        spec=row['spec'];e=entries[row['representative_id']];representative={k:e[k]for k in('input_weights','offset','flips')}
        member=carry(spec);rep=carry(representative)
        for src,dst,witness in((member,rep,row['member_from_representative']),(rep,member,row['representative_from_member'])):
            U=np.asarray(witness['carry_matrix'],dtype=np.int64);D=np.asarray(witness['affine_correction'],dtype=np.int64)
            if U.shape!=(2,2)or D.shape!=(5,2)or np.any(AFFINE@D+dst@U!=src):
                raise ValueError('technology equivalence does not hold on every original input assignment')
        actual.append(json.dumps(spec,sort_keys=True))
    expected=[json.dumps(spec,sort_keys=True)for spec in specifications()]
    if sorted(actual)!=sorted(expected)or len(actual)!=payload['raw_specifications']:
        raise ValueError('literal signed/weighted/affine technology coverage is incomplete or duplicated')
    return dict(verified_classes=len(entries),raw_cells_covered=len(actual),
                exact_integer_forward_reverse_maps=2*len(actual),all_input_assignments_checked=True)

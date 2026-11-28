#!/usr/bin/env python3
"""Small-window circuit rewriting of signed balanced-trit products.

Use canonical thermometer codes b<=c and d<=e, so independently synthesized
cells sharing a trit have COMPATIBLE aliases. Known majority coordinates are
reused. Two new AND/majority outputs may be parallel or cascaded. GF quotient
filters precede exact field/Hensel/rational decoder recovery. QUBO coefficients
are constructed from verified nonnegative cells, never coefficient-searched.
This is a finite technology-alphabet census, not unrestricted optimality.
"""
from __future__ import annotations
import argparse
import itertools
import math
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_qubo import _assemble_coefficients,qubo_energy
from scripts.enumerate_centered_decoder_labels import transformed_rref
from scripts.probe_centered_prime_square_labels import affine_solutions
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_terms


def gate_values(inputs,gate):
    values=inputs[:,gate['nodes']].copy()
    for j,phase in enumerate(gate['phases']):
        if phase:values[:,j]=1-values[:,j]
    return (values.sum(axis=1)>=len(gate['nodes']) if gate['kind']=='and'
            else values.sum(axis=1)>=2).astype(np.int64)


def gate_catalog(inputs):
    width=inputs.shape[1];existing={tuple(column) for column in inputs.T}
    existing|={tuple(1-column) for column in inputs.T};unique={}
    for kind,arity in (('and',2),('majority',3)):
        for nodes in itertools.combinations(range(width),arity):
            for phases in itertools.product((0,1),repeat=arity):
                gate=dict(kind=kind,nodes=nodes,phases=phases)
                values=gate_values(inputs,gate);key=tuple(map(int,values))
                if key in existing or len(set(key))==1:continue
                opposite=tuple(1-value for value in key);identity=min(key,opposite)
                rank=(sum(phases),kind,nodes,phases)
                if identity not in unique or rank<unique[identity][0]:unique[identity]=(rank,gate,values)
    return [(gate,values) for _rank,gate,values in sorted(unique.values(),key=lambda row:row[0])]


def input_table(known='squares',thermometer=True):
    raw=(np.arange(32,dtype=np.int64)[:,None]>>np.arange(5))&1
    if thermometer:raw=raw[(raw[:,1]<=raw[:,2])&(raw[:,3]<=raw[:,4])]
    triples={'squares':((0,1,2),(0,3,4)),
        'one_square':((0,1,2),),'cross_control':((0,1,3),(0,1,4))}[known]
    states=np.column_stack([raw[:,nodes].sum(axis=1)>=2 for nodes in triples]).astype(np.int64)
    inputs=np.column_stack((raw,states));a,b,c,d,e=raw.T
    target=(1-2*a)*(b+c-1)*(d+e-1)
    return inputs,target,triples


def decoder_solutions(matrix,target,modulus):
    """Exact recovery, after a cheap quotient-span filter only."""
    if modulus in (3,9):
        result=[]
        for low in affine_solutions(matrix,target,3,maximum_nullity=4):
            if modulus==3:result.append(tuple(map(int,low)));continue
            rhs=(target-matrix@low)//3
            for high in affine_solutions(matrix,rhs,3,maximum_nullity=4):
                coefficients=tuple(map(int,low+3*high))
                if np.any((matrix@np.asarray(coefficients)-target)%9):raise AssertionError('exact Hensel decoder mismatch')
                result.append(coefficients)
        return sorted(set(result))
    if modulus!=0:raise ValueError('modulus3/9 or exact0 required')
    import sympy as sp
    try:solution,parameters=sp.Matrix(matrix.tolist()).gauss_jordan_solve(sp.Matrix(target.tolist()))
    except ValueError:return []
    if len(parameters)>2:raise ValueError('small rational decoder nullity guard exceeded')
    result=[]
    for values in itertools.product((0,1,-1,2,-2),repeat=len(parameters)):
        coefficients=[value.subs(dict(zip(parameters,values))) for value in solution]
        denominator=math.lcm(*(int(value.q) for value in coefficients))
        if math.gcd(denominator,3)!=1:continue
        numerators=tuple(int(value*denominator) for value in coefficients)
        if np.any(matrix@np.asarray(numerators)-denominator*target):raise AssertionError('exact rational decoder mismatch')
        result.append((numerators,denominator))
    return result


def cell_polynomial(known_triples,gates,thermometer=True):
    n=5+len(known_triples)+len(gates);linear=[0]*n;pairs={};constant=0
    def product(i,phase_i,j,phase_j,weight):
        nonlocal constant
        ci,si=phase_i,1-2*phase_i;cj,sj=phase_j,1-2*phase_j
        constant+=weight*ci*cj;linear[i]+=weight*si*cj;linear[j]+=weight*sj*ci
        key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+weight*si*sj
    if thermometer:
        product(1,0,2,1,1);product(3,0,4,1,1)
    program=[dict(kind='majority',nodes=nodes,phases=(0,0,0)) for nodes in known_triples]+list(gates)
    for index,gate in enumerate(program,5):
        nodes=gate['nodes'];phases=gate['phases'];linear[index]+=3
        if gate['kind']=='and':product(nodes[0],phases[0],nodes[1],phases[1],1)
        else:
            for first,second in itertools.combinations(range(3),2):
                product(nodes[first],phases[first],nodes[second],phases[second],1)
        for node,phase in zip(nodes,phases):product(node,phase,index,0,-2)
    return tuple(_assemble_coefficients(n,0,linear,pairs,constant))


def verify_cell(known_triples,gates,decoder,modulus,thermometer=True):
    q=cell_polynomial(known_triples,gates,thermometer);n=5+len(known_triples)+len(gates)
    expected={};covered=set();zeros=[];gap=None
    for word in range(1<<n):
        bits=tuple(word>>i&1 for i in range(n));a,b,c,d,e=bits[:5]
        correct=(not thermometer or (b<=c and d<=e))
        for index,nodes in enumerate(known_triples,5):correct &= bits[index]==int(sum(bits[i] for i in nodes)>=2)
        for index,gate in enumerate(gates,5+len(known_triples)):
            values=[bits[i]^phase for i,phase in zip(gate['nodes'],gate['phases'])]
            value=int(all(values)) if gate['kind']=='and' else int(sum(values)>=2)
            correct &= bits[index]==value
        energy=qubo_energy(q,bits)
        if energy<0 or (not correct and energy<1):raise AssertionError('composed cell violates nonnegative circuit graph')
        if correct and energy!=0:raise AssertionError('composed cell omits a circuit truth row')
        if energy:
            gap=energy if gap is None else min(gap,energy);continue
        f=(1-2*a)*(b+c-1)*(d+e-1)
        if modulus:
            valid=(decoder[0]+sum(v*x for v,x in zip(decoder[1:],bits))-f)%modulus==0
        else:
            numerators,denominator=decoder
            valid=numerators[0]+sum(v*x for v,x in zip(numerators[1:],bits))==denominator*f
        if not valid:raise AssertionError('composed cell decoder fails integer semantic identity')
        covered.add((a,b+c-1,d+e-1));zeros.append(word)
    if len(covered)!=18:raise AssertionError('canonical cell misses a balanced-trit semantic group')
    return dict(status='sat',raw_input_variables=5,existing_majority_ports=len(known_triples),
        new_exposed_ports=len(gates),variables=n,hidden_auxiliaries=0,known_majority_triples=known_triples,
        gates=gates,decoder_modulus=modulus,decoder_coefficients=decoder,coefficients=q,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
        verification=dict(assignments=1<<n,semantic_trit_groups=18,all_zero_words=zeros,minimum_invalid_energy=gap,
            exact_integer_cube_verified=True,thermometer_input_codes=thermometer,
            shared_thermometer_aliases_are_compatible=thermometer),
        source='verified-majority/AND-circuit-rewriting:exact-affine-decoder',uniform_recurrence_proved=False)


def search(known='squares',modulus=9,seconds=60,thermometer=True):
    if not 0<seconds<=120:raise ValueError('finite synthesis budget required')
    inputs,target,triples=input_table(known,thermometer);started=time.monotonic()
    base=np.column_stack((np.ones(len(inputs),dtype=np.int64),inputs));prime=3 if modulus else 101
    _reduced,transform,pivots=transformed_rref(base,prime);rank=len(pivots)
    residual=(transform@target%prime)[rank:]
    catalog=gate_catalog(inputs);columns=np.column_stack([values for _gate,values in catalog])
    quotients=(transform@columns%prime)[rank:].T
    report=dict(format='cryptoqubo.ternary-circuit-product-cell.v1',status='unknown',known=known,modulus=modulus,
        canonical_input_codes=thermometer,first_gate_truth_functions=len(catalog),quotient_pair_filters=0,
        exact_decoder_trials=0,certificates=[],coefficient_solver_used=False,
        scope='At most two AND/majority cells, parallel or cascaded, reused known majority coordinates',
        uniform_recurrence_proved=False)
    if not np.any(residual):raise AssertionError('positive primitive expected to need a nonlinear state')
    def attempt(gates,values):
        matrix=np.column_stack((base,*values));report['exact_decoder_trials']+=1
        for decoder in decoder_solutions(matrix,target,modulus):
            if modulus:
                if any(v%modulus==0 for v in decoder[-len(gates):]):continue
            else:
                if any(v==0 for v in decoder[0][-len(gates):]):continue
            certificate=verify_cell(triples,gates,decoder,modulus,thermometer)
            report['certificates'].append(certificate);return True
        return False
    # One-cell rewrites are tried before two-cell rewrites. No minimum is
    # inferred if budget expiry or a different technology alphabet remains.
    for i,(gate,values) in enumerate(catalog):
        if time.monotonic()-started>seconds:break
        direction=quotients[i];nonzero=np.flatnonzero(direction)
        if len(nonzero):
            pivot=int(nonzero[0]);scale=residual[pivot]*pow(int(direction[pivot]),-1,prime)%prime
            if np.all((residual-scale*direction)%prime==0) and attempt([gate],[values]):
                report.update(status='sat',seconds=time.monotonic()-started);return report
    for architecture in ('parallel','cascade'):
        for i,(gate,values) in enumerate(catalog):
            if time.monotonic()-started>seconds:
                report.update(status='unknown_time_limit',seconds=time.monotonic()-started);return report
            direction=quotients[i];nonzero=np.flatnonzero(direction)
            if architecture=='parallel':others=catalog[i+1:];other_q=quotients[i+1:]
            else:
                others=[row for row in gate_catalog(np.column_stack((inputs,values))) if inputs.shape[1] in row[0]['nodes']]
                if not others:continue
                other_q=(transform@np.column_stack([v for _g,v in others])%prime)[rank:].T
            if not len(others):continue
            if len(nonzero):
                pivot=int(nonzero[0]);inverse=pow(int(direction[pivot]),-1,prime)
                r=(residual-direction*(int(residual[pivot])*inverse))%prime
                projected=(other_q-other_q[:,pivot,None]*inverse*direction)%prime
            else:r=residual;projected=other_q
            report['quotient_pair_filters']+=len(others)
            nz=np.flatnonzero(r)
            if not len(nz):ids=range(len(others))
            else:
                pivot=int(nz[0]);factor=projected[:,pivot]*pow(int(r[pivot]),-1,prime)%prime
                ids=np.flatnonzero(np.all((projected-factor[:,None]*r)%prime==0,axis=1)&(factor!=0))
            for j in ids:
                if time.monotonic()-started>seconds:
                    report.update(status='unknown_time_limit',seconds=time.monotonic()-started);return report
                second,second_values=others[int(j)]
                if attempt([gate,second],[values,second_values]):
                    report.update(status='sat',architecture=architecture,seconds=time.monotonic()-started);return report
    report.update(status='complete_no_decoder_in_specified_two_cell_circuit_family',seconds=time.monotonic()-started)
    return report


def fold_output_functions(inputs,output_columns):
    """Reuse literal-equal ports BEFORE charging new states; NOTs are free."""
    new=[];bindings=[]
    for values in output_columns:
        available=[*inputs.T,*new];binding=None
        for i,column in enumerate(available):
            if np.array_equal(values,column):binding=(i,0);break
            if np.array_equal(values,1-column):binding=(i,1);break
        if binding is None:binding=(inputs.shape[1]+len(new),0);new.append(values)
        bindings.append(binding)
    return new,bindings


def verify_vector_cell(known_triples,cell,nodes,new_columns,bindings,decoder,modulus,thermometer=True):
    """Exact circuit graph plus an identified coupled3x2 relation cell."""
    old_n=5+len(known_triples);n=old_n+len(new_columns)
    old_q=cell_polynomial(known_triples,[],thermometer)
    c,old_linear,pairs=_zero_auxiliary_terms(old_q,old_n);linear=[*old_linear,*([0]*len(new_columns))]
    ports=(*nodes,*(index for index,_phase in bindings));phases=(0,0,0,*(phase for _index,phase in bindings))
    identified=cell.identified_qubo(ports,phases);c+=identified['constant'];variables=identified['distinct_variables']
    for i,value in enumerate(identified['linear']):linear[variables[i]]+=value
    for i,j,value in identified['quadratic']:
        key=tuple(sorted((variables[i],variables[j])));pairs[key]=pairs.get(key,0)+value
    q=tuple(_assemble_coefficients(n,0,linear,pairs,c));covered=set();zeros=[];gap=None
    for word in range(1<<n):
        bits=tuple(word>>i&1 for i in range(n));a,b,c,d,e=bits[:5]
        correct=(not thermometer or (b<=c and d<=e))
        for output,triple in enumerate(known_triples,5):correct &= bits[output]==int(sum(bits[i] for i in triple)>=2)
        input_word=sum(bits[i]<<j for j,i in enumerate(nodes));expected=cell.output_words[input_word]
        for j,(index,phase) in enumerate(bindings):correct &= (bits[index]^phase)==(expected>>j&1)
        energy=qubo_energy(q,bits)
        if energy<0 or (not correct and energy<1) or (correct and energy!=0):
            raise AssertionError('identified vector cell failed independent entire graph audit')
        if energy:
            gap=energy if gap is None else min(gap,energy);continue
        target=(1-2*a)*(b+c-1)*(d+e-1)
        if modulus:valid=(decoder[0]+sum(v*x for v,x in zip(decoder[1:],bits))-target)%modulus==0
        else:
            numerator,denominator=decoder
            valid=numerator[0]+sum(v*x for v,x in zip(numerator[1:],bits))==denominator*target
        if not valid:raise AssertionError('identified vector cell decoder fails semantic product')
        covered.add((a,b+c-1,d+e-1));zeros.append(word)
    if len(covered)!=18:raise AssertionError('identified cell misses a semantic trit fiber')
    return dict(status='sat',variables=n,raw_input_variables=5,existing_majority_ports=len(known_triples),
        new_exposed_ports=len(new_columns),hidden_auxiliaries=0,known_majority_triples=known_triples,
        vector_cell=cell.record(),input_nodes=nodes,output_bindings=bindings,
        decoder_modulus=modulus,decoder_coefficients=decoder,coefficients=q,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
        verification=dict(assignments=1<<n,semantic_trit_groups=18,all_zero_words=zeros,minimum_invalid_energy=gap,
            exact_integer_cube_verified=True,thermometer_input_codes=thermometer,
            shared_thermometer_aliases_are_compatible=thermometer),
        source='coupled3x2-existing-port-technology-cell:exact-affine-decoder',uniform_recurrence_proved=False)


def search_vector(known='squares',modulus=9,seconds=60,thermometer=True):
    """Broader two-output cells, including reuse of their existing outputs."""
    from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells
    if not 0<seconds<=120:raise ValueError('finite synthesis budget required')
    started=time.monotonic();inputs,target,triples=input_table(known,thermometer)
    base=np.column_stack((np.ones(len(inputs),dtype=np.int64),inputs));prime=3 if modulus else 101
    _reduced,transform,pivots=transformed_rref(base,prime);rank=len(pivots)
    residual=(transform@target%prime)[rank:];cells=unbounded_vector_relation_cells()
    tables=np.asarray([cell.output_words for cell in cells],dtype=np.int64)
    inverse=np.asarray([0,*[pow(i,-1,prime) for i in range(1,prime)]],dtype=np.int64)
    report=dict(format='cryptoqubo.ternary-vector-cell-product.v1',status='unknown',known=known,modulus=modulus,
        canonical_input_codes=thermometer,available_labeled_vector_cells=len(cells),tested_bindings=0,
        quotient_survivors=0,exact_decoder_trials=0,certificates=[],coefficient_solver_used=False,
        scope='One catalogued deterministic coupled3-input/2-output cell on existing signals; literal-identical outputs identified before charging ports',
        uniform_recurrence_proved=False)
    for nodes in itertools.combinations(range(inputs.shape[1]),3):
        if time.monotonic()-started>seconds:
            report.update(status='unknown_time_limit',seconds=time.monotonic()-started);return report
        words=sum(inputs[:,i]<<j for j,i in enumerate(nodes));outputs=tables[:,words]
        columns0=outputs&1;columns1=outputs>>1&1
        p=(columns0@transform.T%prime)[:,rank:];q=(columns1@transform.T%prime)[:,rank:]
        piv=np.argmax(p!=0,axis=1);ids=np.arange(len(cells));inv=inverse[p[ids,piv]]
        r=(residual[None,:]-p*(residual[piv]*inv)[:,None])%prime
        s=(q-p*(q[ids,piv]*inv)[:,None])%prime
        pivot=np.argmax(r!=0,axis=1);scale=s[ids,pivot]*inverse[r[ids,pivot]]%prime
        good=(~np.any(r,axis=1))|((scale!=0)&np.all((s-scale[:,None]*r)%prime==0,axis=1))
        report['tested_bindings']+=len(cells);report['quotient_survivors']+=int(good.sum())
        for i in np.flatnonzero(good):
            if time.monotonic()-started>seconds:
                report.update(status='unknown_time_limit',seconds=time.monotonic()-started);return report
            new,bindings=fold_output_functions(inputs,(columns0[i],columns1[i]))
            if not new:continue
            matrix=np.column_stack((base,*new));report['exact_decoder_trials']+=1
            for decoder in decoder_solutions(matrix,target,modulus):
                if modulus:
                    if any(value%modulus==0 for value in decoder[-len(new):]):continue
                elif any(value==0 for value in decoder[0][-len(new):]):continue
                certificate=verify_vector_cell(triples,cells[int(i)],nodes,new,bindings,decoder,modulus,thermometer)
                report['certificates'].append(certificate)
                report.update(status='sat',seconds=time.monotonic()-started);return report
    report.update(status='complete_no_decoder_in_specified_vector_cell_family',seconds=time.monotonic()-started)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--known',choices=('squares','one_square','cross_control'),default='squares')
    parser.add_argument('--modulus',type=int,choices=(0,3,9),default=9);parser.add_argument('--seconds',type=float,default=60)
    parser.add_argument('--all-raw-codes',action='store_true');parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--vector-cells',action='store_true')
    args=parser.parse_args();method=search_vector if args.vector_cells else search
    result=method(args.known,args.modulus,args.seconds,not args.all_raw_codes);atomic_json(args.output,result)
    print({key:result[key] for key in ('status','exact_decoder_trials','seconds')})

"""Finite, solver-free synthesis of frustration-free relation-cell networks.

Search states are intersections of Boolean relation cells, not coefficient
vectors. Every unit fiber must retain at least one witness. Positive outputs
are integer nonnegative QUBOs by construction and get a fresh full-cube audit.
Failure of the beam search is NOT infeasibility. An exhaustive library
obstruction concerns only the listed cells, signed native-coordinate placements,
and frustration-free nonnegative sums without extra variables, not general QUBOs.
This is a small-window synthesis experiment, not an all-width inverse compiler.
"""
from __future__ import annotations
from functools import lru_cache
from itertools import combinations,permutations
import heapq,math,time
import numpy as np
from sat_qubo.modular_cache import _zero_auxiliary_vector,_zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import restrict_coefficients,verify_shared_leaf,metrics


@lru_cache(None)
def templates(arity):
    """All native role placements; input complements are applied separately."""
    rows=[]
    def add(kind,q,complement_symmetric):
        q=tuple(map(int,q));c,L,Q=_zero_auxiliary_terms(q,arity);zeros=[]
        for word in range(1<<arity):
            value=c+sum(a*(word>>i&1)for i,a in enumerate(L))+sum(
                a*(word>>i&1)*(word>>j&1)for(i,j),a in Q.items())
            if value<0:raise AssertionError('primitive cell is not nonnegative')
            if value==0:zeros.append(word)
        if complement_symmetric and {w^((1<<arity)-1)for w in zeros}!=set(zeros):
            raise AssertionError('incorrect primitive complement symmetry')
        rows.append((kind,q,tuple(zeros),1<<(arity-int(complement_symmetric))))
    if arity==1:
        add('fixed_literal',_zero_auxiliary_vector(0,[1],{}),False)
    elif arity==2:
        add('binary_clause',_zero_auxiliary_vector(0,[0,0],{(0,1):1}),False)
        add('equality2',_zero_auxiliary_vector(0,[1,1],{(0,1):-2}),True)
    elif arity==3:
        add('NAE3',_zero_auxiliary_vector(1,[-1]*3,{(0,1):1,(0,2):1,(1,2):1}),True)
        for output in range(3):
            a,b=[i for i in range(3)if i!=output];L=[0]*3;L[output]=3
            add('AND2_output',_zero_auxiliary_vector(0,L,{tuple(sorted((a,b))):1,
                tuple(sorted((a,output))):-2,tuple(sorted((b,output))):-2}),False)
    elif arity==4:
        for output in range(4):
            inputs=[i for i in range(4)if i!=output];L=[0]*4;L[output]=3
            Q={pair:1 for pair in combinations(inputs,2)}
            Q.update({tuple(sorted((i,output))):-2 for i in inputs})
            add('MAJ3_output',_zero_auxiliary_vector(0,L,Q),True)
        for carry in range(4):
            for sum_bit in range(4):
                if sum_bit==carry:continue
                weights=[1]*4;weights[carry]=-2;weights[sum_bit]=-1
                add('half_adder',_zero_auxiliary_vector(0,[w*w for w in weights],
                    {(i,j):2*weights[i]*weights[j]for i,j in combinations(range(4),2)}),False)
    elif arity==5:
        for rest in permutations(range(1,5)):
            if rest[0]>rest[-1]:continue
            order=(0,*rest);edges={tuple(sorted((order[i],order[(i+1)%5])))for i in range(5)}
            add('pentagon5',_zero_auxiliary_vector(0,[1]*5,
                {pair:-2 if pair in edges else 1 for pair in combinations(range(5),2)}),True)
        for carry in range(5):
            for sum_bit in range(5):
                if sum_bit==carry:continue
                weights=[1]*5;weights[carry]=-2;weights[sum_bit]=-1
                add('full_adder',_zero_auxiliary_vector(0,[w*w for w in weights],
                    {(i,j):2*weights[i]*weights[j]for i,j in combinations(range(5),2)}),True)
    return tuple(rows)


def unit_fibers(chart):
    """Full arithmetic fibers, not a chosen transversal or old energy zeros."""
    n=chart['variables'];m=chart['modulus']
    if type(n)is not int or not 1<=n<=11 or type(m)is not int or not 2<=m<=4096:
        raise ValueError('finite cell-cover oracle requires one through11 bits and modulus<=4096')
    if chart.get('target',1)!=1:raise ValueError('canonical unit inverse charts only')
    L=tuple(chart['left_weights']);R=tuple(chart['right_weights'])
    if len(L)!=n or len(R)!=n or any(not(a%m or b%m)for a,b in zip(L,R)):
        raise ValueError('hidden or missing native decoder coordinates are forbidden')
    words=np.arange(1<<n,dtype=np.int64);bits=(words[:,None]>>np.arange(n))&1
    X=(chart['left_offset']+bits@np.array(L,dtype=np.int64))%m
    Y=(chart['right_offset']+bits@np.array(R,dtype=np.int64))%m
    valid=X*Y%m==1;groups=[]
    for a in range(m):
        if math.gcd(a,m)!=1:continue
        members=words[valid&(X==a)].tolist()
        if not members:raise ValueError('decoder chart does not cover every unit')
        groups.append(sum(1<<w for w in members))
    return tuple(groups),sum(1<<int(w)for w in words[valid])


def cell_polynomial(cell,n):
    indices=cell['native_support'];phase=cell['input_complement_mask']
    aliases=tuple((i,phase>>j&1,1-2*(phase>>j&1))for j,i in enumerate(indices))
    return tuple(map(int,restrict_coefficients(cell['local_coefficients'],aliases,n)))


def synthesize(chart,*,seconds=10,beam_width=8,branch_width=8,max_cells=12,
               kinds=('fixed_literal','binary_clause','equality2','NAE3','AND2_output',
                      'MAJ3_output','half_adder','pentagon5','full_adder')):
    if not .1<=seconds<=120 or not 1<=beam_width<=64 or not 1<=branch_width<=32 or not 1<=max_cells<=24:
        raise ValueError('explicit finite relation-cover budgets required')
    started=time.monotonic();deadline=started+seconds;n=chart['variables']
    groups,valid=unit_fibers(chart);all_words=(1<<(1<<n))-1;invalid=all_words^valid
    result=dict(modulus=chart['modulus'],variables=n,chart=dict(chart),candidate=None,
        method='frustration_free_relation_cell_cover_with_ANY_unit_fibers',
        solver_used=False,global_minimality_proved=False,
        general_QUBO_infeasibility_NOT_claimed=True,frustrated_networks_NOT_excluded=True,
        primitive_families=list(kinds))
    cells=[];predicates=[];seen=set();tested=0;complete=True;common=all_words
    def finish(indices,status):
        selected=[cells[i]for i in indices];q=[0]*(1+n+n*(n-1)//2)
        for cell in selected:q=[a+b for a,b in zip(q,cell_polynomial(cell,n))]
        divisor=math.gcd(*q)or 1;q=[a//divisor for a in q]
        candidate=dict(chart,coefficients=q,auxiliary_bits=0,
            construction_type='finite_frustration_free_relation_cell_network',
            relation_cell_network=selected,relation_cell_integer_normalization=divisor,
            ANY_unit_section_chosen_jointly=True,all_mapped_source_words_required_as_energy_zeros=False,
            source_polynomial_restriction_claimed=False,uniform_linear_recurrence_proved=False,
            global_minimality_proved=False,global_coefficient_minimality_proved=False)
        candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
        result.update(status=status,candidate=candidate,network_cells=len(selected),seconds=time.monotonic()-started)
        return result
    if not invalid:
        result.update(library_enumeration_complete=True,primitive_placements_tested=0,retained_cells=0)
        return finish((),'all_cube_valid_zero_energy_encoding')
    planes=[sum(1<<w for w in range(1<<n)if w>>i&1)for i in range(n)]
    for arity in (1,2,3,4,5):
        if arity>n:continue
        for indices in combinations(range(n),arity):
            if time.monotonic()>started+.6*seconds:complete=False;break
            local_masks=[all_words]
            for i in indices:
                previous=local_masks;local_masks=[0]*(2*len(previous))
                for w,mask in enumerate(previous):
                    local_masks[w]=mask&(all_words^planes[i]);local_masks[w+len(previous)]=mask&planes[i]
            for kind,q,zeros,phase_count in templates(arity):
                if kind not in kinds:continue
                for phase in range(phase_count):
                    tested+=1;predicate=0
                    for z in zeros:predicate|=local_masks[z^phase]
                    if predicate in seen:continue
                    seen.add(predicate)
                    if predicate&invalid==invalid or any(not(predicate&g)for g in groups):continue
                    cells.append(dict(kind=kind,native_support=list(indices),input_complement_mask=phase,
                        local_coefficients=list(q)))
                    predicates.append(predicate);common&=predicate
            if len(cells)>200000:complete=False;break
        if not complete:break
    result.update(library_enumeration_complete=complete,primitive_placements_tested=tested,
        retained_cells=len(cells),primitive_counts={kind:sum(c['kind']==kind for c in cells)for kind in kinds})
    residual=common&invalid
    if complete and residual:
        word=(residual&-residual).bit_length()-1
        result.update(status='exact_obstruction_for_THIS_frustration_free_primitive_library',
            undetectable_invalid_word=word,undetectable_invalid_count=residual.bit_count(),
            obstruction_scope='every cell excluding this word destroys an entire unit fiber; signed coordinate placements of listed primitives only',
            seconds=time.monotonic()-started)
        return result
    beam=[(all_words,())];visited={all_words};depth=0
    for depth in range(1,max_cells+1):
        children={}
        for allowed,path in beam:
            if time.monotonic()>=deadline:break
            def options():
                for index,predicate in enumerate(predicates):
                    new=allowed&predicate
                    if new==allowed or new in visited or any(not(new&g)for g in groups):continue
                    yield((new&invalid).bit_count(),-new.bit_count(),index,new)
            for bad,_,index,new in heapq.nsmallest(branch_width,options()):
                new_path=(*path,index)
                if not bad:return finish(new_path,'integer_verified_frustration_free_relation_cell_cover')
                children.setdefault(new,new_path)
        if not children or time.monotonic()>=deadline:break
        beam=sorted(children.items(),key=lambda r:((r[0]&invalid).bit_count(),-r[0].bit_count(),r[1]))[:beam_width]
        visited.update(allowed for allowed,_ in beam)
    result.update(status='no_cover_in_finite_beam_search_NOT_infeasibility',search_depth=depth,
        seconds=time.monotonic()-started)
    return result

"""Proof-preserving two-stage dyadic lift with reused branch cells.

Prefix count outputs may feed later cells. They also participate in the
RIGHT high lift: R'=R+M*(sum(prefix)+v). The LEFT lift uses their recovered
affine phase, so every output has a nonzero decoder weight. The free top
bit v permutes the two unit lifts for each complete parent zero.

Intermediate search charts have explicit auxiliaries and NO public typed
certificate. They are never catalog entries. Only a net compact final
child can be admitted after exact global-energy and arithmetic replay.
"""
import copy
import itertools
import numpy as np
from compiler.affine_count_circuit import expression,add,literal,value
from compiler.butterfly_rewriter import program_for
from compiler.certified_cell_program import FORMAT,coefficients,verify_leaf_program
from compiler.zero_chart_dyadic_lift import chart,energy
from compiler.boolean_readout_module import packed
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,residues

PROOF_FORMAT='cryptoqubo.cascaded-affine-port-dyadic-lift-proof.v1'


def _program(parent,cells,extra_free=0):
    old=parent['variables'];n=old+len(cells)+extra_free
    if not 1<=n<=48 or len(cells)>8:
        raise ValueError('finite cascaded count-state budget required')
    program=copy.deepcopy(program_for(parent));program['variables']=n
    digest=inverse_leaf_fingerprint(parent)[:24]
    for j,cell in enumerate(cells):
        incoming=cell['inputs'];phase=cell['phase']
        if len(incoming) not in (2,3) or type(phase)is not int or not 0<=phase<1<<len(incoming):
            raise ValueError('small Boolean count cells required')
        for part in incoming:
            if expression(part['constant'],part['terms'])!=part or any(i>=old+j for i,_ in part['terms']):
                raise ValueError('count inputs must precede their fresh output; no cycles/forward references')
        residual=add(*(literal(p,phase>>k&1) for k,p in enumerate(incoming)),expression(0,[(old+j,-2)]))
        program['atoms'].append(dict(id='cascade_lift:'+digest+':'+str(j),kind='integer_root',form=residual))
    return program


def _extend_word(parent_word,old,cells):
    word=parent_word
    for j,cell in enumerate(cells):
        inputs=[value(literal(p,cell['phase']>>k&1),word) for k,p in enumerate(cell['inputs'])]
        if any(v not in (0,1) for v in inputs):
            raise ValueError('cascaded virtual input not Boolean on complete upstream zero graph')
        word|=(sum(inputs)//2)<<(old+j)
    return word


def prepare_prefix(parent,prefix):
    if not 1<=len(prefix)<=3:
        raise ValueError('one-to-three evidence-based prefix cells required')
    zeros,_,carry=chart(parent);old=parent['variables'];program=_program(parent,prefix)
    words=[_extend_word(w,old,prefix) for w in zeros];n=program['variables']
    working=dict(modulus=parent['modulus'],target=1,variables=n,
        coefficients=coefficients(program),certified_cell_program=program,
        left_offset=parent['left_offset'],right_offset=parent['right_offset'],
        left_weights=[*parent['left_weights'],*([0]*len(prefix))],
        right_weights=[*parent['right_weights'],*([0]*len(prefix))],
        auxiliary_bits=parent['auxiliary_bits']+len(prefix),internal_search_only_NOT_catalog_eligible=True)
    raw=np.asarray(words,dtype=np.uint64)
    columns=[packed((raw>>i)&1) for i in range(n)]
    return working,words,columns,carry


def construct(parent,prefix,cells,phase):
    p=len(prefix);old=parent['variables'];m=parent['modulus'];all_cells=[*prefix,*cells]
    if (not 1<=p<=3 or len(all_cells)>8 or len(phase)!=old+p+1
            or any(type(v)is not int or v not in (0,1) for v in phase)):
        raise ValueError('bounded exact two-stage lift and affine phase required')
    program=_program(parent,all_cells,extra_free=1);n=program['variables']
    point=dict(modulus=2*m,target=1,variables=n,coefficients=coefficients(program),certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0])%(2*m),
        left_weights=[*(w+m*d for w,d in zip(parent['left_weights'],phase[1:old+1])),
                      *[m*(1-d) for d in phase[old+1:]],*([m]*len(cells)),m],
        right_offset=parent['right_offset'],right_weights=[*parent['right_weights'],*([m]*p),*([0]*len(cells)),m],
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction='cascaded_reused_branch_cell_dyadic_lift',
        parent_fingerprint=inverse_leaf_fingerprint(parent),prefix_cells=copy.deepcopy(prefix),
        active_lift_cells=copy.deepcopy(cells),cascaded_affine_phase=list(phase),
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    point['auxiliary_bits']=sum(not a and not b for a,b in zip(point['left_weights'],point['right_weights']))
    return point


def verify(parent,child):
    if child['parent_fingerprint']!=inverse_leaf_fingerprint(parent):
        raise ValueError('cascaded source material changed')
    expected=construct(parent,child['prefix_cells'],child['active_lift_cells'],child['cascaded_affine_phase'])
    if (inverse_leaf_fingerprint(expected)!=inverse_leaf_fingerprint(child)
            or expected['certified_cell_program']!=child['certified_cell_program']):
        raise ValueError('cascaded polynomial/readout/program identity changed')
    verify_leaf_program(child);old=parent['variables'];n=child['variables'];mask=(1<<old)-1
    cells=[*child['prefix_cells'],*child['active_lift_cells']]
    # Different implementation: direct integer-root evaluation at a full
    # Boolean-quadratic basis independently establishes every coefficient.
    points=[0,*[1<<i for i in range(n)],*[(1<<i)|(1<<j) for i,j in itertools.combinations(range(n),2)]]
    for word in points:
        direct=energy(parent['coefficients'],old,word&mask)
        for j,cell in enumerate(cells):
            total=sum(value(literal(part,cell['phase']>>k&1),word) for k,part in enumerate(cell['inputs']))
            t=total-2*(word>>(old+j)&1);direct+=t*(t-1)//2
        if energy(child['coefficients'],n,word)!=direct:
            raise ValueError('cascaded independent integer-root coefficient identity failed')
    zeros,_,_=chart(parent);words=[];covered=set();gap=None
    for parent_word in zeros:
        extension=_extend_word(parent_word,old,cells)
        for top in (0,1):
            word=extension|(top<<(n-1));x,y=residues(child,[(word>>i)&1 for i in range(n)])
            if energy(child['coefficients'],n,word) or x*y%child['modulus']!=1:
                raise ValueError('cascaded zero has wrong energy or modular arithmetic')
            words.append(word);covered.add((x,y))
        if gap is None:
            for j in range(len(child['prefix_cells']),len(cells)):
                wrong=extension^(1<<(old+j));x,y=residues(child,[(wrong>>i)&1 for i in range(n)])
                if energy(child['coefficients'],n,wrong)==1 and x*y%child['modulus']!=1:
                    gap=dict(zero_word=extension,invalid_word=wrong,flipped_axis=old+j,energy=1);break
    expected_pairs={(x,pow(x,-1,child['modulus'])) for x in range(1,child['modulus'],2)}
    if covered!=expected_pairs:
        raise ValueError('cascaded lift misses an inverse unit pair')
    return dict(status='exact_cascaded_affine_port_lift_verified',all_zero_words=sorted(words),unit_pairs=len(covered),
        global_nonnegativity_by_integer_roots=True,complete_zero_graph_by_topological_unique_outputs=True,
        all_prefix_outputs_counted=True,independent_quadratic_basis_identity_points=len(points),
        invalid_semantic_gap_lower_bound=1,invalid_semantic_gap=1 if gap else None,exact_gap_witness=gap,
        full_native_cube_enumerated=False,uniform_linear_recurrence_proved=False)


def attach(parent,child):
    from compiler.affine_port_lift_certificate import MATERIAL,KINDS
    anchor={k:copy.deepcopy(parent[k]) for k in (*MATERIAL,*KINDS,'certified_cell_program') if k in parent}
    point=copy.deepcopy(child)
    point['affine_port_lift']=dict(format=PROOF_FORMAT,parent=anchor,
        prefix=copy.deepcopy(child['prefix_cells']),cells=copy.deepcopy(child['active_lift_cells']),
        phase=copy.deepcopy(child['cascaded_affine_phase']))
    return point

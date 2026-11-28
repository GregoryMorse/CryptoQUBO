"""Self-contained bounded parent-plus-cell arithmetic proof for large leaves.

No native-cube guard is raised. A typed anchor is re-audited, the EXACT
parent/child polynomials and readouts are rebuilt, and the whole new zero
chart follows from nonnegative roots with unique Boolean output digits.
The parent modulus must halve at every step and recursion is bounded.
"""
import copy
from compiler.affine_port_dyadic_lift import construct,verify as verify_composition
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint

FORMAT='cryptoqubo.affine-port-dyadic-lift-proof.v1'
MATERIAL=('modulus','target','variables','auxiliary_bits','coefficients',
          'left_offset','left_weights','right_offset','right_weights')
KINDS=('affine_count_dag','free_high_orbit','affine_port_lift')


def attach(parent,child):
    # Stage a portable source-bound proof; verify() below must still replay
    # it independently before publication or loading.
    anchor={k:copy.deepcopy(parent[k]) for k in (*MATERIAL,*KINDS,'certified_cell_program') if k in parent}
    if not any(k in anchor for k in KINDS) and parent['variables']>24:
        raise ValueError('large lift anchor needs a typed arithmetic certificate')
    point=copy.deepcopy(child)
    point['affine_port_lift']=dict(format=FORMAT,parent=anchor,
        cells=copy.deepcopy(child['affine_port_cells']),phase=copy.deepcopy(child['affine_high_lift_phase']))
    return point


def verify(leaf,*,deadline=None,proof_depth=0):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
    from compiler.cascaded_port_dyadic_lift import PROOF_FORMAT as CASCADE_FORMAT
    from compiler.general_count_dyadic_lift import PROOF_FORMAT as GENERAL_COUNT_FORMAT
    payload=leaf['affine_port_lift']
    from compiler.affine_inverse_recode import PROOF_FORMAT as RECODE_FORMAT
    if payload.get('format')==RECODE_FORMAT:
        from compiler.affine_inverse_recode import verify as verify_recode
        return verify_recode(leaf,deadline=deadline,proof_depth=proof_depth)
    from compiler.two_bit_tangent_lift import BLOCK_BITS
    if payload.get('format') in BLOCK_BITS:
        from compiler.two_bit_tangent_lift import verify as verify_block2
        return verify_block2(leaf,deadline=deadline,proof_depth=proof_depth)
    from compiler.dyadic_tangent_lift import FORMAT as TANGENT_FORMAT
    if payload.get('format')==TANGENT_FORMAT:
        from compiler.dyadic_tangent_lift import verify as verify_tangent
        return verify_tangent(leaf,deadline=deadline,proof_depth=proof_depth)
    from compiler.popcount_quotient_lift import PROOF_FORMAT as POPULATION_QUOTIENT_FORMAT
    if payload.get('format')==POPULATION_QUOTIENT_FORMAT:
        from compiler.popcount_quotient_lift import verify as verify_population_quotient
        return verify_population_quotient(leaf,deadline=deadline,proof_depth=proof_depth)
    from compiler.streamed_sequential_count_lift import (PROOF_FORMAT as STREAMED_SEQUENTIAL_FORMAT,
        WORD_PROOF_FORMAT as STREAMED_WORD_FORMAT)
    if payload.get('format') in (STREAMED_SEQUENTIAL_FORMAT,STREAMED_WORD_FORMAT):
        from compiler.streamed_sequential_count_lift import verify as verify_ordered_streamed
        return verify_ordered_streamed(leaf,deadline=deadline,proof_depth=proof_depth)
    from compiler.streamed_count_dyadic_lift import PROOF_FORMAT as STREAMED_COUNT_FORMAT
    if payload.get('format')==STREAMED_COUNT_FORMAT:
        from compiler.streamed_count_dyadic_lift import verify as verify_streamed
        return verify_streamed(leaf,deadline=deadline,proof_depth=proof_depth)
    if (payload.get('format') not in (FORMAT,CASCADE_FORMAT,GENERAL_COUNT_FORMAT) or proof_depth>=4
            or type(leaf['variables'])is not int or not 1<=leaf['variables']<=48
            or type(leaf['modulus'])is not int or not 8<=leaf['modulus']<=32768):
        raise ValueError('bounded typed affine-port lift proof required')
    parent=copy.deepcopy(payload['parent'])
    if parent['modulus']*2!=leaf['modulus'] or parent['variables']>=leaf['variables']:
        raise ValueError('typed lift must strictly halve modulus and shrink width at its parent')
    parent['verification']=verify_shared_leaf_certificate(parent,deadline=deadline,_proof_depth=proof_depth+1)
    cascaded=payload['format']==CASCADE_FORMAT
    general_count=payload['format']==GENERAL_COUNT_FORMAT
    if general_count:
        from compiler.general_count_dyadic_lift import construct as construct_general,verify as verify_general
        expected=construct_general(parent,payload['forms'],payload['phase'])
    elif cascaded:
        from compiler.cascaded_port_dyadic_lift import construct as construct_cascade,verify as verify_cascade
        expected=construct_cascade(parent,payload['prefix'],payload['cells'],payload['phase'])
    else:
        expected=construct(parent,payload['cells'],payload['phase'])
    raw=expected
    gauge=payload.get('coordinate_complement',0)
    if type(gauge)is not int or not 0<=gauge<1<<leaf['variables']:
        raise ValueError('bounded typed coordinate complement required')
    if gauge:
        from compiler.certified_cell_gauge import transform_program
        expected=transform_program(raw,gauge)
    proof=(verify_general(parent,raw) if general_count else
           verify_cascade(parent,raw) if cascaded else verify_composition(parent,raw))
    if gauge:
        from compiler.certified_cell_gauge import transport_proof
        proof=transport_proof(proof,raw,expected,gauge)
    operations=payload.get('post_transforms',[])
    if not isinstance(operations,list)or len(operations)>24:
        raise ValueError('bounded ordered typed-transform list required')
    for operation in operations:
        if not isinstance(operation,dict):raise ValueError('malformed ordered typed transform')
        previous=expected
        if operation.get('kind')=='complement'and set(operation)=={'kind','word'}:
            from compiler.certified_cell_gauge import transform_program,transport_proof
            expected=transform_program(previous,operation['word'])
            proof=transport_proof(proof,previous,expected,operation['word'])
        elif operation.get('kind')=='majority_polarity'and set(operation)=={'kind','axis','input'}:
            from compiler.majority_state_rechart import transform,transport_proof as rechart_proof
            expected=transform(previous,operation['axis'],operation['input'])
            proof=rechart_proof(proof,previous,expected,operation['axis'],operation['input'])
        else:raise ValueError('unknown or malformed ordered typed transform')
    if inverse_leaf_fingerprint(expected)!=inverse_leaf_fingerprint(leaf):
        raise ValueError('typed lifted polynomial or affine readouts changed')
    if ('certified_cell_program' in leaf
            and leaf['certified_cell_program']!=expected['certified_cell_program']):
        raise ValueError('typed lifted positive-atom program changed')
    return dict(proof,parent_fingerprint=inverse_leaf_fingerprint(parent),
        typed_parent_kind=next((k for k in KINDS if k in parent),'native_small_cube'),
        parent_modulus_halves_strictly=True,proof_depth=proof_depth,
        status='exact_typed_affine_port_dyadic_lift_verified')

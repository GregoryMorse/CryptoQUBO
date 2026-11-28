"""Bounded, portable ordered count cells with explicitly charged state.

Each integer root is nonnegative on the WHOLE Boolean cube.  On the
complete preceding zero graph its count digits are unique.  An ordered
head can either change only the left high bit (``carry``), or both high
bits (``orbit``).  The latter cancels arithmetically for odd operands, but
remains a physical, constrained state if a later cell reads it.  Neither
this finite verifier nor a successful cell is a uniform linear compiler.
"""
import copy
import time
from itertools import combinations
import numpy as np
from compiler.affine_count_circuit import expression
from compiler.butterfly_rewriter import program_for
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.streamed_count_dyadic_lift import _energy
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint

PROOF_FORMAT = 'cryptoqubo.streamed-sequential-integer-count-dyadic-lift-proof.16384.v1'
WORD_PROOF_FORMAT = 'cryptoqubo.streamed-sequential-three-bit-word-lift-proof.16384.v1'


def _layout(parent, blocks, phase, head_modes, *, word_bits=2):
    old, m = parent['variables'], parent['modulus']
    if (type(old) is not int or not 1 <= old <= 48 or type(m) is not int
            or not 4 <= m <= 32768 or m & (m-1) or parent['target'] != 1
            or not isinstance(blocks, list) or not 1 <= len(blocks) <= 8
            or len(phase) != old+1 or any(type(v) is not int or v not in (0,1) for v in phase)):
        raise ValueError('explicit bounded streamed sequential count lift required')
    axis = old
    for block in blocks:
        if (word_bits not in (2,3) or not isinstance(block, dict) or set(block) != {'form','weights'}
                or block['weights'] not in ([[2],[2,4]] if word_bits==2 else [[2],[2,4],[2,4,8]])):
            raise ValueError('reviewed one/two-output ordered binary-count block required')
        form = block['form']
        if (len(form) != axis+1 or any(type(v) is not int for v in form)
                or sum(map(abs,form)) >= 2**20):
            raise ValueError('ordered form may use only parent and EARLIER heads')
        axis += len(block['weights'])
    heads = axis-old
    if not 1 <= heads <= 8 or axis+1 > 64:
        raise ValueError('explicit eight-head/64-variable streamed state budget exceeded')
    modes = ['carry']*heads if head_modes is None else list(head_modes)
    if len(modes) != heads or any(v not in ('carry','orbit') for v in modes):
        raise ValueError('one exact carry/orbit mode for EACH physical head required')
    internal = []
    for j, mode in enumerate(modes):
        if mode == 'orbit' and any(old+j+1 < len(b['form']) and b['form'][old+j+1] for b in blocks):
            internal.append(old+j)
    return old, m, axis+1, modes, internal


def construct(parent, blocks, phase, head_modes=None):
    return _construct(parent,blocks,phase,head_modes,word_bits=2)


def construct_word(parent, blocks, phase, head_modes=None):
    """Explicit THREE-output profile; legacy construct() stays one/two-output."""
    return _construct(parent,blocks,phase,head_modes,word_bits=3)


def _construct(parent, blocks, phase, head_modes, *, word_bits):
    old, m, n, modes, internal = _layout(parent,blocks,phase,head_modes,word_bits=word_bits)
    program = copy.deepcopy(program_for(parent)); program['variables'] = n
    fingerprint = inverse_leaf_fingerprint(parent); axis = old
    for j, block in enumerate(blocks):
        terms = [(i,v) for i,v in enumerate(block['form'][1:]) if v]
        terms += [(axis+i,-w) for i,w in enumerate(block['weights'])]
        program['atoms'].append(dict(id='streamed_sequential_count:'+fingerprint[:24]+':'+str(j),
            kind='integer_root',form=expression(block['form'][0],terms)))
        axis += len(block['weights'])
    point = dict(modulus=2*m,target=1,variables=n,coefficients=coefficients(program),
        certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0])%(2*m),
        left_weights=[*(w+m*d for w,d in zip(parent['left_weights'],phase[1:])),*([m]*(n-old))],
        right_offset=parent['right_offset'],
        right_weights=[*parent['right_weights'],*(m if mode == 'orbit' else 0 for mode in modes),m],
        parent_fingerprint=fingerprint,sequential_count_blocks=copy.deepcopy(blocks),
        affine_high_lift_phase=list(phase),sequential_head_modes=modes,
        orbit_twisted_internal_state_axes=internal,charged_count_outputs=len(modes),
        construction='certified_streamed_sequential_integer_count_dyadic_lift',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    point['auxiliary_bits'] = sum(not a and not b for a,b in zip(point['left_weights'],point['right_weights']))
    return point


def attach(parent, child):
    from compiler.affine_port_lift_certificate import MATERIAL, KINDS
    anchor = {k:copy.deepcopy(parent[k]) for k in (*MATERIAL,*KINDS,'certified_cell_program') if k in parent}
    if not any(k in anchor for k in KINDS) and parent['variables'] > 24:
        raise ValueError('large ordered anchor needs an independently replayable typed proof')
    point = copy.deepcopy(child)
    format_=WORD_PROOF_FORMAT if any(b['weights']==[2,4,8] for b in child['sequential_count_blocks']) else PROOF_FORMAT
    point['affine_port_lift'] = dict(format=format_,parent=anchor,
        blocks=copy.deepcopy(child['sequential_count_blocks']),phase=copy.deepcopy(child['affine_high_lift_phase']),
        head_modes=list(child['sequential_head_modes']))
    return point


def _deadline(deadline):
    if deadline is not None and time.monotonic() >= deadline:
        raise TimeoutError('ordered streamed proof unfinished')


def verify(leaf, *, deadline=None, proof_depth=0):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
    _deadline(deadline)
    payload = leaf['affine_port_lift']
    if (payload.get('format') not in (PROOF_FORMAT,WORD_PROOF_FORMAT) or type(proof_depth) is not int or not 0 <= proof_depth < 4
            or payload.get('coordinate_complement',0) or payload.get('post_transforms')):
        raise ValueError('bounded untransformed ordered streamed typed proof required')
    parent = copy.deepcopy(payload['parent'])
    if parent['modulus']*2 != leaf['modulus'] or parent['variables'] >= leaf['variables']:
        raise ValueError('ordered typed parent must strictly halve modulus and shrink width')
    blocks, phase, modes = (payload[k] for k in ('blocks','phase','head_modes'))
    constructor=construct_word if payload['format']==WORD_PROOF_FORMAT else construct
    expected = constructor(parent,blocks,phase,modes)
    if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(leaf):
        raise ValueError('ordered polynomial or both affine readouts changed')
    if 'certified_cell_program' in leaf and leaf['certified_cell_program'] != expected['certified_cell_program']:
        raise ValueError('ordered positive-atom program changed')
    verify_leaf_program(expected)
    proof = verify_shared_leaf_certificate(parent,deadline=deadline,_proof_depth=proof_depth+1)
    zeros = proof['all_zero_words']; old, n, m = parent['variables'],leaf['variables'],parent['modulus']
    if (len(zeros) != m//2 or len(zeros) > 16384 or len(set(zeros)) != len(zeros)
            or any(type(w) is not int or not 0 <= w < 1 << old for w in zeros)):
        raise ValueError('bounded complete unique ordered parent chart required')
    words = np.asarray(zeros,dtype=np.uint64)
    B = ((words[:,None] >> np.arange(old,dtype=np.uint64))&1).astype(np.int64)
    if np.any(_energy(parent['coefficients'],B)):
        raise ValueError('ordered parent chart failed sparse energy replay')
    for side in ('left','right'):
        if abs(parent[side+'_offset'])+sum(map(abs,parent[side+'_weights'])) >= 2**30:
            raise ValueError('bounded ordered raw decoder arithmetic required')
    L,R = [parent[s+'_offset']+B@np.asarray(parent[s+'_weights'],dtype=np.int64) for s in ('left','right')]
    if (np.any((L*R-1)%m) or np.any((L&1) != 1) or np.any((R&1) != 1)
            or len(set(map(int,L%m))) != m//2):
        raise ValueError('ordered parent raw inverse-unit arithmetic failed')
    carry = ((L*R-1)//m)&1
    high_phase = np.column_stack((np.ones(len(B),dtype=np.int64),B))@np.asarray(phase,dtype=np.int64)
    graph = B.copy(); extension = words.copy(); axis = old; ranges = []
    for block in blocks:
        _deadline(deadline)
        S = np.column_stack((np.ones(len(graph),dtype=np.int64),graph))@np.asarray(block['form'],dtype=np.int64)
        if np.any((S < 0)|(S >= 1 << (len(block['weights'])+1))):
            raise ValueError('ordered count is outside its complete PRECEDING zero-graph range')
        ranges.append([int(S.min()),int(S.max())])
        for j in range(len(block['weights'])):
            high = ((S >> (j+1))&1).astype(np.int64)
            graph = np.column_stack((graph,high))
            extension |= high.astype(np.uint64) << np.uint64(axis+j)
            if modes[axis+j-old] == 'carry':
                high_phase += high
        axis += len(block['weights'])
    if np.any((high_phase-carry)&1):
        raise ValueError('ordered carry heads and phase fail original RAW-decoder carry')
    child_words = np.concatenate((extension,extension | (np.uint64(1) << np.uint64(n-1))))
    if len(child_words) > 32768 or len(set(map(int,child_words))) != len(child_words):
        raise ValueError('ordered child graph exceeds budget or repeats an extension')
    C = ((child_words[:,None] >> np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    x,y = [(leaf[s+'_offset']+C@np.asarray(leaf[s+'_weights'],dtype=np.int64))%leaf['modulus']
           for s in ('left','right')]
    if (np.any(_energy(leaf['coefficients'],C)) or np.any(x*y%leaf['modulus'] != 1)
            or len(set(map(int,x))) != m):
        raise ValueError('ordered complete child graph failed energy or inverse-unit coverage')
    # Independent coefficient identity: every quadratic is fixed by weights0,1,2.
    points = [0,*(1 << i for i in range(n)),*((1 << i)|(1 << j) for i,j in combinations(range(n),2))]
    P = ((np.asarray(points,dtype=np.uint64)[:,None] >> np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    actual = _energy(parent['coefficients'],P[:,:old]); axis = old
    for block in blocks:
        _deadline(deadline)
        S = np.column_stack((np.ones(len(P),dtype=np.int64),P[:,:axis]))@np.asarray(block['form'],dtype=np.int64)
        S -= P[:,axis:axis+len(block['weights'])]@np.asarray(block['weights'],dtype=np.int64)
        actual += S*(S-1)//2
        axis += len(block['weights'])
    if not np.array_equal(_energy(leaf['coefficients'],P),actual):
        raise ValueError('independent ordered quadratic-basis identity failed')
    _deadline(deadline)
    return dict(status='exact_streamed_sequential_count_dyadic_lift_verified',
        all_zero_words=sorted(map(int,child_words)),unit_pairs=m,
        parent_fingerprint=inverse_leaf_fingerprint(parent),proof_depth=proof_depth,
        charged_count_outputs=len(modes),complete_preceding_integer_ranges=ranges,
        orbit_twisted_internal_state_axes=expected['orbit_twisted_internal_state_axes'],
        exact_raw_decoder_carry_replayed=True,globally_nonnegative_integer_root_sum_reconstructed=True,
        complete_zero_chart_by_topological_unique_digits=True,
        independent_quadratic_basis_identity_points=len(points),invalid_semantic_gap_lower_bound=1,
        independent_full_child_native_cube_enumerated=False,parent_modulus_halves_strictly=True,
        streamed_row_budget=32768,uniform_linear_recurrence_proved=False)

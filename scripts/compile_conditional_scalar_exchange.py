"""Compose a scalar exchange using a freshly proved complete parent zero set.

Keep the retained literal count gates. Their sum with the inherited parent
has integer gap>=1 outside its complete zero graph. A coefficientwise global
lower bound repairs an arbitrary conditional scalar quadratic. This is NOT
a bounded-coefficient or uniform construction, and does not publish caches.
"""
from pathlib import Path
from itertools import combinations
import argparse, hashlib, json, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as fresh_parent, composed_base_identity
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.search_all_retained_count import published_teacher_forms
from scripts.compile_conditional_promoted_carry import counted_export
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.verify_seeded_frontier_composition import root_penalty_scalar, polynomial
from compiler.affine_root_qubo import adjacent_root_penalty
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients, metrics
from sat_qubo.modular_qubo import qubo_energy
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def scalar_energy(q,bits):
    return q[-1]+sum(v*b for v,b in zip(q,bits))+sum(v*bits[i]*bits[j]for(i,j),v in zip(combinations(range(len(bits)),2),q[len(bits):-1]))


def run(source,carry,candidate,reference,parent_carry,parent_proof,output,phase_mask=None):
    started=time.monotonic()
    if output.exists():raise ValueError('fresh immutable composition output required')
    saved=json.loads(candidate.read_text());known=json.loads(carry.read_text())
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()
            or known['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or known['parent_carry_sha256']!=hashlib.sha256(parent_carry.read_bytes()).hexdigest()
            or known['parent_proof_sha256']!=hashlib.sha256(parent_proof.read_bytes()).hexdigest()):raise ValueError('conditional chart or source proof chain changed')
    rows=[q for q in saved['queries']if q.get('coefficients')and(phase_mask is None or q['phase_mask']==phase_mask)]
    if len(rows)!=1:raise ValueError('one exact conditional candidate required')
    selected=rows[0];pair=selected['pair'];kept=selected['retained_input_axes']
    if kept!=[j for j in range(8)if j not in pair]or len(pair)!=2:raise ValueError('actual two-to-one exchange with all retained gates required')
    prepared=fresh_parent(reference,parent_carry,parent_proof,output.with_suffix('.parent-preflight.json'))
    base=prepared['source_base']
    if composed_base_identity(base)!=composed_base_identity(known['parent_base']):raise ValueError('fresh complete parent differs from submitted care')
    g=promoted_geometry(base);n=base['width'];inputs=n+1;k=len(kept)+1;width=inputs+k;M=g['modulus'];m=g['parent_modulus']
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    actual=np.asarray([[1,*(word>>i&1 for i in range(inputs))]for word in g['words']],dtype=np.int64)
    forms=published_teacher_forms(known,inputs+1);counts=actual@forms.T
    if(not np.array_equal(actual,A)or not np.array_equal(teacher,forms)or np.any((counts<0)|(counts>3))
            or not np.array_equal(counts//2,old)):raise ValueError('source rows are not the COMPLETE freshly derived parent zero fiber')
    phase_input=np.asarray([selected['phase_mask']>>j&1 for j in range(inputs+1)],dtype=np.int64)
    targets=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phase_input%2)
    q=tuple(selected['coefficients'])
    if len(q)!=width*(width+1)//2+1 or any(type(v)is not int for v in q):raise ValueError('exact complete conditional polynomial required')
    lower=sum(min(0,v)for v in q);lam=1-lower
    prefix=restrict_coefficients(tuple(base['seed']),tuple((i,0,1)for i in range(n)),width)
    penalties=[prefix]
    for j,index in enumerate(kept):
        c=int(forms[index,0]);row=[*map(int,forms[index,1:]),*([0]*k)];row[inputs+j]=-2
        term=adjacent_root_penalty(c,row)
        if polynomial(term,width)!=root_penalty_scalar(c,row):raise ValueError('retained integer-root polynomial identity failed independent scalar expansion')
        penalties.append(term)
    parent=tuple(sum(v)for v in zip(*penalties));total=tuple(lam*a+b for a,b in zip(parent,q))
    if sum(map(abs,total))>=1<<54:raise ValueError('unsafe integer composition envelope')
    parity=[];core_words=[]
    for r,word in enumerate(g['words']):
        bits=[word>>i&1 for i in range(inputs)]+list(map(int,old[r,kept]))
        energies=[scalar_energy(q,(*bits,h))for h in(0,1)]
        h=int(targets[r])
        if energies[h]!=0 or energies[1-h]<1:raise ValueError('conditional graph failed independent scalar energy replay')
        core=word|sum(int(b)<<(inputs+j)for j,b in enumerate((*old[r,kept],h)))
        values=tuple(core>>i&1 for i in range(width))
        if scalar_energy(parent,values)!=0 or scalar_energy(total,values)!=0:raise ValueError('new complete zero is not zero in composed polynomial')
        core_words.append(core);parity.append(sum(values[inputs:])%2)
    column=sum(v<<i for i,v in enumerate(parity));rem,mask=BinarySpan(((1<<len(g['words']))-1,*g['columns'])).reduce(g['carry']^column)
    if rem:raise ValueError('new scalar state does not recover exact arithmetic carry')
    phase=tuple(mask>>j&1 for j in range(inputs+1));balanced=balance_promoted_top_phase(base,phase,k)
    right_phase=balanced['right_lift_phase'];effective=balanced['effective_left_lift_phase']
    left=tuple((v+m*b)%M for v,b in zip((*base['left_weights'],-g['unit']),effective[1:]))+(m,)*k
    right=tuple((v+m*b)%M for v,b in zip((*base['right_weights'],g['unit']),right_phase[1:]))+(0,)*k
    lo=(base['left_offset']+m*effective[0])%M;ro=(base['right_offset']+m*right_phase[0])%M
    if any(not a and not b for a,b in zip(left,right)):raise ValueError('unaccounted zero-weight coordinate')
    high=(M//8,M//4,M//2)
    leaf=dict(modulus=M,target=1,variables=width+3,auxiliary_bits=0,left_offset=lo,right_offset=ro,
              left_weights=(*left,*((-v)%M for v in high)),right_weights=(*right,*high),
              coefficients=restrict_coefficients(total,tuple((i,0,1)for i in range(width)),width+3),
              interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False)
    zeros=[word+(h<<width)for word in core_words for h in range(8)]
    exported=counted_export(leaf,zeros,finite_direct_frontier=True)
    if exported['existing_variables']!=balanced['child_disjoint_ports']:raise ValueError('physical COPY/offset accounting differs')
    result=dict(format='cryptoqubo.composed-conditional-scalar-exchange.v1',
                status='finite_conditional_scalar_exchange_composition_verified',
                source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
                candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),selected_phase_mask=selected['phase_mask'],
                reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),parent_carry_sha256=hashlib.sha256(parent_carry.read_bytes()).hexdigest(),
                parent_proof_sha256=hashlib.sha256(parent_proof.read_bytes()).hexdigest(),
                independent_parent_preflight=output.with_suffix('.parent-preflight.json').name,
                conditional_coefficients=q,retained_current_outputs=kept,replaced_outputs=pair,
                complete_parent_care_rows=len(g['words']),all_conditional_graph_energies_independently_replayed=True,
                retained_gates_globally_nonnegative_by_integer_root_identity=True,
                parent_plus_retained_zero_graph_complete=True,parent_plus_retained_integer_gap_at_least=1,
                global_conditional_Boolean_lower_bound=lower,parent_multiplier=lam,off_parent_graph_gap_at_least=lam+lower,
                affine_phase=phase,right_lift_phase=right_phase,
                shared_leaf=leaf,shared_metrics=metrics(leaf),disjoint_leaf=exported,port_accounting=balanced,
                public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result)
    print('COMPOSED',M,'variables',exported['existing_variables'],'maxQ',exported['max_abs_coefficient'],
          'NNZ',exported['nonzero_coefficients'],'parent multiplier',lam,flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','candidate','reference','parent-carry','parent-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--phase-mask',type=int)
    a=p.parse_args();run(a.source,a.carry,a.candidate,a.reference,a.parent_carry,a.parent_proof,a.output,a.phase_mask)

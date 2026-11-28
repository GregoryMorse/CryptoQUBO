"""Exact GF(2) recognition of two-output population-quotient Hensel lifts.

The integer root is an existing certified technology, not a newly claimed
counter identity. The new search uses the complete signed/weighted/offset
four-input technology catalog (or explicit5..7-input literal family), quotients by old affine columns, and tests
all three nonzero combinations of its two carry outputs at once. Every
positive receives a portable parent-plus-root arithmetic certificate.
Restricted-family failure is NOT an inverse-circuit lower bound.
"""
from itertools import combinations,product
import copy
import hashlib,json
import time
import numpy as np
from compiler.boolean_readout_module import packed
from compiler.popcount_affine_cell_catalog import carry,HIGH,verify as verify_library
from compiler.popcount_relation_cell import quotient_penalty
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import verify_leaf_program
from compiler.streamed_count_dyadic_lift import _energy
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,verify_shared_leaf_certificate,metrics
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector

PROOF_FORMAT='cryptoqubo.population-quotient-dyadic-lift-proof.16384.v1'


def construct(parent,inputs,spec,modes,phase):
    old,m=parent['variables'],parent['modulus'];n=old+3
    if(type(old)is not int or not 4<=old<=48 or type(m)is not int or not 8<=m<=32768 or m&(m-1)
            or parent['target']!=1 or not 4<=len(inputs)<=7 or len(phase)!=old+1
            or any(type(v)is not int or v not in(0,1)for v in phase)
            or len(modes)!=2 or any(type(v)is not int or v not in(0,1)for v in modes)):
        raise ValueError('explicit4..7-input/two-output bounded quotient lift required')
    cell=quotient_penalty(old,inputs,weights=spec['input_weights'],flips=spec['flips'],offset=spec['offset'])
    c,L,P=_zero_auxiliary_terms(parent['coefficients'],old)
    inherited=_zero_auxiliary_vector(c,[*L,0,0,0],P)
    c,L,P=_zero_auxiliary_terms(cell,old+2)
    root=_zero_auxiliary_vector(c,[*L,0],P)
    child=dict(modulus=2*m,target=1,variables=n,auxiliary_bits=0,
        coefficients=[int(a+b)for a,b in zip(inherited,root)],
        left_offset=(parent['left_offset']+m*phase[0])%(2*m),
        left_weights=[*((w+m*d)%(2*m)for w,d in zip(parent['left_weights'],phase[1:])),m,m,m],
        right_offset=parent['right_offset'],right_weights=[*parent['right_weights'],*(0 if v else m for v in modes),m],
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction='verified_parent_plus_two_output_population_quotient_dyadic_lift',
        parent_fingerprint=inverse_leaf_fingerprint(parent),uniform_linear_recurrence_proved=False,
        global_minimality_proved=False)
    child['auxiliary_bits']=sum(not a and not b for a,b in zip(child['left_weights'],child['right_weights']))
    if 'certified_cell_program'in parent:
        program=copy.deepcopy(parent['certified_cell_program']);program['variables']=n
        constant=spec['offset']+sum(w*(spec['flips']>>j&1)for j,w in enumerate(spec['input_weights']))
        terms=[(i,spec['input_weights'][j]*(1-2*(spec['flips']>>j&1)))for j,i in enumerate(inputs)]
        program['atoms'].append(dict(id='population_quotient:'+inverse_leaf_fingerprint(parent)[:24],
            kind='integer_root',form=expression(constant,[*terms,(old,-2),(old+1,-4)])))
        child['certified_cell_program']=program;verify_leaf_program(child)
    return child


def verify(leaf,*,deadline=None,proof_depth=0):
    """Replay parent, unique two-output root, raw carry and whole child graph."""
    payload=leaf['affine_port_lift']
    if(payload.get('format')!=PROOF_FORMAT or type(proof_depth)is not int or not 0<=proof_depth<4
            or set(payload)!={'format','parent','inputs','spec','modes','phase'}):
        raise ValueError('bounded untransformed parent-plus-population proof required')
    parent=copy.deepcopy(payload['parent']);old=parent['variables'];m=parent['modulus']
    expected=construct(parent,payload['inputs'],payload['spec'],payload['modes'],payload['phase'])
    if inverse_leaf_fingerprint(leaf)!=inverse_leaf_fingerprint(expected):
        raise ValueError('population lift polynomial or affine readouts changed')
    if ('certified_cell_program'in leaf and leaf['certified_cell_program']!=expected.get('certified_cell_program')):
        raise ValueError('population lift positive-atom program changed')
    if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('population proof unfinished')
    proof=verify_shared_leaf_certificate(parent,deadline=deadline,_proof_depth=proof_depth+1)
    zeros=proof['all_zero_words']
    if len(zeros)!=m//2 or len(zeros)>16384 or len(set(zeros))!=len(zeros):
        raise ValueError('bounded complete parent unit chart required')
    raw=np.asarray(zeros,dtype=np.uint64)
    B=((raw[:,None]>>np.arange(old,dtype=np.uint64))&1).astype(np.int64)
    inputs=payload['inputs'];spec=payload['spec'];modes=payload['modes']
    count=spec['offset']+sum(w*(B[:,i]^(spec['flips']>>j&1))for j,(i,w)in enumerate(zip(inputs,spec['input_weights'])))
    if np.any((count<0)|(count>7)):raise ValueError('population count outside unique two-output range')
    head=np.column_stack(((count>>1)&1,(count>>2)&1))
    extension=raw.copy()
    for j in range(2):extension|=head[:,j].astype(np.uint64)<<np.uint64(old+j)
    words=np.concatenate((extension,extension|(np.uint64(1)<<np.uint64(old+2))))
    n=old+3;C=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    left,right=[(leaf[s+'_offset']+C@np.asarray(leaf[s+'_weights'],dtype=np.int64))%(2*m)for s in('left','right')]
    if(np.any(_energy(leaf['coefficients'],C))or np.any((left*right)%(2*m)!=1)
            or len(set(map(int,left)))!=m or np.any((left&1)!=1)):
        raise ValueError('complete lifted unit graph fails energy or arithmetic')
    # Independent scalar quadratic-basis identity, not a comparison of
    # two copies of the constructor's vector expansion.
    points=[0,*(1<<i for i in range(n)),*((1<<i)|(1<<j)for i,j in combinations(range(n),2))]
    bits=((np.asarray(points,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    S=spec['offset']+sum(w*(bits[:,i]^(spec['flips']>>j&1))for j,(i,w)in enumerate(zip(inputs,spec['input_weights'])))
    S-=2*bits[:,old]+4*bits[:,old+1]
    if not np.array_equal(_energy(leaf['coefficients'],bits),_energy(parent['coefficients'],bits[:,:old])+S*(S-1)//2):
        raise ValueError('independent complete quadratic identity failed')
    if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('population proof unfinished')
    return dict(status='exact_parent_plus_population_quotient_dyadic_lift_verified',all_zero_words=sorted(map(int,words)),
        unit_pairs=m,parent_fingerprint=inverse_leaf_fingerprint(parent),proof_depth=proof_depth,
        globally_nonnegative_by_verified_parent_and_integer_root=True,
        complete_zero_chart_by_unique_two_output_count_and_free_high_orbit=True,
        physical_count_outputs=2,implicit_parity_not_physical=True,independent_quadratic_basis_points=len(points),
        independent_full_child_native_cube_enumerated=False,uniform_linear_recurrence_proved=False)


def nonlinear_masks(spec,size=4):
    """Independent GF(2) ANF, not the integer HNF used to group recipes."""
    if not 4<=size<=7 or len(spec['input_weights'])!=size:raise ValueError('reviewed4..7-input count required')
    if size==4:values=carry(spec).copy()
    else:
        B=np.asarray([[(word>>i)&1 for i in range(size)]for word in range(1<<size)],dtype=np.int64)
        count=spec['offset']+sum(w*(B[:,i]^(spec['flips']>>i&1))for i,w in enumerate(spec['input_weights']))
        values=np.column_stack(((count>>1)&1,(count>>2)&1))
    for i in range(size):
        for word in range(1<<size):
            if word>>i&1:values[word]^=values[word^(1<<i)]
    high=[word for word in range(1<<size)if word.bit_count()>=2]
    return tuple(sum((int(values[word,j])&1)<<k for k,word in enumerate(high))for j in range(2))


def higher_specifications(size):
    if size not in(5,6,7):raise ValueError('explicit higher-fan-in profile required')
    for weights in product(range(1,min(4,8-size)+1),repeat=size):
        if sum(weights)>7:continue
        for offset in range(8-sum(weights)):
            for flips in range(1<<size):yield dict(input_weights=list(weights),offset=offset,flips=flips)


def technology(library,fanin=4):
    checked=verify_library(library);recipes={}
    if fanin==4:entries=library['entries']
    else:
        entries=[]
        for spec in higher_specifications(fanin):
            q=quotient_penalty(fanin,list(range(fanin)),weights=spec['input_weights'],offset=spec['offset'],flips=spec['flips'])
            identity=hashlib.sha256(json.dumps(spec,sort_keys=True,separators=(',',':')).encode()).hexdigest()
            entries.append(dict(spec,id=identity,maxQ=max(map(abs,q)),nnz=sum(v!=0 for v in q),L1=sum(map(abs,q))))
        checked=dict(raw_cells_covered=len(entries),input_variables=fanin,
            four_input_anchor_verified=checked,integer_HNF_classification_NOT_claimed=True,
            root_identity='P(S-2u-4v),S=offset+positiveweightedliteralpopulationin0..7')
    for entry in entries:
        masks=nonlinear_masks(entry,fanin)
        for modes in((1,0),(0,1),(1,1)):
            mask=(masks[0]if modes[0]else 0)^(masks[1]if modes[1]else 0)
            if not mask:continue
            score=(entry['maxQ'],entry['nnz'],entry['L1'],entry['id'],modes)
            if mask not in recipes or score<recipes[mask]['score']:
                recipes[mask]=dict(entry=entry,modes=modes,score=score)
    return recipes,checked


def complete_chart(parent):
    old,m=parent['variables'],parent['modulus']
    if (type(old)is not int or not 4<=old<=48 or type(m)is not int
            or not 8<=m<=32768 or m&(m-1)or parent['target']!=1):
        raise ValueError('explicit48-coordinate/16384-row quotient lift profile required')
    proof=verify_shared_leaf_certificate(parent);zeros=proof['all_zero_words']
    if len(zeros)!=m//2 or len(zeros)>16384 or len(set(zeros))!=len(zeros):
        raise ValueError('complete unique parent inverse-unit chart required')
    words=np.asarray(zeros,dtype=np.uint64)
    bits=((words[:,None]>>np.arange(old,dtype=np.uint64))&1).astype(np.int64)
    if np.any(_energy(parent['coefficients'],bits)):raise ValueError('parent zero energy changed')
    if any(abs(parent[s+'_offset'])+sum(map(abs,parent[s+'_weights']))>=2**30 for s in('left','right')):
        raise ValueError('bounded exact raw operand arithmetic required')
    left,right=[parent[s+'_offset']+bits@np.asarray(parent[s+'_weights'],dtype=np.int64)for s in('left','right')]
    if (np.any((left*right-1)%m)or np.any((left&1)!=1)or np.any((right&1)!=1)
            or len(set(map(int,left%m)))!=m//2):
        raise ValueError('complete parent unit arithmetic changed')
    columns=tuple(packed(bits[:,i])for i in range(old))
    return zeros,columns,packed(((left*right-1)//m)&1)


def instantiate(parent,inputs,entry,modes,phase):
    """Use typed parent/root/orbit composition, charging every physical bit."""
    from compiler.affine_port_lift_certificate import MATERIAL,KINDS
    spec={k:copy.deepcopy(entry[k])for k in('input_weights','offset','flips')}
    child=construct(parent,list(inputs),spec,list(modes),list(phase))
    anchor={k:copy.deepcopy(parent[k])for k in(*MATERIAL,*KINDS,'certified_cell_program')if k in parent}
    child['affine_port_lift']=dict(format=PROOF_FORMAT,parent=anchor,inputs=list(inputs),spec=spec,
        modes=list(modes),phase=list(phase))
    child['population_quotient_technology']=dict(class_id=entry['id'],inputs=list(inputs),
        input_weights=list(entry['input_weights']),offset=entry['offset'],input_NOTs=entry['flips'],
        correction_heads=list(modes),physical_outputs=2,parity_is_affine_not_a_physical_output=True)
    return child


def recognize(parent,library,*,seconds=120,fanin=4):
    if not 0<seconds<=260:raise ValueError('finite quotient-recognition deadline required')
    started=time.monotonic();recipes,checked=technology(library,fanin)
    zeros,columns,carry_target=complete_chart(parent);old=len(columns)
    span=BinarySpan(((1<<len(zeros))-1,*columns));target=span.reduce(carry_target)[0]
    report=dict(status='four_input_population_quotient_lift_running',parent_modulus=parent['modulus'],
        parent_variables=old,parent_fingerprint=inverse_leaf_fingerprint(parent),complete_parent_rows=len(zeros),
        technology=checked,nonlinear_GF2_recipe_masks=len(recipes),windows_tested=0,
        input_fanin=fanin,
        quotient_signatures_tested=0,all_input_windows_tested=False,all_four_input_windows_tested=False,candidate=None,
        solver_invoked=False,global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        scope=f'One{fanin}-physical-input2-output signed/weighted/offset count quotient plus one free high-orbit bit.')
    if target==0:
        report.update(status='parent_next_carry_already_affine_NO_counter_needed',seconds=time.monotonic()-started)
        return report
    # Compile all needed XORs once. No table of pairs of complete-care
    # columns is allocated; the working storage stays a few hundred ints.
    closure=set(recipes)
    for mask in list(closure):
        while mask:
            closure.add(mask);mask&=mask-1
    ordered=sorted(closure);positions={mask:i+1 for i,mask in enumerate(ordered)}
    program=[(positions.get(mask&(mask-1),0),(mask&-mask).bit_length()-1,recipes.get(mask))for mask in ordered]
    high=[word for word in range(1<<fanin)if word.bit_count()>=2]
    used_axes={axis for _previous,axis,_recipe in program}
    for inputs in combinations(range(old),fanin):
        if time.monotonic()-started>=seconds:
            report['status']=f'{fanin}_input_quotient_search_deadline_NOT_infeasibility';break
        products=[0]*len(high)
        for at in used_axes:
            word=high[at]
            value=(1<<len(zeros))-1
            for j in range(fanin):
                if word>>j&1:value&=columns[inputs[j]]
            products[at]=span.reduce(value)[0]
        values=[0]*(len(program)+1);report['windows_tested']+=1
        for at,(previous,axis,recipe)in enumerate(program,1):
            value=values[previous]^products[axis];values[at]=value
            if recipe is None:continue
            report['quotient_signatures_tested']+=1
            if value!=target:continue
            entry=recipe['entry'];modes=recipe['modes']
            # Rebuild actual two Boolean columns from the literal count,
            # then recover provenance independently of the ANF signature.
            actual=[]
            for word in zeros:
                count=entry['offset']+sum(w*(((word>>i)&1)^(entry['flips']>>j&1))
                    for j,(i,w)in enumerate(zip(inputs,entry['input_weights'])))
                actual.append(((count>>1)&1)*modes[0]^((count>>2)&1)*modes[1])
            remainder,provenance=span.reduce(carry_target^packed(actual))
            if remainder:raise ValueError('ANF quotient and complete Boolean lift identity disagree')
            phase=[provenance>>j&1 for j in range(old+1)]
            child=instantiate(parent,inputs,entry,modes,phase)
            child['verification']=verify(child)
            report.update(status='exact_verified_two_output_population_quotient_lift',candidate=child,
                          candidate_metrics=metrics(child),seconds=time.monotonic()-started)
            return report
    else:
        report.update(status=f'all_{fanin}_input_technology_quotient_windows_exhausted',
                      all_input_windows_tested=True,all_four_input_windows_tested=fanin==4)
    report['seconds']=time.monotonic()-started
    return report

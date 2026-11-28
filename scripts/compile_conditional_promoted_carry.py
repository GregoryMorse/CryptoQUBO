"""Compile a conditional carry cell with an independently proved domain repair.

No flat large-cube certificate or verification flag is trusted. Recheck the
complete parent active cube, local cube (or sparse care graph with a rigorous
global polynomial lower bound), all actual local zero codes, lifted arithmetic,
explicit coefficient embeddings, COPY contraction
and four offset faces. A local cell may be negative outside the parent care
domain: lambda=1-min(E_cell) gives strict positivity whenever E_parent>0.
This is a finite constructor, not an all-width recurrence or min-size claim.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_promoted_orbit_carry_cells import gate_coefficients
from scripts.derive_dyadic_quadratic_gate_lift import Signal
from scripts.recognize_promoted_carry_windows import pattern_columns
from scripts.synthesize_promoted_carry_relation_cell import audit_cell,audit_sparse_conditional_cell
from scripts.polish_streaming_fixed_leaf import atomic_json,score,features
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients,metrics
from sat_qubo.modular_qubo import qubo_energy,_covered_residues


def conditional_multiplier(local_minimum):
    if type(local_minimum) is not int:raise ValueError('exact integer local lower bound required')
    return max(1,1-local_minimum)


def direct_literal_gate_polynomial(kind,ports,phases,output,width,*,output_phase=0):
    ports=tuple(ports);phases=tuple(phases)
    if len(phases)!=len(ports) or any(type(p) is not int or p not in (0,1) for p in phases):
        raise ValueError('literal Boolean phase for every direct gate input required')
    if type(output_phase) is not int or output_phase not in (0,1):raise ValueError('literal Boolean output phase required')
    gate=Signal('literal-direct-gate',0,0,kind,ports,(0,)*len(ports))
    q=gate_coefficients(gate,output,width)
    aliases=[(i,0,1) for i in range(width)]
    for i,p in zip(ports,phases):aliases[i]=(i,p,1-2*p)
    aliases[output]=(output,output_phase,1-2*output_phase)
    return restrict_coefficients(q,tuple(aliases),width)


def verify_direct_gate_sum(q,inputs,outputs,gates):
    """Exact constant-size gate cubes plus coefficientwise sum equality.

    This certifies global nonnegativity without a2^(inputs+outputs) scan.
    Metadata cannot assert positivity:a changed term or wrong gate is rejected.
    """
    if len(gates)!=outputs or type(outputs)is not int or not 1<=outputs<=32:raise ValueError('one explicit direct gate per output required')
    if type(inputs)is not int or not 1<=inputs<=64:raise ValueError('bounded literal input count required')
    width=inputs+outputs
    if len(q)!=width*(width+1)//2+1 or any(type(v)is not int for v in q):
        raise ValueError('complete exact integer gate-sum polynomial required')
    total=[0]*len(q);audits=[]
    for j,g in enumerate(gates):
        kind=g['kind'];ports=tuple(g['inputs'])
        if kind not in ('and','majority') or len(ports)!=(2 if kind=='and' else 3) or any(type(i) is not int or not 0<=i<inputs+j for i in ports):
            raise ValueError('literal acyclic AND2/Maj3 input axes required')
        phases=tuple(g.get('phases',(0,)*len(ports)))
        output_phase=g.get('output_phase',0)
        term=direct_literal_gate_polynomial(kind,ports,phases,inputs+j,width,output_phase=output_phase)
        for word in range(1<<(len(ports)+1)):
            bits=[0]*width
            for p,i in enumerate(ports):bits[i]=word>>p&1
            bits[inputs+j]=word>>len(ports)&1
            literals=[bits[i]^p for i,p in zip(ports,phases)]
            expected=int(all(literals)) if kind=='and' else int(sum(literals)>=2)
            energy=qubo_energy(term,bits)
            if energy<0 or (energy==0)!=(bits[inputs+j]==(expected^output_phase)):raise ValueError('direct gate cube failed exact nonnegative graph audit')
        total=[int(a+b) for a,b in zip(total,term)]
        audit=dict(kind=kind,inputs=ports,output=inputs+j,assignments=1<<(len(ports)+1))
        if any(phases):audit['input_literal_phases']=phases
        if output_phase:audit['output_literal_phase']=output_phase
        audits.append(audit)
    if tuple(total)!=tuple(q):raise ValueError('claimed direct gate sum differs coefficientwise from cell')
    return dict(exact_integer_gate_cubes=audits,coefficientwise_sum_verified=True,
        global_nonnegativity_proved=True,exponential_joint_feature_matrix_NOT_required=True)


def audit_direct_gate_care(q,inputs,outputs,gates,sparse):
    """A checked acyclic sum has exactly one output code for EVERY input.

    Constant-size gate cubes prove that fact globally. Evaluate the unique
    DAG code on each required care input, avoiding a2^outputs output scan.
    No submitted positivity flag or stored output code is trusted.
    """
    proof=verify_direct_gate_sum(q,inputs,outputs,gates);zeroes={}
    for word,parity in sparse:
        if(type(word)is not int or not 0<=word<1<<inputs or word in zeroes
                or type(parity)is not int or parity not in(0,1)):
            raise ValueError('distinct literal care inputs and parity required')
        bits=[word>>i&1 for i in range(inputs)]
        for gate in gates:
            values=[bits[i]^p for i,p in zip(gate['inputs'],gate.get('phases',(0,)*len(gate['inputs'])))]
            out=int(all(values))if gate['kind']=='and'else int(sum(values)>=2)
            bits.append(out^gate.get('output_phase',0))
        code=sum(v<<i for i,v in enumerate(bits[inputs:]))
        if(code.bit_count()%2!=parity or qubo_energy(q,bits)!=0):
            raise ValueError('unique direct gate code fails required carry parity or energy')
        zeroes[word]=(code,)
    if not zeroes:raise ValueError('nonempty actual care domain required')
    return dict(global_integer_energy_lower_bound=0,direct_gate_sum_certificate=proof,
        zero_output_words_by_live_pattern=zeroes,unique_output_code_for_every_input_proved=True,
        all_live_inputs_checked=len(zeroes),joint_output_cube_enumeration_NOT_required=True)


def audit_affine_root_care(q,inputs,outputs,gates,sparse):
    """Fresh coefficient and Boolean-care proof for integer-root cells.

    Each summand is t(t-1)/2 with integral affine t on the ENTIRE cube.
    On care the two/three inputs are Boolean, so its unique zero output is
    AND/majority. No extra Boolean root inputs are allocated or assumed.
    """
    from compiler.affine_root_qubo import affine_count_gate_penalty
    width=inputs+outputs
    if(type(inputs)is not int or not 1<=inputs<=64 or type(outputs)is not int or not 1<=outputs<=32
            or len(gates)!=outputs or len(q)!=width*(width+1)//2+1 or any(type(v)is not int for v in q)):
        raise ValueError('complete bounded integer root-cell polynomial required')
    total=[0]*len(q);forms=[]
    for j,gate in enumerate(gates):
        values=tuple((c,tuple(row))for c,row in gate['forms'])
        if(gate['kind']not in('and','majority')or len(values)!=(2 if gate['kind']=='and'else 3)
                or any(len(row)!=inputs or any(type(v)is not int for v in(c,*row))for c,row in values)):
            raise ValueError('explicit integer-affine AND2/Maj3 input forms required')
        term=affine_count_gate_penalty(values,inputs+j,width)
        total=[a+b for a,b in zip(total,term)];forms.append(values)
    if tuple(total)!=tuple(q):raise ValueError('root penalty sum differs coefficientwise from submitted cell')
    zeroes={}
    for word,parity in sparse:
        if(type(word)is not int or not 0<=word<1<<inputs or word in zeroes
                or type(parity)is not int or parity not in(0,1)):
            raise ValueError('distinct literal care inputs and parity required')
        bits=[word>>i&1 for i in range(inputs)];outs=[]
        for values,gate in zip(forms,gates):
            evaluated=[c+sum(a*b for a,b in zip(row,bits))for c,row in values]
            if any(v not in(0,1)for v in evaluated):raise ValueError('affine root is not Boolean on actual care')
            outs.append(int(all(evaluated))if gate['kind']=='and'else int(sum(evaluated)>=2))
        code=sum(v<<i for i,v in enumerate(outs))
        if code.bit_count()%2!=parity or qubo_energy(q,(*bits,*outs)):
            raise ValueError('unique root-cell code fails required carry parity or energy')
        zeroes[word]=(code,)
    if not zeroes:raise ValueError('nonempty actual care domain required')
    return dict(global_integer_energy_lower_bound=0,zero_output_words_by_live_pattern=zeroes,
        unique_output_code_on_actual_care_proved=True,all_live_inputs_checked=len(zeroes),
        integer_affine_root_sum_certificate=dict(coefficientwise_sum_verified=True,terms=len(gates),
            all_affine_inputs_freshly_replayed_Boolean_on_actual_care=True,
            global_nonnegativity_proved_by_integer_adjacent_root_identity=True),
        joint_output_cube_enumeration_NOT_required=True)


def audit_integer_count_care(q,inputs,outputs,forms,sparse):
    """Verify parallel affine0..3 quotient-bit cells without new hidden ports.

    Each affine input is integral on the whole native cube; its adjacent-root
    penalty is therefore globally nonnegative. On EVERY actual parent zero,
    the checked0..3range gives exactly one output y=floor(S/2).
    """
    from compiler.affine_root_qubo import adjacent_root_penalty
    width=inputs+outputs
    if(type(inputs)is not int or not 1<=inputs<=64 or type(outputs)is not int or not 1<=outputs<=32
            or len(forms)!=outputs or len(q)!=width*(width+1)//2+1 or any(type(v)is not int for v in q)):
        raise ValueError('complete bounded integer count-cell sum required')
    total=[0]*len(q)
    for j,(c,row)in enumerate(forms):
        if len(row)!=inputs or any(type(v)is not int for v in(c,*row)):raise ValueError('literal aligned integer count form required')
        full=[*row,*([0]*outputs)];full[inputs+j]=-2;term=adjacent_root_penalty(c,full)
        total=[a+b for a,b in zip(total,term)]
    if tuple(total)!=tuple(q):raise ValueError('integer count penalty sum differs coefficientwise')
    zeroes={}
    for word,parity in sparse:
        if(type(word)is not int or not 0<=word<1<<inputs or word in zeroes or type(parity)is not int or parity not in(0,1)):
            raise ValueError('distinct literal actual count-cell care required')
        bits=[word>>i&1 for i in range(inputs)];values=[c+sum(a*b for a,b in zip(row,bits))for c,row in forms]
        if any(not 0<=S<=3 for S in values):raise ValueError('affine count leaves0..3 on actual parent care')
        outs=[S//2 for S in values];code=sum(v<<i for i,v in enumerate(outs))
        if code.bit_count()%2!=parity or qubo_energy(q,(*bits,*outs)):raise ValueError('unique integer count code failed parity or energy')
        zeroes[word]=(code,)
    if not zeroes:raise ValueError('nonempty actual count-cell care required')
    return dict(global_integer_energy_lower_bound=0,zero_output_words_by_live_pattern=zeroes,
        unique_output_code_on_actual_care_proved=True,all_live_inputs_checked=len(zeroes),
        integer_count_sum_certificate=dict(coefficientwise_sum_verified=True,terms=outputs,
            all_affine_counts_freshly_replayed_integer_in_0_to_3=True,global_nonnegativity_by_integer_adjacent_root_identity=True),
        joint_output_cube_enumeration_NOT_required=True)


def audit_relation_cell_care(q,inputs,outputs,terms,sparse):
    """Freshly prove integer-safe relation-cell sums and their ENTIRE care.

    A certificate flag alone cannot authorize positivity. Recompile every
    six-cell (including sums) from its local coefficients and integer affine
    forms,and independently replay all native coefficients. Local64-point
    Boolean checks plus the integer-domain extension prove global positivity.
    Enumerate every output code on every actual old-parent care input.
    """
    from compiler.affine_root_qubo import affine_count_gate_penalty
    from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
    from scripts.solve_streamed_carry_codebook import CareOutputOracle
    if(type(inputs)is not int or not 1<=inputs<=33 or type(outputs)is not int or not 1<=outputs<=8
            or not terms or len(terms)>256 or len(q)!=(inputs+outputs)*(inputs+outputs+1)//2+1 or any(type(a)is not int for a in q)):
        raise ValueError('bounded exact integer relation-cell sum required')
    width=inputs+outputs;total=[0]*len(q);audits=[];all_input_forms=[]
    for term in terms:
        forms=tuple((c,tuple(row))for c,row in term['input_forms']);axes=tuple(term['output_axes'])
        if(any(len(row)!=inputs or any(type(a)is not int for a in(c,*row))for c,row in forms)
                or not axes or len(set(axes))!=len(axes)or any(type(a)is not int or not 0<=a<outputs for a in axes)):
            raise ValueError('actual old-input integer affine forms and counted output ports required')
        all_input_forms.extend(forms)
        if term['kind']=='integer_adjacent_root':
            if len(forms)!=3 or len(axes)!=1:raise ValueError('one-output majority root term required')
            compiled=affine_count_gate_penalty(forms,inputs+axes[0],width)
            c=sum(c for c,_ in forms);row=[sum(r[i]for _,r in forms)for i in range(inputs)]+[0]*outputs;row[inputs+axes[0]]=-2
            scalar=[c*a+a*(a-1)//2 for a in row]+[row[i]*row[j]for i,j in combinations(range(width),2)]+[c*(c-1)//2]
            if tuple(scalar)!=compiled:raise ValueError('root summand scalar coefficient identity failed')
            audit=dict(integer_adjacent_root_global_nonnegativity=True,scalar_identity_verified=True)
        elif term['kind']=='integer_safe_six_cell':
            if len(forms)+len(axes)!=6:raise ValueError('every six-cell port must be bound')
            local=tuple(term['local_coefficients'])
            bound=[(c,(*row,*([0]*outputs)))for c,row in forms]
            bound.extend((0,tuple(int(i==inputs+axis)for i in range(width)))for axis in axes)
            compiled,weights=extend_on_affine_forms(local,bound)
            audit=verify_integer_safe_substitution(local,bound,compiled,weights)
        else:raise ValueError('unknown nonnegative technology-cell term')
        total=[a+b for a,b in zip(total,compiled)];audits.append(audit)
    if tuple(total)!=tuple(q):raise ValueError('relation technology sum differs coefficientwise from submitted polynomial')
    table=dict(sparse);words=list(table)
    if(len(table)!=len(sparse)or not 1<=len(words)<=2048 or any(type(w)is not int or not 0<=w<1<<inputs or type(p)is not int or p not in(0,1)for w,p in sparse)):
        raise ValueError('bounded unique literal care/parity data required')
    B=np.asarray([[(word>>i)&1 for i in range(inputs)]for word in words],dtype=np.int64)
    for c,row in all_input_forms:
        values=c+B@np.asarray(row,dtype=np.int64)
        if np.any((values!=0)&(values!=1)):raise ValueError('technology input form is not Boolean on actual care')
    # These temporary label codes supply ONLY the target parity to the
    # energy oracle. They are not presumed zeros or enforced representatives.
    data=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=inputs,outputs=outputs,input_words=words,
        variants=[dict(output_codes=[table[w]for w in words])])
    oracle=CareOutputOracle(data,0);energy=oracle.energies(q,integer=True)
    if np.min(energy-oracle.rhs)<0:raise ValueError('relation sum has a negative or wrong-parity zero on actual care')
    zeroes={w:tuple(map(int,np.flatnonzero(energy[i]==0)))for i,w in enumerate(words)}
    if any(not codes for codes in zeroes.values()):raise ValueError('relation sum omits an actual parent care input')
    return dict(global_integer_energy_lower_bound=0,zero_output_words_by_live_pattern=zeroes,
        all_live_inputs_checked=len(words),all_care_output_assignments_integer_checked=int(energy.size),
        integer_safe_relation_sum_certificate=dict(global_nonnegative_term_proofs=audits,
            coefficientwise_sum_verified=True,old_input_forms_Boolean_on_all_actual_care=True),
        unique_output_code_on_actual_care_proved=all(len(codes)==1 for codes in zeroes.values()),
        parent_penalty_amplification_NOT_required=True)


def promoted_port_accounting(base,phase,outputs):
    """Exact disjoint-port cost of this lift, including activated old ports.

    The three free high digits contribute six ports at both widths. A new
    promoted input contributes two; each output contributes one. An affine
    top-bit phase on an old right-only coordinate creates another left port.
    This accounting identity is NOT an existence or bounded-coefficient claim.
    """
    n=base['width']
    if len(phase)!=n+2 or any(type(b) is not int or b not in (0,1) for b in phase) or type(outputs)is not int or not 1<=outputs<=32:
        raise ValueError('literal Boolean affine phase and one to32outputs required')
    left=tuple(base['left_weights']);right=tuple(base['right_weights']);m=base['modulus']
    if len(left)!=n or len(right)!=n or any(not 0<=v<m for v in (*left,*right)):
        raise ValueError('canonical parent residues required for exact port accounting')
    old=8+sum(bool(v) for v in left)+sum(bool(v) for v in right)
    activated=tuple(i for i,v in enumerate(left) if not v and phase[i+1])
    delta=2+outputs+len(activated)
    return dict(parent_disjoint_ports=old,new_promoted_input_ports=2,
        new_output_ports=outputs,activated_old_left_ports=activated,
        activated_old_left_port_count=len(activated),increment=delta,
        child_disjoint_ports=old+delta,six_per_exponent_step_budget_met=delta<=6,
        formula='V_child - V_parent = 2 + outputs + activated_old_left_ports',
        existence_or_uniform_coefficient_bound_NOT_claimed=True)


def exact_sparse_quadratic_minimum(q,width):
    """Integer full-cube minimum with bounded half-cubes, never full features."""
    if not 1<=width<=26 or any(type(v) is not int for v in q) or sum(map(abs,q))>=2**55:
        raise ValueError('finite exact bounded26-bit local minimum required')
    c,linear,pairs=_zero_auxiliary_terms(q,width);a=(width+1)//2;b=width-a
    lb,lf=features(np.arange(1<<a,dtype=np.uint64),a)
    rb,rf=features(np.arange(1<<b,dtype=np.uint64),b)
    lb=lb.astype(np.int64);rb=rb.astype(np.int64)
    cross=np.zeros((a,b),dtype=np.int64);lp={};rp={}
    for (i,j),v in pairs.items():
        if j<a:lp[i,j]=v
        elif i>=a:rp[i-a,j-a]=v
        else:cross[i,j-a]=v
    ql=np.asarray([*linear[:a],*(lp.get(ij,0) for ij in combinations(range(a),2)),c],dtype=np.int64)
    qr=np.asarray([*linear[a:],*(rp.get(ij,0) for ij in combinations(range(b),2)),0],dtype=np.int64)
    el=lf.astype(np.int64)@ql;er=rf.astype(np.int64)@qr;coupled=lb@cross
    best=None;word=None
    for start in range(0,1<<b,32):
        stop=min(start+32,1<<b);energy=el[:,None]+er[None,start:stop]+coupled@rb[start:stop].T
        index=int(np.argmin(energy));i,j=np.unravel_index(index,energy.shape);value=int(energy[i,j])
        if best is None or value<best:best=value;word=int(i)+((start+int(j))<<a)
    if qubo_energy(q,tuple(word>>i&1 for i in range(width)))!=best:raise ValueError('minimum witness failed exact polynomial replay')
    return dict(minimum=best,witness=word,assignments=1<<width,integer_arithmetic=True,
        maximum_energy_batch_entries=(1<<a)*min(32,1<<b),complete_feature_matrix_allocated=False)


def exact_parent_ratio(parent,cell,width):
    """Smallest positive integer lambda giving strict positivity off parent.

    Check every word with integer half-cube batches. A negative cell value
    usually occurs where the parent costs MUCH more than1; using just the
    global cell minimum throws that information away. This finite ratio
    proof does not assert any uniform coefficient bound.
    """
    if not 1<=width<=26 or any(type(v) is not int for v in (*parent,*cell)) or sum(map(abs,(*parent,*cell)))>=2**54:
        raise ValueError('bounded26-bit exact parent/cell ratio required')
    a=(width+1)//2;b=width-a
    lb,lf=features(np.arange(1<<a,dtype=np.uint64),a)
    rb,rf=features(np.arange(1<<b,dtype=np.uint64),b)
    lb=lb.astype(np.int64);rb=rb.astype(np.int64)
    def split(q):
        c,linear,pairs=_zero_auxiliary_terms(q,width);cross=np.zeros((a,b),dtype=np.int64);lp={};rp={}
        for (i,j),v in pairs.items():
            if j<a:lp[i,j]=v
            elif i>=a:rp[i-a,j-a]=v
            else:cross[i,j-a]=v
        ql=np.asarray([*linear[:a],*(lp.get(ij,0) for ij in combinations(range(a),2)),c],dtype=np.int64)
        qr=np.asarray([*linear[a:],*(rp.get(ij,0) for ij in combinations(range(b),2)),0],dtype=np.int64)
        return lf.astype(np.int64)@ql,rf.astype(np.int64)@qr,lb@cross
    pe,pr,px=split(parent);ce,cr,cx=split(cell);best=1;witness=None;parent_zero_rows=0
    for start in range(0,1<<b,32):
        stop=min(start+32,1<<b)
        P=pe[:,None]+pr[None,start:stop]+px@rb[start:stop].T
        C=ce[:,None]+cr[None,start:stop]+cx@rb[start:stop].T
        if np.any(P<0):raise ValueError('parent ratio cannot repair a negative parent polynomial')
        zero=P==0;parent_zero_rows+=int(np.count_nonzero(zero))
        if np.any(C[zero]<0):raise ValueError('local cell is negative on parent-zero domain')
        off=~zero
        if not np.any(off):continue
        # ceil((1-C)/P) = floor((P-C)/P), for integer P>0.
        ratio=np.full(P.shape,-2**60,dtype=np.int64)
        ratio[off]=(P[off]-C[off])//P[off]
        index=int(np.argmax(ratio));i,j=np.unravel_index(index,ratio.shape);value=int(ratio[i,j])
        if value>best:best=value;witness=int(i)+((start+int(j))<<a)
    if witness is not None:
        bits=tuple(witness>>i&1 for i in range(width));p=qubo_energy(parent,bits);c=qubo_energy(cell,bits)
        if p<=0 or best*p+c<1 or (best-1)*p+c>=1:raise ValueError('exact ratio extremal witness failed replay')
    return dict(smallest_positive_integer_parent_multiplier=best,extremal_word=witness,
        assignments_checked=1<<width,parent_zero_rows_checked=parent_zero_rows,
        off_parent_domain_integer_gap_at_least=1,integer_arithmetic=True,
        maximum_energy_batch_entries=(1<<a)*min(32,1<<b),complete_feature_matrix_allocated=False,
        uniform_coefficient_bound_NOT_claimed=True)


def counted_export(leaf,zeros,*,finite_direct_frontier=False):
    """Called only on the freshly constructed/proved conditional lift below."""
    ns=leaf['variables'];m=leaf['modulus']
    if type(finite_direct_frontier)is not bool:raise ValueError('literal finite-frontier request required')
    if finite_direct_frontier:
        if not(m==16384 and 30<=ns<=41 or m==32768 and 37<=ns<=48):
            raise ValueError('reviewed16384/32768 composition-proved frontier only')
    elif not 1<=ns<=30 or m not in (256,512,1024,2048,4096,8192):raise ValueError('finite constructed dyadic shared interface only')
    ln=tuple(i for i,w in enumerate(leaf['left_weights']) if w)
    rn=tuple(i for i,w in enumerate(leaf['right_weights']) if w)
    ls={i:j for j,i in enumerate(ln)};rs={i:len(ln)+j for j,i in enumerate(rn)}
    home=tuple(ls.get(i,rs.get(i)) for i in range(ns))
    if any(i is None for i in home):raise ValueError('hidden zero-weight source variable')
    nw=2+len(ln)+len(rn);nl=1+len(ln)
    if nw>((61 if m==32768 else 53)if finite_direct_frontier else 44):raise ValueError('finite counted-port guard exceeded')
    def port(p):return p+1 if p<len(ln) else p+2
    hp=tuple(port(p) for p in home)
    c,ll,pp=_zero_auxiliary_terms(leaf['coefficients'],ns);linear=[0]*nw;pairs={}
    for i,v in enumerate(ll):linear[hp[i]]+=v
    for (i,j),v in pp.items():pairs[tuple(sorted((hp[i],hp[j])))]=v
    copies=[]
    for i in sorted(set(ls)&set(rs)):
        a,b=port(ls[i]),port(rs[i]);copies.append((a,b));linear[a]+=1;linear[b]+=1
        key=tuple(sorted((a,b)));pairs[key]=pairs.get(key,0)-2
    pairs[0,nl]=-1
    q=tuple(_zero_auxiliary_vector(c+1,linear,pairs))
    aliases=[None]*nw
    for i,p in enumerate(hp):aliases[p]=(i,0,1)
    for a,b in copies:aliases[b]=aliases[a]
    for f,g in ((0,0),(0,1),(1,0),(1,1)):
        aliases[0]=(None,f,0);aliases[nl]=(None,g,0)
        if any(a is None for a in aliases):raise ValueError('uncounted physical port')
        expected=list(leaf['coefficients']);expected[-1]+=1-f*g
        if restrict_coefficients(q,tuple(aliases),ns)!=tuple(expected):
            raise ValueError('COPY/offset contraction changed constructed polynomial')
    left=(leaf['left_offset'],*(leaf['left_weights'][i] for i in ln))
    right=(leaf['right_offset'],*(leaf['right_weights'][i] for i in rn))
    if (_covered_residues(m,left)!=frozenset(range(m)) or _covered_residues(m,right)!=frozenset(range(m))):
        raise ValueError('full-residue interface omitted a residue')
    full=[];covered=set()
    for old in zeros:
        bits=[0]*nw;bits[0]=bits[nl]=1
        for i,p in enumerate(hp):bits[p]=old>>i&1
        for a,b in copies:bits[b]=bits[a]
        if qubo_energy(q,bits):raise ValueError('counted COPY lift lost a zero')
        x=sum(v*b for v,b in zip(left,bits[:nl]))%m
        y=sum(v*b for v,b in zip(right,bits[nl:]))%m
        if x*y%m!=1:raise ValueError('counted zero is not an inverse pair')
        covered.add((x,y));full.append(sum(b<<i for i,b in enumerate(bits)))
    if covered!={(a,pow(a,-1,m)) for a in range(1,m,2)}:raise ValueError('counted inverse coverage incomplete')
    return dict(status='sat',mode='product',modulus=m,target=1,left_basis=left,right_basis=right,
        left_offset=0,right_offset=0,auxiliary_bits=0,existing_variables=nw,coefficients=q,
        max_abs_coefficient=score(q)[0],nonzero_coefficients=score(q)[1],coefficient_l1=score(q)[2],
        verification=dict(status='verified',compositional_integer_proof=True,
            all_zero_words=sorted(set(full)),covered_semantics=len(covered),assignments_proved=1<<nw,
            COPY_and_four_offset_faces_coefficientwise_verified=True,
            full_residue_interfaces_DP_verified=True,complete_exponential_feature_matrix_allocated=False),
        copy_pairs=copies,source_shared_variables=ns,uniform_linear_compiler_proved=False)


def compile_record(record,*,exact_local_minimum=False,finite_direct_frontier=False,
        composed_parent=None,composed_parent_replay_output=None):
    if composed_parent is not None:
        if(not finite_direct_frontier or exact_local_minimum or composed_parent_replay_output is None
                or len(composed_parent)!=3):raise ValueError('explicit source proof chain and replay output required')
        from scripts.profile_composed_next_carry import run as prepare_composed
        reference,parent_carry,parent_proof=map(Path,composed_parent)
        bound=json.loads(parent_proof.read_text())
        if record['source']!=bound['shared_leaf']:raise ValueError('composed source differs from the actual parent proof')
        prepared=prepare_composed(reference,parent_carry,parent_proof,Path(composed_parent_replay_output))
        base=prepared['source_base']
    else:base=audited_active_core(record['source'])
    g=promoted_geometry(base)
    n=base['width'];m=base['modulus'];M=2*m;k=record['outputs'];axes=tuple(record['input_axes'])
    if type(finite_direct_frontier)is not bool:raise ValueError('literal finite-frontier request required')
    if finite_direct_frontier:
        expected=(16384,32,33)if composed_parent is not None else(8192,25,26)
        if((m,n,len(axes))!=expected or not 1<=k<=12 or axes!=tuple(range(n+1))
                or sum(bool(record.get(name))for name in('nonnegative_gate_sum','nonnegative_affine_root_sum','nonnegative_integer_count_sum','nonnegative_relation_cell_sum'))!=1
                or record.get('exact_parent_ratio_repair')or exact_local_minimum):
            raise ValueError('reviewed finite parent and one explicitly proved nonnegative cell sum required')
    elif m not in (128,256,512,1024,2048,4096) or not 1<=k<=6 or not 1<=len(axes)<=22 or len(set(axes))!=len(axes) or any(not 0<=i<=n for i in axes):
        raise ValueError('explicit bounded current-parent local binding required')
    if k>4 and not record.get('nonnegative_gate_sum') and not(finite_direct_frontier and(record.get('nonnegative_affine_root_sum')or record.get('nonnegative_integer_count_sum')or record.get('nonnegative_relation_cell_sum')))and not (exact_local_minimum and len(axes)+k<=26):
        raise ValueError('five/six-state extension requires a coefficientwise checked nonnegative gate factorization')
    if not record.get('integer_cell'):raise ValueError('no integer local construction supplied')
    q=tuple(record['integer_cell']['coefficients']);f=record.get('parity_table',record.get('numeric_parity_table'))
    sparse=record.get('parity_by_live_pattern')
    if sparse is not None:
        table=dict(sparse)
        actual_patterns={sum((w>>i&1)<<j for j,i in enumerate(axes)) for w in g['words']}
        if set(table)!=actual_patterns:raise ValueError('sparse care differs from actual parent zeros')
        cell=(audit_relation_cell_care(q,len(axes),k,record['nonnegative_relation_cell_sum'],sparse)
              if finite_direct_frontier and record.get('nonnegative_relation_cell_sum')else
              audit_integer_count_care(q,len(axes),k,record['nonnegative_integer_count_sum'],sparse)
              if finite_direct_frontier and record.get('nonnegative_integer_count_sum')else
              audit_affine_root_care(q,len(axes),k,record['nonnegative_affine_root_sum'],sparse)
              if finite_direct_frontier and record.get('nonnegative_affine_root_sum')else
              audit_direct_gate_care(q,len(axes),k,record['nonnegative_gate_sum'],sparse)
              if finite_direct_frontier else audit_sparse_conditional_cell(len(axes),k,q,sparse,
                  required_zero_patterns=record.get('required_zero_patterns')))
        column=sum(table[sum((w>>i&1)<<j for j,i in enumerate(axes))]<<r for r,w in enumerate(g['words']))
    else:
        if type(f) is not int or len(axes)>11:raise ValueError('bounded literal parity truth table required')
        patterns=pattern_columns(g['columns'],axes,len(g['words']))
        care=sum(int(bool(p))<<i for i,p in enumerate(patterns))
        if care!=record['live_pattern_mask']:raise ValueError('reported domain differs from actual parent zeros')
        cell=audit_cell(len(axes),k,q,f,care,conditional=True)
        column=0
        for p,rows in enumerate(patterns):
            if f>>p&1:column^=rows
    if cell is None:raise ValueError('entire integer conditional cell cube failed')
    rem,mask=g['span'].reduce(g['carry']^column)
    if rem:raise ValueError('local parity cannot correct the actual lifted arithmetic')
    phase=tuple(mask>>i&1 for i in range(n+2));width=n+1+k
    if 'affine_phase' in record:
        phase=tuple(record['affine_phase'])
        if len(phase)!=n+2 or any(type(v) is not int or v not in (0,1) for v in phase):
            raise ValueError('literal complete affine arithmetic phase required')
        proposed=0
        for b,c in zip(phase,((1<<len(g['words']))-1,*g['columns'])):
            if b:proposed^=c
        if proposed!=g['carry']^column:raise ValueError('reported affine arithmetic phase failed exact replay')
    lower=cell.get('global_integer_energy_lower_bound',cell.get('global_minimum_integer_energy'))
    if record.get('nonnegative_gate_sum') is not None:
        gate_audit=verify_direct_gate_sum(q,len(axes),k,record['nonnegative_gate_sum'])
        cell.update(previous_global_lower_bound=lower,global_integer_energy_lower_bound=0,
            direct_gate_sum_certificate=gate_audit,termwise_bound_NOT_exact_minimum=False)
        lower=0
    elif exact_local_minimum:
        local_audit=exact_sparse_quadratic_minimum(q,len(axes)+k)
        cell['previous_global_lower_bound']=lower;lower=local_audit['minimum']
        cell.update(global_integer_energy_lower_bound=lower,termwise_bound_NOT_exact_minimum=False,
            exact_local_minimum_audit=local_audit)
    lam=conditional_multiplier(lower)
    ppoly=restrict_coefficients(tuple(base['seed']),tuple((i,0,1) for i in range(n)),width)
    lpoly=restrict_coefficients(q,tuple((i,0,1) for i in (*axes,*range(n+1,width))),width)
    repair=None
    if record.get('exact_parent_ratio_repair'):
        if record['exact_parent_ratio_repair'] is not True:raise ValueError('literal exact parent ratio request required')
        repair=exact_parent_ratio(ppoly,lpoly,width)
        lam=repair['smallest_positive_integer_parent_multiplier']
    total=tuple(lam*a+b for a,b in zip(ppoly,lpoly))
    if sum(map(abs,total))>=2**55:raise ValueError('unsafe finite integer arithmetic envelope')
    if record.get('balance_top_phase'):
        from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase
        if record['balance_top_phase']is not True or 'right_lift_phase'in record:
            raise ValueError('explicit Boolean auto-balance request without a conflicting right phase required')
        right_phase=tuple(balance_promoted_top_phase(base,phase,k)['right_lift_phase'])
    else:right_phase=tuple(record.get('right_lift_phase',(0,)*(n+2)))
    if len(right_phase)!=n+2 or any(type(v) is not int or v not in (0,1) for v in right_phase):
        raise ValueError('literal complete right top-bit phase required')
    raw_right=(*base['right_weights'],g['unit'])
    if any(p and not w for p,w in zip(right_phase[1:],raw_right)):
        raise ValueError('right lift phase must not activate an uncounted decoder port')
    # Both raw operands are odd on the whole cube. Adding the SAME m*linear
    # bit expression to both preserves their product modulo2m. This can
    # restore the right signed-binary interface without changing Q or count.
    effective_phase=tuple(a^b for a,b in zip(phase,right_phase))
    left=tuple((a+m*d)%M for a,d in zip((*base['left_weights'],-g['unit']),effective_phase[1:]))+(m,)*k
    right=tuple((a+m*d)%M for a,d in zip(raw_right,right_phase[1:]))+(0,)*k
    lo=(base['left_offset']+m*effective_phase[0])%M;ro=(base['right_offset']+m*right_phase[0])%M
    if any(not a and not b for a,b in zip(left,right)):raise ValueError('hidden auxiliary in carry lift')
    zeros=[];allpairs=set();local_zeros=0
    for w in g['words']:
        pattern=sum((w>>i&1)<<j for j,i in enumerate(axes))
        codes=(cell['zero_output_words_by_live_pattern'][pattern] if sparse is not None else cell['all_zero_output_words'][pattern])
        for out in codes:
            word=w+(out<<(n+1));bits=tuple(word>>i&1 for i in range(width));local_zeros+=1
            if qubo_energy(total,bits):raise ValueError('conditional sum lost a complete local zero')
            x=(lo+sum(a*b for a,b in zip(left,bits)))%M;y=(ro+sum(a*b for a,b in zip(right,bits)))%M
            for high in range(8):
                a,b=(x-(M//8)*high)%M,(y+(M//8)*high)%M
                if a*b%M!=1:raise ValueError('conditional zero is a false high-orbit inverse')
                allpairs.add((a,b));zeros.append(word+(high<<width))
    if allpairs!={(a,pow(a,-1,M)) for a in range(1,M,2)}:raise ValueError('lift omits a unit inverse pair')
    high=(M//8,M//4,M//2)
    leaf=dict(modulus=M,target=1,variables=width+3,auxiliary_bits=0,left_offset=lo,right_offset=ro,
        left_weights=(*left,*((-v)%M for v in high)),right_weights=(*right,*high),
        coefficients=restrict_coefficients(total,tuple((i,0,1) for i in range(width)),width+3),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False)
    exported=counted_export(leaf,zeros,finite_direct_frontier=finite_direct_frontier)
    accounting=promoted_port_accounting(base,effective_phase,k)
    if accounting['child_disjoint_ports']!=exported['existing_variables']:
        raise ValueError('exact promoted port accounting differs from physical export')
    return dict(format='cryptoqubo.proved-conditional-promoted-carry.v1',source=record['source'],
        input_axes=axes,outputs=k,integer_cell=cell,parity_table=f,parity_by_live_pattern=sparse,phase=phase,
        right_lift_phase=right_phase,symmetric_top_shift_product_identity_verified_by_all_unit_pairs=True,
        parent_active_cube_audit=base['independent_active_cube_audit'],
        parent_penalty_multiplier=lam,off_parent_domain_integer_gap_at_least=(1 if repair is not None else lam+lower),
        exact_parent_ratio_repair=repair,
        exact_local_minimum_used=exact_local_minimum,
        complete_parent_zero_times_new_input_rows=len(g['words']),all_local_zero_codes_composed=local_zeros,
        all_high_orbit_unit_pairs=len(allpairs),shared_leaf=leaf,disjoint_leaf=exported,
        shared_metrics=metrics(leaf),public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        port_accounting=accounting,
        global_minimality_proved=False,full_child_cube_enumeration_NOT_claimed=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--finite-direct-frontier',action='store_true');a=p.parse_args()
    result=compile_record(json.loads(a.source.read_text()),finite_direct_frontier=a.finite_direct_frontier);atomic_json(a.output,result)
    print({k:result['disjoint_leaf'][k] for k in ('existing_variables','max_abs_coefficient','nonzero_coefficients','coefficient_l1')})

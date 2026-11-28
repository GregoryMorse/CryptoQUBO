"""Swap the promoted input with a Boolean root using an integer pivot.

The inherited parent is independent of the promoted input u. Replace u by
an integer-affine Boolean-on-zero root with u coefficient +/-1, transform
only integer adjacent-root cells, and add u(u-1)/2 in the new coordinates.
Every component remains globally nonnegative. The last term restores the
old Boolean domain, so the complete zero set is exactly transported.

Unlike arbitrary recharting, no non-Boolean argument is substituted into
the inherited parent. This probes COPY/port savings without a new QUBO
solver or an exponential parent scan. Positive candidates still require
independent composition/interface replay before catalog admission.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time,math
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.integer_gate_roots import compose_gate_roots
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.decompose_verified_root_cells import transfer_root
from scripts.verify_seeded_frontier_composition import polynomial
from scripts.verify_composed_frontier_chain import physical_layout
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import normalize_common_half
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def inverse_pivot(form,pivot):
    c,row=form;n=len(row)
    if abs(row[pivot])!=1:raise ValueError('unit integer pivot required')
    s=row[pivot];out=tuple(s if i==pivot else-s*a for i,a in enumerate(row))
    return -s*c,out


def physical_score(q,case):
    n=case['width'];ln=[i for i,a in enumerate(case['left_weights'])if a];rn=[i for i,a in enumerate(case['right_weights'])if a]
    size=2+len(ln)+len(rn);start=1+len(ln);lp={i:j+1 for j,i in enumerate(ln)};rp={i:start+1+j for j,i in enumerate(rn)}
    home={i:lp.get(i,rp.get(i))for i in range(n)}
    if None in home.values():raise ValueError('hidden native state')
    terms={}
    def add(mask,v):terms[mask]=terms.get(mask,0)+v
    for mask,v in polynomial(q,n).items():add(sum(1<<home[i]for i in range(n)if mask>>i&1),v)
    for i in set(lp)&set(rp):
        a,b=lp[i],rp[i];add(1<<a,1);add(1<<b,1);add((1<<a)|(1<<b),-2)
    add(0,1);add((1<<0)|(1<<start),-1)
    values=tuple(terms.values())
    return size,max(map(abs,values)),sum(bool(v)for v in values),sum(map(abs,values))


def protected_copy_bound(case,pivot,core):
    """Exact modulus obstruction for EVERY integer unit-pivot root here.

    Substitution changes side weight i by a multiple of its pivot weight.
    A nonzero residue modulo gcd(pivot_weight,M) cannot disappear, even
    after the common-half gauge when that gcd divides M/2. Free high axes
    are unchanged by this native-core-only rechart. Count all states; no
    hidden-variable/auxiliary retirement is included in this certificate.
    """
    m=case['modulus'];L=case['left_weights'];R=case['right_weights'];n=case['width']
    g=math.gcd(L[pivot],m);h=math.gcd(R[pivot],m)
    if m//2%g or m//2%h or any(a in(0,m//2)for a in(L[pivot],R[pivot])):
        return dict(status='divisibility_contract_not_applicable')
    normalized,_=normalize_common_half(case)
    if sum(map(bool,(*normalized['left_weights'],*normalized['right_weights'])))!=sum(map(bool,(*L,*R))):
        return dict(status='source_not_port_normalized')
    protected=[]
    for i,(a,b)in enumerate(zip(L,R)):
        if not a or not b:continue
        if i==pivot:protected.append(dict(axis=i,reason='unit_pivot_keeps_two_nonhalf_nonzero_weights'))
        elif i>=core:protected.append(dict(axis=i,reason='independent_free_high_axis_unchanged'))
        elif a%g and b%h:protected.append(dict(axis=i,reason='both_side_nonzero_gcd_residues',left_residue=a%g,right_residue=b%h))
    bound=n+2+len(protected);before=2+sum(map(bool,(*L,*R)))
    return dict(status='exact_no_port_saving_for_this_entire_native_unit_pivot_family'if bound==before else'exact_partial_protected_COPY_lower_bound',
        left_pivot_gcd=g,right_pivot_gcd=h,protected_COPY_rows=protected,variables_lower_bound=bound,source_variables=before,
        scope='Any integer-affine Boolean root on native core,unit promoted-input pivot,arbitrary integer coefficients,common-half gauge allowed,unchanged dimension,no hidden states')


def run(proof_path,carry_path,output):
    started=time.monotonic();proof=json.loads(proof_path.read_text());carry=json.loads(carry_path.read_text());shared=proof['shared_leaf'];core=shared['variables']-3
    gates=carry['cells'];inputs=len(gates[0]['forms'][0][1]);pivot=inputs-1;m=shared['modulus'];n=shared['variables']
    if m not in(16384,32768)or proof['carry_sha256']!=hashlib.sha256(carry_path.read_bytes()).hexdigest()or core!=inputs+len(gates):
        raise ValueError('bound reviewed composed carry/proof pair required')
    source=proof['source'];oldpoly=polynomial(source['coefficients'],source['variables'])
    if any(mask>>pivot for mask in oldpoly):raise ValueError('inherited parent must be independent of promoted input and later outputs')
    masks=[*(1<<i for i in range(n)),*((1<<i)|(1<<j)for i,j in combinations(range(n),2)),0]
    P=tuple(oldpoly.get(mask,0)for mask in masks);terms=[]
    for j,gate in enumerate(gates):
        c=sum(v[0]for v in gate['forms']);row=[0]*n
        for _,values in gate['forms']:
            for i,a in enumerate(values):row[i]+=a
        row[inputs+j]=-2;terms.append((c,tuple(row)))
    expected=list(P)
    for c,row in terms:expected=[a+b for a,b in zip(expected,adjacent_root_penalty(c,row))]
    if expected!=shared['coefficients']:raise ValueError('original polynomial does not equal unchanged parent plus integer-root cells')
    _,_,_,_,_,home=physical_layout(shared)
    selected=sorted({sum((word>>home[i]&1)<<i for i in range(core))for word in proof['disjoint_leaf']['verification']['all_zero_words']})
    forms=set()
    for j,gate in enumerate(gates):forms.update(compose_gate_roots(gate['kind'],gate['forms'],inputs+j,n))
    case=dict(modulus=m,width=n,left_offset=shared['left_offset'],right_offset=shared['right_offset'],
        left_weights=tuple(shared['left_weights']),right_weights=tuple(shared['right_weights']))
    baseline=physical_score(shared['coefficients'],case);candidates=[];seen=set();tested=0;hidden=0
    for form in sorted(forms):
        c,row=form
        if abs(row[pivot])!=1:continue
        values=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for w in selected]
        if any(v not in(0,1)for v in values):raise ValueError('proposed replacement root not Boolean on complete source zero care')
        new_words=tuple((w&~(1<<pivot))|(value<<pivot)for w,value in zip(selected,values))
        if len(set(new_words))!=len(selected):raise ValueError('unit pivot lost injectivity')
        inverse=inverse_pivot(form,pivot);d,A=inverse;changed=dict(case)
        for side in('left','right'):
            weights=case[side+'_weights'];factor=weights[pivot];changed[side+'_offset']=(case[side+'_offset']+factor*d)%m
            changed[side+'_weights']=tuple((factor*A[i]if i==pivot else weights[i]+factor*A[i])%m for i in range(n))
        if any(not a and not b for a,b in zip(changed['left_weights'],changed['right_weights'])):hidden+=1;continue
        changed,gauge=normalize_common_half(changed);key=(changed['left_offset'],changed['right_offset'],changed['left_weights'],changed['right_weights'])
        if key in seen:continue
        seen.add(key);tested+=1
        expressions=tuple(inverse if i==pivot else(0,tuple(int(i==j)for j in range(n)))for i in range(n))
        moved=[transfer_root(term,expressions)for term in terms];moved.append(inverse)
        q=list(P)
        for offset,coefficients in moved:q=[a+b for a,b in zip(q,adjacent_root_penalty(offset,coefficients))]
        quality=physical_score(q,changed)
        candidates.append(dict(quality=quality,root_form=form,inverse_promoted_input=inverse,normalized_case=changed,
            common_half_gauge=gauge,globally_nonnegative_integer_root_terms=moved,coefficients=q,selected_core_words=new_words))
    candidates.sort(key=lambda c:c['quality'])
    report=dict(format='cryptoqubo.promoted-input-integer-root-rechart.v1',status='finite_promoted_input_recharts_profiled',
        proof_sha256=hashlib.sha256(proof_path.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry_path.read_bytes()).hexdigest(),
        modulus=m,native_promoted_input=pivot,baseline_quality=baseline,local_root_forms=len(forms),distinct_recharts_tested=tested,
        hidden_state_candidates_skipped=hidden,better_count=sum(c['quality']<baseline for c in candidates),
        entire_integer_unit_pivot_port_bound=protected_copy_bound(case,pivot,core),
        best_candidates=candidates[:8],original_parent_untouched=True,promoted_Boolean_domain_penalty_added=True,
        fresh_independent_parent_and_interface_replay_STILL_REQUIRED=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        seconds=time.monotonic()-started)
    atomic_json(output,report);print({k:report[k]for k in('modulus','baseline_quality','distinct_recharts_tested','better_count','seconds')},flush=True)
    print([c['quality']for c in candidates[:8]],flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('proof','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.proof,a.carry,a.output)

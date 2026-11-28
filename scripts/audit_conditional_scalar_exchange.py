"""Independent polynomial, complete-zero-set, COPY and decoder exchange audit."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as fresh_parent
from scripts.verify_seeded_frontier_composition import polynomial,root_penalty_scalar,add
from scripts.polish_streaming_fixed_leaf import atomic_json


def evaluate(poly,word):
    return sum(v for mask,v in poly.items()if word&mask==mask)


def run(source,carry,candidate,reference,parent_carry,parent_proof,proof,output):
    started=time.monotonic();built=json.loads(proof.read_text());known=json.loads(carry.read_text());saved=json.loads(candidate.read_text())
    for key,path in(('source_problem_sha256',source),('carry_sha256',carry),('candidate_sha256',candidate),
                    ('reference_sha256',reference),('parent_carry_sha256',parent_carry),('parent_proof_sha256',parent_proof)):
        if built[key]!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('native audit source binding changed')
    base=fresh_parent(reference,parent_carry,parent_proof,output.with_suffix('.parent-preflight.json'))['source_base']
    n=base['width'];inputs=n+1;kept=built['retained_current_outputs'];k=len(kept)+1;width=inputs+k
    rows=[r for r in saved['queries']if r.get('coefficients')and('selected_phase_mask'not in built or r['phase_mask']==built['selected_phase_mask'])]
    if len(rows)!=1 or rows[0]['coefficients']!=built['conditional_coefficients']:raise ValueError('native conditional polynomial differs from exact source candidate')
    query=rows[0];q=query['coefficients'];pair=query['pair'];M=2*base['modulus'];H=base['modulus']//8
    if kept!=[j for j in range(len(known['cells']))if j not in pair]:raise ValueError('retained state axes changed')
    teacher=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        teacher.append([sum(c for c,_ in pieces),*(sum(row[i]for _,row in pieces)for i in range(inputs))])
    ground=[word|(u<<n)for word in base['selected']for u in(0,1)]
    A=np.asarray([[1,*(word>>i&1 for i in range(inputs))]for word in ground],dtype=np.int64)
    with np.load(source,allow_pickle=False)as f:
        if not np.array_equal(A,f['A'])or not np.array_equal(teacher,f['teacher_forms']):raise ValueError('conditional care is not the complete parent zero set')
    counts=A@np.asarray(teacher,dtype=np.int64).T
    if np.any((counts<0)|(counts>3)):raise ValueError('retained integer count graph not unique on actual care')
    old=counts//2;phase=[query['phase_mask']>>j&1 for j in range(inputs+1)]
    target=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phase%2)
    lower=sum(min(0,v)for v in q);lam=1-lower
    if built['global_conditional_Boolean_lower_bound']!=lower or built['parent_multiplier']!=lam or lam+lower!=1:raise ValueError('global domain repair proof changed')
    parent=polynomial(tuple(base['seed']),n)
    for j,index in enumerate(kept):
        c=teacher[index][0];row=[*teacher[index][1:],*([0]*k)];row[inputs+j]=-2
        for mask,v in root_penalty_scalar(c,row).items():add(parent,mask,v)
    expected={mask:lam*v for mask,v in parent.items()}
    conditional=polynomial(tuple(q),width)
    for mask,v in conditional.items():add(expected,mask,v)
    shared=built['shared_leaf'];leaf=built['disjoint_leaf'];ns=width+3
    if shared['modulus']!=M or shared['variables']!=ns or expected!=polynomial(shared['coefficients'],ns):raise ValueError('shared polynomial is not repaired parent plus exact conditional relation')
    ln=[i for i,v in enumerate(shared['left_weights'])if v];rn=[i for i,v in enumerate(shared['right_weights'])if v]
    lp={i:j+1 for j,i in enumerate(ln)};rs=1+len(ln);rp={i:rs+1+j for j,i in enumerate(rn)}
    home={i:lp.get(i,rp.get(i))for i in range(ns)};size=2+len(ln)+len(rn)
    if None in home.values()or size!=leaf['existing_variables']:raise ValueError('hidden or uncounted radix state')
    physical={}
    for mask,v in expected.items():
        mapped=sum(1<<home[i]for i in range(ns)if mask>>i&1);add(physical,mapped,v)
    copies=[]
    for i in sorted(set(lp)&set(rp)):
        a,b=lp[i],rp[i];copies.append([a,b]);add(physical,1<<a,1);add(physical,1<<b,1);add(physical,(1<<a)|(1<<b),-2)
    add(physical,0,1);add(physical,(1<<0)|(1<<rs),-1)
    if physical!=polynomial(leaf['coefficients'],size)or copies!=leaf['copy_pairs']:raise ValueError('independent COPY and offset polynomial differs')
    if(leaf['left_basis']!=[shared['left_offset'],*(shared['left_weights'][i]for i in ln)]
            or leaf['right_basis']!=[shared['right_offset'],*(shared['right_weights'][i]for i in rn)]):raise ValueError('physical and shared decoders differ')
    for basis in(leaf['left_basis'],leaf['right_basis']):
        values={0}
        for weight in basis:values|={(v+weight)%M for v in tuple(values)}
        if len(values)!=M:raise ValueError('radix interface omits residues')
    zeros=set();covered=set()
    for r,word in enumerate(ground):
        prefix=word|sum(int(b)<<(inputs+j)for j,b in enumerate(old[r,kept]))
        energies=[evaluate(conditional,prefix|(h<<(inputs+len(kept))))for h in(0,1)]
        h=int(target[r])
        if energies[h]!=0 or energies[1-h]<1:raise ValueError('conditional graph has missing or false zeros')
        core=prefix|(h<<(inputs+len(kept)))
        if evaluate(parent,core)!=0 or evaluate(expected,core)!=0:raise ValueError('complete parent graph or composed energy differs')
        for high in range(8):
            native=core|(high<<width);out=(1<<0)|(1<<rs)
            for i,p in home.items():out|=(native>>i&1)<<p
            for a,b in copies:out|=(out>>a&1)<<b
            if evaluate(physical,out):raise ValueError('composed native zero has nonzero physical energy')
            x=sum(v*(out>>j&1)for j,v in enumerate(leaf['left_basis']))%M
            y=sum(v*(out>>(rs+j)&1)for j,v in enumerate(leaf['right_basis']))%M
            if x*y%M!=1:raise ValueError('composed zero is a false inverse')
            zeros.add(out);covered.add((x,y))
    if(covered!={(a,pow(a,-1,M))for a in range(1,M,2)}
            or zeros!=set(leaf['verification']['all_zero_words'])):raise ValueError('complete inverse or zero coverage changed')
    report=dict(status='independent_conditional_native_exchange_verified',proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),
                modulus=M,variables=size,auxiliaries=0,maxQ=max(map(abs,leaf['coefficients'])),
                NNZ=len(physical),unit_inverse_pairs=len(covered),all_physical_zeroes=len(zeros),
                complete_parent_care_rows=len(ground),parent_multiplier=lam,
                exact_scalar_conditional_graph_and_global_coefficient_bound_replayed=True,
                independent_parent_plus_retained_root_and_COPY_polynomial_identity=True,
                full_cube_enumeration_NOT_claimed=True,public_catalog_mutated=False,
                uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','candidate','reference','parent-carry','parent-proof','proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.carry,a.candidate,a.reference,a.parent_carry,a.parent_proof,a.proof,a.output)

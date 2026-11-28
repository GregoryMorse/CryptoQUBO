"""Independent exact two-level composition replay for the32768frontier.

First reverify the16384parent with dictionary monomials. Then independently
expand all new integer-root penalties,all physical COPY/offset components,
and the complete inherited-parent-times-gates-times-high-orbit zero set.
No constructor,restrict_coefficients,or penalty generator is called.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_seeded_frontier_composition import run as replay_parent,polynomial,root_penalty_scalar,add
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.polish_streaming_fixed_leaf import atomic_json


def physical_layout(shared):
    n=shared['variables'];ln=[i for i,v in enumerate(shared['left_weights'])if v];rn=[i for i,v in enumerate(shared['right_weights'])if v]
    start=1+len(ln);lp={i:j+1 for j,i in enumerate(ln)};rp={i:start+1+j for j,i in enumerate(rn)}
    home={i:lp.get(i,rp.get(i))for i in range(n)}
    if None in home.values():raise ValueError('hidden zero-weight native variable')
    return ln,rn,start,lp,rp,home


def run(reference,parent_carry,parent_proof,carry,proof,output):
    started=time.monotonic()
    inherited=replay_parent(reference,parent_carry,parent_proof,output.with_suffix('.parent-replay.json'))
    parent=json.loads(parent_proof.read_text());cell=json.loads(carry.read_text());built=json.loads(proof.read_text())
    for key,path in(('reference_sha256',reference),('parent_carry_sha256',parent_carry),('parent_proof_sha256',parent_proof),('carry_sha256',carry)):
        if built[key]!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('wrong source proof chain hash')
    if cell['parent_proof_sha256']!=built['parent_proof_sha256']or built['source']!=parent['shared_leaf']or built['parent_penalty_multiplier']!=1:
        raise ValueError('changed parent source or unexpected amplification')
    old=parent['shared_leaf'];n=old['variables']-3;pp=polynomial(old['coefficients'],n+3)
    if n!=32 or old['modulus']!=16384 or any(mask>>n for mask in pp):raise ValueError('reviewed32state parent with three free energy coordinates required')
    _,_,_,_,_,oldhome=physical_layout(old)
    selected=sorted({sum((word>>oldhome[i]&1)<<i for i in range(n))for word in parent['disjoint_leaf']['verification']['all_zero_words']})
    masks=[*(1<<i for i in range(n)),*((1<<i)|(1<<j)for i,j in combinations(range(n),2)),0]
    base=dict(modulus=16384,width=n,left_offset=old['left_offset'],right_offset=old['right_offset'],
        left_weights=old['left_weights'][:n],right_weights=old['right_weights'][:n],seed=[pp.get(mask,0)for mask in masks],selected=selected)
    if composed_base_identity(base)!=composed_base_identity(cell['parent_base']):raise ValueError('submitted parent care/algebra differs from independently reconstructed proof')
    k=cell['outputs'];inputs=n+1;width=inputs+k;shared=built['shared_leaf'];leaf=built['disjoint_leaf'];m=shared['modulus']
    if(m!=32768 or not 1<=k<=12 or len(cell['cells'])!=k or shared['variables']!=width+3
            or shared['auxiliary_bits']or leaf['auxiliary_bits']or len(selected)!=1024):raise ValueError('finite32768root carry dimension mismatch')
    expected=dict(pp)
    for j,gate in enumerate(cell['cells']):
        row=[0]*(width+3);c=0
        if gate['kind']=='integer_count_0_to_3':forms=[gate['form']]
        elif gate['kind']in('and','majority')and len(gate['forms'])==(2 if gate['kind']=='and'else 3):forms=gate['forms']
        else:raise ValueError('actual AND2/Maj3 or integer0..3count graph required')
        for d,values in forms:
            if len(values)!=inputs or any(type(v)is not int for v in(d,*values)):raise ValueError('aligned exact integer affine input required')
            c+=d
            for i,a in enumerate(values):row[i]+=a
        row[inputs+j]=-2
        for mask,value in root_penalty_scalar(c,row).items():add(expected,mask,value)
    if expected!=polynomial(shared['coefficients'],width+3):raise ValueError('new shared polynomial is not the exact inherited parent plus root penalties')
    ln,rn,start,lp,rp,home=physical_layout(shared);size=2+len(ln)+len(rn);physical={}
    for mask,value in expected.items():add(physical,sum(1<<home[i]for i in range(width+3)if mask>>i&1),value)
    copies=[]
    for i in sorted(set(lp)&set(rp)):
        a,b=lp[i],rp[i];copies.append([a,b]);add(physical,1<<a,1);add(physical,1<<b,1);add(physical,(1<<a)|(1<<b),-2)
    add(physical,0,1);add(physical,(1<<0)|(1<<start),-1)
    if(size!=leaf['existing_variables']or copies!=leaf['copy_pairs']or physical!=polynomial(leaf['coefficients'],size)
            or leaf['left_basis']!=[shared['left_offset'],*(shared['left_weights'][i]for i in ln)]
            or leaf['right_basis']!=[shared['right_offset'],*(shared['right_weights'][i]for i in rn)]):
        raise ValueError('physical COPY/offset sum or decoder differs from independent reconstruction')
    for basis in(leaf['left_basis'],leaf['right_basis']):
        residues={0}
        for weight in basis:residues|={(v+weight)%m for v in tuple(residues)}
        if len(residues)!=m:raise ValueError('incomplete full residue interface')
    zeroes=set();semantics=set()
    for word in selected:
        for u in(0,1):
            input_word=word|(u<<n);bits=[input_word>>i&1 for i in range(inputs)];outs=[]
            for gate in cell['cells']:
                if gate['kind']=='integer_count_0_to_3':
                    c,row=gate['form'];S=c+sum(a*b for a,b in zip(row,bits))
                    if not 0<=S<=3:raise ValueError('integer count outside0..3 on actual parent-zero care')
                    outs.append(S//2)
                else:
                    values=[c+sum(a*b for a,b in zip(row,bits))for c,row in gate['forms']]
                    if any(v not in(0,1)for v in values):raise ValueError('affine input not Boolean on actual parent-zero care')
                    outs.append(int(all(values))if gate['kind']=='and'else int(sum(values)>=2))
            core=input_word|sum(v<<(inputs+i)for i,v in enumerate(outs))
            for high in range(8):
                native=core|(high<<width);out=(1<<0)|(1<<start)
                for i,p in home.items():out|=(native>>i&1)<<p
                for a,b in copies:out|=(out>>a&1)<<b
                if sum(v for mask,v in physical.items()if out&mask==mask):raise ValueError('independently reconstructed zero has nonzero energy')
                x=sum(a*(out>>j&1)for j,a in enumerate(leaf['left_basis']))%m
                y=sum(a*(out>>(start+j)&1)for j,a in enumerate(leaf['right_basis']))%m
                if x*y%m!=1:raise ValueError('new composed zero is not an inverse pair')
                zeroes.add(out);semantics.add((x,y))
    if(semantics!={(a,pow(a,-1,m))for a in range(1,m,2)}or zeroes!=set(leaf['verification']['all_zero_words'])):
        raise ValueError('complete inverse or raw zero-set coverage mismatch')
    values=leaf['coefficients'];couplers=[];degree=[0]*size;adj=[0]*size
    for i,j in combinations(range(size),2):
        value=physical.get((1<<i)|(1<<j),0)
        if value:couplers.append(value);degree[i]+=1;degree[j]+=1;adj[i]+=value;adj[j]+=value
    result=dict(format='cryptoqubo.independent-composed-frontier-chain.v1',status='verified_exact_integer_two_level_composition',
        reference_sha256=built['reference_sha256'],parent_proof_sha256=built['parent_proof_sha256'],carry_sha256=built['carry_sha256'],
        proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),modulus=m,variables=size,auxiliaries=0,
        maxQ=max(map(abs,values)),NNZ=sum(v!=0 for v in values),L1=sum(map(abs,values)),quadratic_terms=len(couplers),
        max_degree=max(degree),maxh=max(abs(2*physical.get(1<<i,0)+adj[i])for i in range(size))/4,maxJ=max(map(abs,couplers))/4,
        actual_raw_zeroes=len(zeroes),covered_unit_inverse_pairs=len(semantics),parent_penalty_multiplier=1,
        inherited_anchor_full_cube_assignments=inherited['inherited_parent_full_cube_assignments'],
        new_full_cube_positivity_and_complete_zero_set_proved_by_component_identity=True,
        all_parent_chain_and_new_roots_and_COPY_offset_components_replayed_with_integers=True,
        new_full_cube_enumeration_NOT_claimed=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','carry','proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.parent_carry,a.parent_proof,a.carry,a.proof,a.output)

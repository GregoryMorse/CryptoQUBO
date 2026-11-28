"""Independent integer polynomial/zero-set replay of the finite16384 leaf.

Uses dictionary monomials and a separate scalar expansion of t(t-1)/2,
not the constructor's restrict_coefficients or cell-penalty generators.
Inherits the bound/hash of the independently full-cube-verified8192 parent.
The new full cube is proved by a sum of nonnegative components,not scanned.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def polynomial(coefficients,width):
    if len(coefficients)!=width*(width+1)//2+1 or any(type(v)is not int for v in coefficients):
        raise ValueError('complete exact integer polynomial required')
    masks=[*(1<<i for i in range(width)),*((1<<i)|(1<<j)for i,j in combinations(range(width),2)),0]
    return {mask:v for mask,v in zip(masks,coefficients)if v}


def add(target,mask,value):
    target[mask]=target.get(mask,0)+value
    if not target[mask]:del target[mask]


def root_penalty_scalar(constant,row):
    result={}
    add(result,0,constant*(constant-1)//2)
    for i,a in enumerate(row):add(result,1<<i,constant*a+a*(a-1)//2)
    for i,j in combinations(range(len(row)),2):add(result,(1<<i)|(1<<j),row[i]*row[j])
    return result


def run(reference,carry,proof,output):
    started=time.monotonic();ref=json.loads(reference.read_text());cell=json.loads(carry.read_text());built=json.loads(proof.read_text())
    refhash=hashlib.sha256(reference.read_bytes()).hexdigest();carryhash=hashlib.sha256(carry.read_bytes()).hexdigest()
    if(ref['status']!='complete_integer_leaf_independently_verified'or built['reference_sha256']!=refhash
            or built['carry_sha256']!=carryhash or cell['reference_sha256']!=refhash
            or built['source']!=ref['shared_leaf']or built['parent_penalty_multiplier']!=1):
        raise ValueError('source-bound composed leaf with unamplified verified parent required')
    parent=ref['case'];n=parent['width'];k=cell['final_outputs'];inputs=n+1;width=inputs+k
    shared=built['shared_leaf'];leaf=built['disjoint_leaf'];m=shared['modulus']
    if(n!=25 or parent['modulus']!=8192 or m!=16384 or shared['variables']!=width+3
            or k!=len(cell['cells'])or shared['auxiliary_bits']or leaf['auxiliary_bits']):
        raise ValueError('reviewed finite root carry dimensions required')
    audit=built['parent_active_cube_audit']
    if(audit['status']!='verified'or audit['assignments']!=1<<n or not audit['integer_arithmetic']
            or set(audit['all_zero_words'])!=set(parent['selected'])or audit['minimum_energy']!=0
            or audit['minimum_invalid_energy']<1):raise ValueError('complete inherited parent integer cube proof required')
    expected=polynomial(ref['core_coefficients'],n)
    for j,gate in enumerate(cell['cells']):
        forms=gate['forms'];c=sum(f[0]for f in forms);row=[0]*(width+3)
        if gate['kind']not in('and','majority')or len(forms)!=(2 if gate['kind']=='and'else 3):
            raise ValueError('reviewed actual root gate required')
        for d,values in forms:
            if len(values)!=inputs or any(type(v)is not int for v in(d,*values)):raise ValueError('exact aligned affine forms required')
            for i,a in enumerate(values):row[i]+=a
        row[inputs+j]=-2
        for mask,value in root_penalty_scalar(c,row).items():add(expected,mask,value)
    if expected!=polynomial(shared['coefficients'],width+3):raise ValueError('parent plus integer-root penalties does not match emitted shared polynomial')
    ln=[i for i,v in enumerate(shared['left_weights'])if v];rn=[i for i,v in enumerate(shared['right_weights'])if v]
    size=2+len(ln)+len(rn);right_start=1+len(ln)
    lp={i:j+1 for j,i in enumerate(ln)};rp={i:right_start+1+j for j,i in enumerate(rn)}
    home={i:lp.get(i,rp.get(i))for i in range(width+3)}
    if None in home.values()or size!=leaf['existing_variables']:raise ValueError('uncounted or hidden state')
    physical={}
    for mask,value in expected.items():
        mapped=sum(1<<home[i]for i in range(width+3)if mask>>i&1)
        add(physical,mapped,value)
    copies=[]
    for i in sorted(set(lp)&set(rp)):
        a,b=lp[i],rp[i];copies.append([a,b]);add(physical,1<<a,1);add(physical,1<<b,1);add(physical,(1<<a)|(1<<b),-2)
    add(physical,0,1);add(physical,(1<<0)|(1<<right_start),-1)
    if(copies!=leaf['copy_pairs']or physical!=polynomial(leaf['coefficients'],size)):
        raise ValueError('emitted physical polynomial differs from independent COPY/offset sum')
    if(leaf['left_basis']!=[shared['left_offset'],*(shared['left_weights'][i]for i in ln)]
            or leaf['right_basis']!=[shared['right_offset'],*(shared['right_weights'][i]for i in rn)]):
        raise ValueError('actual physical decoder differs from shared interface')
    for basis in(leaf['left_basis'],leaf['right_basis']):
        residues={0}
        for weight in basis:residues|={(v+weight)%m for v in tuple(residues)}
        if len(residues)!=m:raise ValueError('radix fails full residue coverage')
    zeroes=set();semantics=set();core_count=0
    for old in parent['selected']:
        for u in(0,1):
            input_word=old|(u<<n);bits=[input_word>>i&1 for i in range(inputs)];outs=[]
            for gate in cell['cells']:
                values=[c+sum(a*b for a,b in zip(row,bits))for c,row in gate['forms']]
                if any(v not in(0,1)for v in values):raise ValueError('root not Boolean on actual parent-zero input')
                outs.append(int(all(values))if gate['kind']=='and'else int(sum(values)>=2))
            core=input_word|sum(v<<(inputs+i)for i,v in enumerate(outs));core_count+=1
            for high in range(8):
                word=core|(high<<width);out=(1<<0)|(1<<right_start)
                for i,p in home.items():out|=(word>>i&1)<<p
                for a,b in copies:out|=(out>>a&1)<<b
                if sum(v for mask,v in physical.items()if out&mask==mask):raise ValueError('constructed zero has nonzero energy')
                x=sum(a*(out>>j&1)for j,a in enumerate(leaf['left_basis']))%m
                y=sum(a*(out>>(right_start+j)&1)for j,a in enumerate(leaf['right_basis']))%m
                if x*y%m!=1:raise ValueError('composed zero has incorrect integer arithmetic')
                zeroes.add(out);semantics.add((x,y))
    if(semantics!={(a,pow(a,-1,m))for a in range(1,m,2)}
            or zeroes!=set(leaf['verification']['all_zero_words'])):
        raise ValueError('complete inverse pairs or actual raw zero set differs')
    values=leaf['coefficients'];adj=[0]*size;degree=[0]*size;couplers=[]
    for i,j in combinations(range(size),2):
        value=physical.get((1<<i)|(1<<j),0)
        if value:degree[i]+=1;degree[j]+=1;couplers.append(value);adj[i]+=value;adj[j]+=value
    result=dict(format='cryptoqubo.independent-seeded-frontier-replay.v1',status='verified_exact_integer_composition',
        reference_sha256=refhash,carry_sha256=carryhash,proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),
        modulus=m,variables=size,auxiliaries=0,maxQ=max(map(abs,values)),NNZ=sum(v!=0 for v in values),L1=sum(map(abs,values)),
        quadratic_terms=len(couplers),max_degree=max(degree),maxh=max(abs(2*physical.get(1<<i,0)+adj[i])for i in range(size))/4,
        maxJ=max(map(abs,couplers))/4,actual_raw_zeroes=len(zeroes),unit_inverse_pairs=len(semantics),
        inherited_parent_full_cube_assignments=1<<n,new_care_rows=core_count,parent_penalty_multiplier=1,
        all_new_full_cube_positivity_and_zero_set_proved_by_integer_component_identity=True,
        decoder_full_residue_coverage_DP=True,new_full_cube_enumeration_NOT_claimed=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','carry','proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.carry,a.proof,a.output)

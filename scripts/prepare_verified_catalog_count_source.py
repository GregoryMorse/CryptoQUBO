"""Bind count compression to the ACTUAL verified production source.

Alias metadata only proposes a quotient. Every quadratic coefficient is
independently compared by scalar evaluations, every source zero and every
inverse pair is replayed, and all free-high modes are retained. The new
count quotient is arithmetic preparation, NOT an energy construction.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import quotient_candidate,restrict_coefficients,metrics
from compiler.decoder_count_quotient import quotient,project_word
from compiler.decoder_parity_quotient import decode
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_universal_count_faces import run as probe


def scalar(coefficients,bits):
    n=len(bits)
    return coefficients[-1]+sum(a*b for a,b in zip(coefficients[:n],bits))+sum(
        a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(n),2),coefficients[n:-1]))


def run(catalog,output,expected,do_probe=False):
    began=time.monotonic();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    if sha(catalog)!=expected:raise ValueError('explicit immutable production snapshot required')
    source_path=output/'verified_source.json';count_path=output/'count8.json'
    if source_path.exists()or count_path.exists():raise ValueError('fresh source binding artifacts required')
    e=load_modular_cache(catalog)[32768,1,False]
    if e[0]+e[1]!=57 or e[7]:raise ValueError('reviewed 57-port zero-auxiliary production source required')
    proposal=quotient_candidate(32768,e);n=proposal['variables'];q=proposal['coefficients']
    if n!=44:raise ValueError('native source dimensions changed')
    support={i for i,a in enumerate(q[:n])if a}
    for(i,j),a in zip(combinations(range(n),2),q[n:-1]):
        if a:support.update((i,j))
    core=sorted(support);free=[i for i in range(n)if i not in support];order=core+free
    if len(core)!=41 or len(free)!=3:raise ValueError('actual energy support is not41core plus3free modes')
    inverse={old:new for new,old in enumerate(order)}
    aliases=[(None,b,s)if at is None else(inverse[at],b,s)for at,b,s in proposal['aliases']]
    new_q=restrict_coefficients(q,[(inverse[i],0,1)for i in range(n)],n)
    # Scalar values at0,singletons,pairs determine every Boolean quadratic.
    points=[(),*((i,)for i in range(n)),*combinations(range(n),2)]
    for axes in points:
        bits=[int(i in axes)for i in range(n)]
        old_bits=[b if at is None else b+s*bits[at]for at,b,s in aliases]
        if scalar(e[6],old_bits)!=scalar(new_q,bits):raise ValueError('literal source quotient identity failed')
    decoder=dict(modulus=32768,target=1,left_offset=proposal['left_offset'],right_offset=proposal['right_offset'],
        left_weights=[proposal['left_weights'][i]for i in order],right_weights=[proposal['right_weights'][i]for i in order])
    words=set()
    for left,right,_ in e[5]:
        old=int(left)|(int(right)<<e[0]);values={}
        for i,(at,b,s)in enumerate(aliases):
            bit=old>>i&1
            if at is None:
                if bit!=b:raise ValueError('source zero violates a proposed fixed alias')
            else:
                value=bit^b
                if at in values and values[at]!=value:raise ValueError('source zero violates a proposed COPY alias')
                values[at]=value
        words.add(sum(bit<<i for i,bit in values.items()))
    zeros=sorted({w&((1<<41)-1)for w in words})
    if len(zeros)!=2048 or words!={w|(h<<41)for w in zeros for h in range(8)}:
        raise ValueError('source complete unit fibers are not the actual3-free-mode product')
    tail=[i for i in range(41)if decoder['left_weights'][i]%32768==16384 and not decoder['right_weights'][i]%32768]
    if len(tail)!=8:raise ValueError('actual published source must expose eight equal top columns')
    reduced,mapping=quotient(decoder,41,[tail]);projected=sorted({project_word(w,mapping)for w in zeros})
    pairs=set()
    for w in zeros:
        for high in range(8):
            original=w|(high<<41);bits=[original>>i&1 for i in range(n)]
            if scalar(new_q,bits):raise ValueError('source zero energy failed independent scalar replay')
            a=decode(original,decoder);b=decode(project_word(w,mapping)|(high<<mapping['core_bits']),reduced)
            if a!=b or a[0]*a[1]%32768!=1:raise ValueError('literal count decoder/free mode equivalence failed')
            pairs.add(a)
    if pairs!={(a,pow(a,-1,32768))for a in range(1,32768,2)}:raise ValueError('full inverse-pair coverage lost')
    known=sorted({project_word(w^(1<<i),mapping)for w in zeros for i in range(41)}-set(projected))
    full_pool=len(known)
    if len(known)>8192:known=[known[int(i)]for i in np.linspace(0,len(known)-1,8192,dtype=np.int64)]
    provenance=dict(source_catalog_sha256=expected,source_modulus=32768,source_disjoint_variables=57,
        actual_native_variables=44,actual_core_variables=41,free_modes=3,
        all_quadratic_source_alias_identities_independently_verified=True,scalar_identity_points=len(points),
        all16384source_zero_energies_and_inverse_pairs_replayed=True,
        source_global_nonnegativity_inherited_by_exact_restriction_of_existing_verified_catalog=True,
        no_new_global_energy_for_count_quotient_claimed=True)
    atomic_json(source_path,dict(format='cryptoqubo.actual-production-native-count-source.v1',
        **provenance,decoder=decoder,coefficients=new_q,required_core_zero_words=zeros,
        tail_axes=tail,aliases=aliases,metrics=metrics(dict(proposal,coefficients=new_q)),
        seconds=time.monotonic()-began,public_catalog_mutated=False))
    atomic_json(count_path,dict(format='cryptoqubo.actual-production-arithmetic-count-preparation.v1',
        **provenance,mapping=mapping,decoder=reduced,complete_good_zero_words=projected,
        known_words=known,complete_R1_projected_pool=full_pool,count_energy_NOT_constructed=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False))
    if do_probe:probe(count_path,output/'universal.json',70)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--expected-catalog-sha256',required=True);p.add_argument('--probe',action='store_true')
    a=p.parse_args();run(a.catalog,a.output,a.expected_catalog_sha256,a.probe)

"""Jointly recode a retained terminal bit and the other seven-state count.

The16labels s=b+2*c are categorical, not16physical output variables. The
universal LP allows arbitrary deterministic codes f(s), not only separate
codes for b and c. Arithmetic and all source inverse pairs are replayed.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.decoder_parity_quotient import decode
from scripts.probe_universal_count_faces import run as probe
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_native_parity_quotient import potential_port_accounting


def signature_word(word,base_axes,retained,counted):
    prefix=sum((word>>i&1)<<j for j,i in enumerate(base_axes))
    label=(word>>retained&1)+2*sum(word>>i&1 for i in counted)
    return prefix|(label<<len(base_axes))


def run(source,catalog,expected_source,output,retained,seconds=90):
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw)
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    if(output/'joint_signature.json').exists()or(output/'universal.json').exists():
        raise ValueError('fresh joint signature outputs required')
    if(hashlib.sha256(raw).hexdigest()!=expected_source or d['source_catalog_sha256']!=sha(catalog)
       or d['actual_core_variables']!=41 or len(d['tail_axes'])!=8 or retained not in d['tail_axes']):
        raise ValueError('actual verified production source and one terminal state required')
    old=d['decoder'];m=old['modulus'];counted=[i for i in d['tail_axes']if i!=retained]
    base_axes=[i for i in range(41)if i not in d['tail_axes']]
    if len(base_axes)!=33:raise ValueError('literal fixed33-bit source prefix required')
    if any((old['left_weights'][i]%m,old['right_weights'][i]%m)!=(m//2,0)for i in d['tail_axes']):
        raise ValueError('eight equal joint order-two columns required')
    decoder=dict(old)
    for side in('left','right'):
        weights=old[side+'_weights'];joint=m//2 if side=='left' else 0
        decoder[side+'_weights']=[weights[i]for i in base_axes]+[joint,joint,0,0]+list(weights[41:])
    project=lambda word:signature_word(word,base_axes,retained,counted)
    zeros=sorted({project(w)for w in d['required_core_zero_words']});pairs=set()
    if len(zeros)!=2048:raise ValueError('joint signature lost selected witness rows')
    for word in d['required_core_zero_words']:
        for high in range(8):
            a=decode(word|(high<<41),old);b=decode(project(word)|(high<<37),decoder)
            if a!=b or a[0]*a[1]%m!=1:raise ValueError('joint signature/free decoder identity failed')
            pairs.add(b)
    if pairs!={(a,pow(a,-1,m))for a in range(1,m,2)}:raise ValueError('unit coverage lost')
    known=sorted({project(w^(1<<i))for w in d['required_core_zero_words']for i in range(41)}-set(zeros))
    if len(known)>8192:known=[known[i*(len(known)-1)//8191]for i in range(8192)]
    descriptor=dict(kind='one_retained_terminal_plus_count',prefix_bits=33,maximum_label=15,
        retained_native_axes=[retained],counted_native_axes=counted,label_formula='b+2*popcount(other7)',
        code_may_depend_jointly_on_bit_and_count=True)
    path=output/'joint_signature.json'
    atomic_json(path,dict(format='cryptoqubo.verified-joint-context-signature.v1',
        source_verified_native_sha256=expected_source,source_catalog_sha256=sha(catalog),
        finite_signature=descriptor,mapping=dict(core_bits=37,free_high_bits=3,base_axes=base_axes),
        retained_context_axes=[retained],decoder=decoder,complete_good_zero_words=zeros,known_words=known,
        all16384_inverse_pairs_and_free_modes_replayed=True,
        **potential_port_accounting(decoder,37),
        arithmetic_preparation_only_NOT_a_QUBO=True,public_catalog_mutated=False,
        preparation_seconds=time.monotonic()-began))
    probe(path,output/'universal.json',seconds)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--source-sha256',required=True);p.add_argument('--retained',type=int,required=True)
    p.add_argument('--seconds',type=float,default=90);a=p.parse_args()
    run(a.source,a.catalog,a.source_sha256,a.output,a.retained,a.seconds)

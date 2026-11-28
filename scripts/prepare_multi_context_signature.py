"""Joint signature of two/three retained hard states and all other-tail count.

Only an arithmetic projection and necessary LP are constructed. Categorical
labels are not claimed to be a compact code, an energy, or a catalog entry.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_face_quotient import validate_terminal_count_signature
from compiler.decoder_parity_quotient import decode
from scripts.probe_joint_faces_incremental import run as probe
from scripts.probe_native_parity_quotient import potential_port_accounting
from scripts.polish_streaming_fixed_leaf import atomic_json


def descriptor(retained):
    retained=list(retained);counted=[i for i in range(30,38)if i not in retained]
    t=len(retained);maximum=(1<<t)*(len(counted)+1)-1
    result=dict(kind='retained_terminals_plus_count',prefix_bits=33,maximum_label=maximum,
        retained_native_axes=retained,counted_native_axes=counted,
        label_formula='little_endian_retained_bits + 2**retained_width * popcount(other_tail_states)',
        code_may_depend_jointly_on_all_retained_bits_and_count=True)
    validate_terminal_count_signature(result,33,maximum)
    if t not in(2,3):raise ValueError('this preparation reviews two/three contexts only')
    return result


def project(word,base_axes,signature):
    retained=signature['retained_native_axes'];counted=signature['counted_native_axes']
    context=sum((word>>i&1)<<j for j,i in enumerate(retained))
    label=context+(1<<len(retained))*sum(word>>i&1 for i in counted)
    return sum((word>>i&1)<<j for j,i in enumerate(base_axes))|(label<<len(base_axes))


def run(source,catalog,expected,output,retained,seconds):
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw)
    signature=descriptor(retained);maximum=signature['maximum_label'];t=len(retained)
    n=33+maximum.bit_length();base=[i for i in range(41)if i not in d['tail_axes']]
    if(output/'signature.json').exists()or(output/'universal.json').exists():raise ValueError('fresh output required')
    if(hashlib.sha256(raw).hexdigest()!=expected or d['source_catalog_sha256']!=hashlib.sha256(catalog.read_bytes()).hexdigest()
       or d['actual_core_variables']!=41 or d['tail_axes']!=list(range(30,38))or len(base)!=33):
        raise ValueError('actual source-bound41core teacher required')
    old=d['decoder'];m=old['modulus'];decoder=dict(old)
    if any((old['left_weights'][i]%m,old['right_weights'][i]%m)!=(m//2,0)for i in d['tail_axes']):
        raise ValueError('equal joint order-two terminal columns required')
    for side in('left','right'):
        weights=old[side+'_weights'];joint=m//2 if side=='left'else 0
        decoder[side+'_weights']=[weights[i]for i in base]+[joint]*(t+1)+[0]*(n-33-t-1)+list(weights[41:])
    zeros=sorted({project(w,base,signature)for w in d['required_core_zero_words']});pairs=set()
    if len(zeros)!=2048:raise ValueError('selected witness rows merged')
    for word in d['required_core_zero_words']:
        for free in range(8):
            a=decode(word|(free<<41),old);b=decode(project(word,base,signature)|(free<<n),decoder)
            if a!=b or b[0]*b[1]%m!=1:raise ValueError('source arithmetic projection/free-mode identity failed')
            pairs.add(b)
    if pairs!={(a,pow(a,-1,m))for a in range(1,m,2)}:raise ValueError('inverse coverage incomplete')
    known=sorted({project(w^(1<<i),base,signature)for w in d['required_core_zero_words']for i in range(41)}-set(zeros))
    if len(known)>8192:known=[known[i*(len(known)-1)//8191]for i in range(8192)]
    path=output/'signature.json'
    atomic_json(path,dict(format='cryptoqubo.verified-multi-context-signature.v1',
        source_verified_native_sha256=expected,source_catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        finite_signature=signature,mapping=dict(core_bits=n,free_high_bits=3,base_axes=base),
        decoder=decoder,complete_good_zero_words=zeros,known_words=known,
        all16384_inverse_pairs_and_free_modes_replayed=True,
        **potential_port_accounting(decoder,n),
        arithmetic_preparation_only_NOT_a_QUBO=True,public_catalog_mutated=False,
        preparation_seconds=time.monotonic()-began))
    probe(path,output/'universal.json',seconds)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--source-sha256',required=True);p.add_argument('--retained',required=True)
    p.add_argument('--seconds',type=float,default=90);a=p.parse_args()
    run(a.source,a.catalog,a.source_sha256,a.output,tuple(map(int,a.retained.split(','))),a.seconds)

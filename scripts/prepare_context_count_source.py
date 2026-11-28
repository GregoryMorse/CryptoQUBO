"""Retain selected terminal states while counting the remaining equal columns.

Only a hash-bound native source from the independently verified production
catalog is accepted. Every selected original energy, affine decoder, free
mode and inverse pair is replayed. This prepares arithmetic charts, NOT
smaller QUBO constructions. Universal-face feasibility is tested first.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.decoder_count_quotient import quotient,project_word
from compiler.decoder_parity_quotient import decode
from scripts.prepare_verified_catalog_count_source import scalar
from scripts.probe_native_parity_quotient import potential_port_accounting
from scripts.probe_universal_count_faces import run as probe
from scripts.polish_streaming_fixed_leaf import atomic_json


def retired_group(tail,retained):
    tail=tuple(tail);retained=tuple(retained)
    if(len(set(tail))!=len(tail)or len(set(retained))!=len(retained)
       or any(type(i)is not int for i in(*tail,*retained))
       or not set(retained)<=set(tail)or not 1<=len(retained)<=3):
        raise ValueError('one through three distinct actual terminal context states required')
    group=tuple(i for i in tail if i not in retained)
    if len(group)<2:raise ValueError('at least two count-replaced coordinates required')
    return group


def run(source,catalog,source_sha256,output,retained,seconds=70):
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw)
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    path=output/'context_count.json'
    if path.exists()or(output/'universal.json').exists():raise ValueError('fresh context artifacts required')
    if(hashlib.sha256(raw).hexdigest()!=source_sha256 or d['source_catalog_sha256']!=sha(catalog)
       or d['actual_core_variables']!=41 or d['actual_native_variables']!=44
       or d['source_disjoint_variables']!=57):raise ValueError('actual verified production source binding required')
    core=41;decoder=d['decoder'];zeros=d['required_core_zero_words'];tail=d['tail_axes']
    group=retired_group(tail,retained);reduced,mapping=quotient(decoder,core,[group])
    projected=sorted({project_word(w,mapping)for w in zeros})
    if len(projected)!=len(zeros):raise ValueError('context count lost distinct selected witnesses')
    pairs=set()
    for w in zeros:
        for high in range(8):
            old_word=w|(high<<core);new_word=project_word(w,mapping)|(high<<mapping['core_bits'])
            if scalar(d['coefficients'],[old_word>>i&1 for i in range(44)]):
                raise ValueError('original zero failed literal energy replay')
            old_pair=decode(old_word,decoder);new_pair=decode(new_word,reduced)
            if old_pair!=new_pair or new_pair[0]*new_pair[1]%32768!=1:
                raise ValueError('context/free-mode decoder equivalence failed')
            pairs.add(new_pair)
    if pairs!={(a,pow(a,-1,32768))for a in range(1,32768,2)}:
        raise ValueError('full odd-unit inverse coverage lost')
    known=sorted({project_word(w^(1<<i),mapping)for w in zeros for i in range(core)}-set(projected))
    pool=len(known)
    if pool>8192:known=[known[int(i)]for i in np.linspace(0,pool-1,8192,dtype=np.int64)]
    report=dict(format='cryptoqubo.verified-context-count-preparation.v1',
        source_verified_native_sha256=source_sha256,source_catalog_sha256=sha(catalog),
        retained_context_axes=sorted(retained),replaced_native_axes=group,
        mapping=mapping,decoder=reduced,complete_good_zero_words=projected,known_words=known,
        complete_projected_R1_pool=pool,all16384_inverse_pairs_and_original_energies_replayed=True,
        **potential_port_accounting(reduced,mapping['core_bits']),
        count_energy_NOT_constructed=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        preparation_seconds=time.monotonic()-began)
    atomic_json(path,report)
    probe(path,output/'universal.json',seconds)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--source-sha256',required=True);p.add_argument('--retained',type=int,nargs='+',required=True)
    p.add_argument('--seconds',type=float,default=70);a=p.parse_args()
    run(a.source,a.catalog,a.source_sha256,a.output,a.retained,a.seconds)

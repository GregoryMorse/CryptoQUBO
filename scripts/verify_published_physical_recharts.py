"""Read-only independent API and generated-summary check of both new points."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,residues,metrics
from sat_qubo.modular_cache import _zero_auxiliary_terms
from compiler.zero_chart_dyadic_lift import energy
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():raise ValueError('fresh immutable published-rechart replay required')
    receipt=json.loads((ROOT/'research_results/compact_campaign_20261001/round1980/promotion.json').read_bytes())
    if (sha(SHARED_CATALOG)!=receipt['new_shared_sha256']or
            sha(SHARED_CATALOG.with_suffix('.txt'))!=receipt['new_shared_TXT_sha256']or
            receipt['protected_catalog_hashes']!={name:sha(SHARED_CATALOG.with_name(name))for name in receipt['protected_catalog_hashes']}):
        raise ValueError('published or protected catalog differs from promotion')
    profiles=[]
    for expected in receipt['points']:
        started=time.monotonic();modulus=expected['modulus'];cap=expected['metrics']['maxQ']
        leaf=compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
        scaled=compile_shared_inverse_leaf(modulus,target=3,coefficient_cap=cap)
        if (leaf['variables']!=expected['variables']or leaf['auxiliary_bits']or metrics(leaf)!=expected['metrics']
                or leaf['verification']['unit_pairs']!=expected['unit_pairs']or leaf['verification']['invalid_semantic_gap']!=1):
            raise ValueError('cold API profile changed')
        for word in leaf['verification']['all_zero_words']:
            bits=[word>>i&1 for i in range(leaf['variables'])]
            x,y=residues(leaf,bits);a,b=residues(scaled,bits)
            if x*y%modulus!=1 or a*b%modulus!=3:raise ValueError('canonical/scaled unit witness failed')
        elapsed=time.monotonic()-started
        # Same exact scalar semantics, nonzero samples included. This is a
        # microbenchmark, NOT a claim about whole compiler/search speedup.
        words=leaf['verification']['all_zero_words'];sample=words[::max(1,len(words)//512)][:512]
        sample=[*sample,*[w^1 for w in sample]];n=leaf['variables'];q=leaf['coefficients']
        def old(word):
            c,h,J=_zero_auxiliary_terms(q,n)
            return c+sum(v*(word>>i&1)for i,v in enumerate(h))+sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in J.items())
        start=time.monotonic();baseline=[old(w)for w in sample];old_seconds=time.monotonic()-start
        start=time.monotonic();cached=[energy(q,n,w)for w in sample];new_seconds=time.monotonic()-start
        if baseline!=cached or not any(cached):raise ValueError('sparse scalar replay benchmark changed energies')
        profiles.append(dict(modulus=modulus,variables=n,metrics=metrics(leaf),unit_pairs=len(words),
            target3_passed=True,cold_API_replay_seconds=elapsed,
            sparse_energy_microbenchmark=dict(samples=len(sample),old_seconds=old_seconds,new_seconds=new_seconds,
                speed_ratio=old_seconds/new_seconds,NOT_whole_compiler_speedup=True)))
    payload=json.loads(SHARED_CATALOG.read_bytes())
    if shared_summary(payload)!=SHARED_CATALOG.with_suffix('.txt').read_text(encoding='utf-8'):
        raise ValueError('generated TXT is stale')
    atomic_json(output,dict(status='published_physical_recharts_independently_replayed',points=profiles,
        JSON_sha256=sha(SHARED_CATALOG),TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        protected_hashes_unchanged=True,generated_TXT_exact_match=True,uniform_linear_compiler_proved=False))
    print('PUBLISHED_RECHART_API_VERIFIED',[(p['modulus'],p['cold_API_replay_seconds'])for p in profiles],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)

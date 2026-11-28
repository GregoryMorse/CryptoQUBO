"""Independent read-only API replay of the synchronized published44-port leaf."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,residues,metrics
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():raise ValueError('fresh immutable local API receipt required')
    receipt=json.loads((ROOT/'research_results/compact_campaign_20261001/round1970/promotion.json').read_bytes())
    protected=receipt['protected_catalog_hashes']
    if (sha(SHARED_CATALOG)!=receipt['new_shared_sha256']
            or sha(SHARED_CATALOG.with_suffix('.txt'))!=receipt['new_shared_TXT_sha256']
            or protected!={name:sha(SHARED_CATALOG.with_name(name))for name in protected}):
        raise ValueError('published or protected local catalog hashes differ from promotion')
    started=time.monotonic();leaf=compile_shared_inverse_leaf(32768,coefficient_cap=10)
    scaled=compile_shared_inverse_leaf(32768,target=3,coefficient_cap=10)
    if (leaf['variables']!=44 or leaf['auxiliary_bits']or metrics(leaf)!=receipt['metrics']
            or leaf['verification']['unit_pairs']!=16384 or leaf['verification']['invalid_semantic_gap']!=1):
        raise ValueError('local cold API profile differs from source-pinned promotion')
    for word in leaf['verification']['all_zero_words']:
        bits=[word>>i&1 for i in range(44)];x,y=residues(leaf,bits);a,b=residues(scaled,bits)
        if x*y%32768!=1 or a*b%32768!=3:raise ValueError('a local canonical/scaled unit pair failed')
    payload=json.loads(SHARED_CATALOG.read_bytes())
    if shared_summary(payload)!=SHARED_CATALOG.with_suffix('.txt').read_text(encoding='utf-8'):
        raise ValueError('generated human summary is stale')
    atomic_json(output,dict(status='independent_published44_API_replay_passed',variables=44,modulus=32768,
        metrics=metrics(leaf),unit_pairs_checked=16384,exact_invalid_gap=1,target3_checked=True,
        generated_TXT_exact_match=True,protected_hashes_unchanged=True,
        JSON_sha256=sha(SHARED_CATALOG),TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        cold_API_replay_seconds=time.monotonic()-started,uniform_linear_compiler_proved=False))
    print('LOCAL44_API_VERIFIED',metrics(leaf),time.monotonic()-started,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)

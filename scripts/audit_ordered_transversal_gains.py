"""Stage an ordered chain of independently verified catalog improvements.

Only research snapshots are written here. Each proof is against the exact
snapshot preceding it, permitting later local publication without discarding
an earlier gain or trusting a stale native working catalog.
"""
from pathlib import Path
import argparse
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_transversal_gain import replay
from scripts.generate_qubo_mod_cache import reject_inefficient_entries
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import load_modular_cache,save_modular_cache


def run(sources,cache,output):
    snapshot=cache;records=[]
    for source in sources:
        proof=replay(source,snapshot);key=tuple(proof['key']);p=key[0]
        path=output/f'prime{p}_proof.json';atomic_json(path,proof)
        entries=load_modular_cache(snapshot);entries[key]=tuple(proof['legacy_entry']);reject_inefficient_entries(entries)
        snapshot=output/f'catalog_after{p}.json';save_modular_cache(snapshot,entries)
        records.append(dict(modulus=p,source=source.as_posix(),proof=path.as_posix(),score=proof['after_score'],
            staged_snapshot=snapshot.as_posix()))
    report=dict(format='cryptoqubo.ordered-transversal-gain-audit.v1',records=records,
        public_catalog_mutated=False,all_cubes_and_semantic_pairs_independently_reverified=True)
    atomic_json(output/'ordered_proofs.json',report);print(records,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,action='append',required=True)
    p.add_argument('--cache',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.source,a.cache,a.output)

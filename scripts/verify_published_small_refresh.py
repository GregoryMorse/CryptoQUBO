"""Fresh published APIs and unchanged next-width geometry after prime polish."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP,validate_publication
from scripts.probe_streamed_paired_span import load_source
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,metrics,inverse_leaf_fingerprint,verify_shared_leaf


def run(output):
    started = time.monotonic()
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh independently admitted post-refresh epoch required')
    publication = json.loads((ROOT/'research_results/compact_campaign_20261001/round2364/publication.json').read_bytes())
    validate_publication(publication)
    rows = []
    for row in publication['records']:
        leaf = compile_shared_inverse_leaf(row['modulus'])
        a = verify_shared_leaf(leaf)
        b = gray_audit(leaf)
        if (a['all_zero_words'] != b['all_zero_words']
                or inverse_leaf_fingerprint(leaf) != row['candidate_fingerprint'] or metrics(leaf) != row['new_metrics']):
            raise ValueError('fresh published prime material differs from independent admission')
        rows.append(dict(modulus=leaf['modulus'],variables=leaf['variables'],metrics=metrics(leaf),
            fingerprint=inverse_leaf_fingerprint(leaf),native_assignments=a['complete_cube_assignments'],
            scalar_assignments=b['assignments'],unit_pairs=a['unit_pairs']))
    state,c,g,_,report = load_source()
    prior = json.loads((ROOT/'research_results/compact_campaign_20261001/round2356/directions.json').read_bytes())
    actual = dict(width=g['n'],q=g['q'],old=g['old'],wanted=g['wanted'],forms=[list(f) for f in g['forms']])
    if actual != prior['compact_quadratic_geometry'] or inverse_leaf_fingerprint(state['leaf']) != CURRENT_FP:
        raise ValueError('unrelated prime improvements changed the certified large-source geometry')
    protected = publication['eight_other_catalog_hashes_unchanged']
    if protected != {k:sha(SHARED_CATALOG.with_name(k)) for k in protected}:
        raise ValueError('unrelated catalog changed after publication')
    atomic_json(output,dict(status='published_prime_gains_AND_unchanged_large_source_verified',JSON_sha256=EXPECTED,
        TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),prime_records=rows,
        large_source_fingerprint=CURRENT_FP,large_variables=state['leaf']['variables'],large_metrics=metrics(state['leaf']),
        complete_next_width_care_rows=len(c['B']),next_width_quadratic_rank=g['quadratic_care_rank'],
        exact_next_width_minor_denominator=c['problem']['denominator'],
        entire_original_compact_geometry_equal=True,next_width_count_bank=report['preparation'],
        eight_other_catalog_hashes_unchanged=protected,seconds=time.monotonic()-started))
    print('PUBLISHED_REFRESH_REPLAYED',[(r['modulus'],r['metrics']['L1']) for r in rows],g['quadratic_care_rank'],flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())

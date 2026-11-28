"""Complete small real-affine wire census, then non-NAE two-port projections."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.rational_boolean_coordinates import enumerate_forms,project
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.refreshed_count_source import EXPECTED
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,quotient_candidate,verify_shared_leaf,inverse_leaf_fingerprint


def run(output):
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('fresh catalog epoch required')
    started=time.monotonic();cache=load_modular_cache();prior=ROOT/'research_results/compact_campaign_20261001/round2390/medium_primes.json'
    saved=json.loads(prior.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['legacy_source_sha256']!=sha(DEFAULT_MODULAR_CACHE):
        raise ValueError('source cache or known NAE baseline changed')
    existing={chart_key(canonical_medium_chart(p)) for r in saved['records'] for p in r['proposals'] if p['proposed_variables']<=17}
    report=dict(status='complete_small_Boolean_wire_proposals_running',source_catalog_sha256=EXPECTED,
        legacy_source_sha256=sha(DEFAULT_MODULAR_CACHE),known_NAE_proposals_sha256=sha(prior),records=[],proposals=[],
        new_unique_charts=0,already_known_NAE_charts=0,catalog_mutated=False,
        scope='ALLreal-affineBooleanwiresonFULLauditedsourcecareuptocomplementforn<=18; '
              'onewirecanreplaceTWOdecoderportswhenfieldcolumnsalign. UNITdenominatorsonly. '
              'ArithmeticproposalsNOTquadraticseparators;NOgeneraloptimalityorO(k)claim.')
    atomic_json(output,report);seen=set()
    for modulus in (43,47,53,59,61,67,71):
        parent=quotient_candidate(modulus,cache[modulus,1,False]);n=parent['variables']
        proof=verify_shared_leaf(parent,deadline=time.monotonic()+25);words=proof['all_zero_words']
        B=((np.asarray(words,dtype=np.uint64)[:,None] >> np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        began=time.monotonic()
        try:census=enumerate_forms(B)
        except ValueError as error:
            if 'full-rank exact minor' not in str(error):raise
            report['records'].append(dict(modulus=modulus,variables=n,status='source_has_real_affine_dependency_NEEDS_separate_elimination',error=str(error)))
            atomic_json(output,report);continue
        row=dict(modulus=modulus,variables=n,source_fingerprint=inverse_leaf_fingerprint(parent),
            source_zero_words=words,source_full_native_cube_replayed=True,census=census,
            raw_projection_proposals=0,new_charts=0,known_charts=0,nonunit_denominator_forms_skipped=0)
        report['records'].append(row)
        for form in census['forms']:
            from math import gcd
            if gcd(form['denominator'],modulus)!=1:row['nonunit_denominator_forms_skipped']+=1;continue
            for p in project(parent,words,form):
                row['raw_projection_proposals']+=1
                if p['proposed_variables']>17:continue
                chart=canonical_medium_chart(p);key=chart_key(chart)
                if key in seen:continue
                seen.add(key)
                if key in existing:row['known_charts']+=1;report['already_known_NAE_charts']+=1;continue
                p['canonical_chart_id']=key;report['proposals'].append(p);row['new_charts']+=1;report['new_unique_charts']+=1
        row['seconds']=time.monotonic()-began
        atomic_json(output,report)
        print('REAL_BOOLEAN_PROPOSALS',modulus,n,len(census['forms']),census['rational_noninteger_forms'],row['new_charts'],flush=True)
    report.update(status='complete_small_Boolean_wire_coordinate_proposals_NOT_QUBOs',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('coordinate census changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())

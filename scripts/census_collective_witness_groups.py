"""Measure forced/optional inverse witnesses before spending ANY search time."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.inverse_witness_groups import census
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable complete-witness census required')
    source=ROOT/'research_results/compact_campaign_20261001/round2450/collective.json'
    saved=json.loads(source.read_bytes());started=time.monotonic();deadline=started+100
    report=dict(status='complete_native_witness_census_running',source_catalog_sha256=EXPECTED,
        source_collective_sha256=sha(source),records=[],catalog_mutated=False,zero_section_constraints_used=False)
    portfolio=[dict(kind='catalog',modulus=59,chart=compile_shared_inverse_leaf(59))]
    portfolio.extend(dict(kind='collective',source_index=i,proposal=p)for i,p in enumerate(saved['proposals']))
    seen={}
    for item in portfolio:
        if time.monotonic()>deadline:break
        chart=item.get('chart')or canonical_medium_chart(item['proposal']);result=census(chart)
        row=dict(kind=item['kind'],modulus=chart['modulus'],variables=chart['variables'],
            source_index=item.get('source_index'),chart_id=chart_key(chart),census=result,
            duplicate_ANY_partition_of=seen.get(result['exact_partition_key']))
        if row['duplicate_ANY_partition_of']is None:seen[result['exact_partition_key']]=len(report['records'])
        if item['kind']=='catalog':row['source_fingerprint']=inverse_leaf_fingerprint(chart)
        report['records'].append(row)
        if len(report['records'])%64==0:atomic_json(output,report)
    report.update(status='complete_native_witness_census_finished',declared_charts=len(portfolio),
        charts_measured=len(report['records']),all_declared_charts_measured=len(report['records'])==len(portfolio),
        unique_ANY_partitions=len(seen),seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)
    print('ANY_WITNESS_CENSUS',len(report['records']),len(portfolio),len(seen),flush=True)
    for modulus in(1024,59):
        rows=[r for r in report['records']if r['modulus']==modulus]
        print('WITNESS_RANGE',modulus,len(rows),'forced',min(r['census']['singleton_unit_groups']for r in rows),
            max(r['census']['singleton_unit_groups']for r in rows),'valid',min(r['census']['valid_native_words']for r in rows),
            max(r['census']['valid_native_words']for r in rows),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())

"""Independent scalar full-native witness counts plus exact ANY conflicts."""
from pathlib import Path
import argparse
import hashlib
import json
import math
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_real_coordinate_conflicts import replay
from scripts.coordinate_refresh_source import validate_current_catalog
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def scalar_groups(chart):
    n,m=chart['variables'],chart['modulus']
    if not 1<=n<=17 or chart['target']!=1:raise ValueError('bounded exact native inverse audit required')
    word=0;a=chart['left_offset'];b=chart['right_offset'];groups={}
    for step in range(1<<n):
        if step:
            i=(step&-step).bit_length()-1;delta=1 if not(word>>i&1)else -1;word^=1<<i
            a=(a+delta*chart['left_weights'][i])%m;b=(b+delta*chart['right_weights'][i])%m
        if a*b%m==1:groups.setdefault(a,[]).append(word)
    if set(groups)!={a for a in range(m)if math.gcd(a,m)==1}:
        raise ValueError('independent scalar census lost a unit group')
    rows=[sorted(groups[a])for a in sorted(groups)]
    partition=sorted(map(tuple,rows))
    key=hashlib.sha256(json.dumps(dict(variables=n,groups=partition),separators=(',',':')).encode()).hexdigest()
    return dict(groups=rows,forced_zero_words=sorted(g[0]for g in rows if len(g)==1),
        exact_partition_key=key,assignments=1<<n,valid_words=sum(map(len,rows)))


def audit_exclusion(chart,result):
    complete=scalar_groups(chart);forced=complete['forced_zero_words'];proof=result['exact_farkas']
    if(result['status']!='ANY_decoder_excluded_by_mandatory_zero_conflict'
            or complete['exact_partition_key']!=result['group_census']['exact_partition_key']
            or result['care_words']!=forced or not set(proof['zero_rows'])<=set(forced)):
        raise ValueError('ANY exclusion does not bind every original native witness')
    identity=replay(dict(chart=chart,care_words=forced,exact_farkas=proof))
    return dict(status='independent_scalar_complete_NATIVE_ANY_exclusion_verified',
        assignments=complete['assignments'],valid_words=complete['valid_words'],
        forced_unit_groups=len(forced),exact_partition_key=complete['exact_partition_key'],
        arithmetic_Farkas_identity=identity,scope='ALLzerowitnesschoicesforTHISdecoderONLY')


def run(source,output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable independent ANY audit required')
    data=json.loads(source.read_bytes());proposals_path=ROOT/'research_results/compact_campaign_20261001/round2450/collective.json'
    proposals=json.loads(proposals_path.read_bytes())['proposals']
    if data['source_collective_sha256']!=sha(proposals_path):raise ValueError('decoder proposal archive changed')
    report=dict(status='independent_scalar_ANY_exclusions_replayed',source_sha256=sha(source),records=[])
    for row in data['mandatory_records']:
        result=row['result']
        if result['status']!='ANY_decoder_excluded_by_mandatory_zero_conflict':continue
        chart=canonical_medium_chart(proposals[row['source_index']])
        if chart_key(chart)!=row['chart_id']:raise ValueError('mandatory chart identity changed')
        report['records'].append(dict(chart_id=row['chart_id'],source_index=row['source_index'],audit=audit_exclusion(chart,result)))
    if len(report['records'])!=data['unique_decoders_ANY_excluded']:raise ValueError('ANY exclusion count disagrees')
    atomic_json(output,report);print('INDEPENDENT_NATIVE_ANY_EXCLUSIONS',len(report['records']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output.resolve())

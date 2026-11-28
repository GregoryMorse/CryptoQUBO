"""All one/two-context cut-bank screens on six compact2048 decoder charts.

No coefficient optimizer runs here. Exact matching-rule truth tables use
two independent implementations whenever <=16 independent choices remain.
Larger masters use SAT; an unchecked negative never excludes a context.
"""
from pathlib import Path
from itertools import combinations
from collections import Counter
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.context_cut_screen import screen
from compiler.local_pair_section_master import prepare
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh complete contextual cut screen required')
    base=ROOT/'research_results/compact_campaign_20261001';source=base/'round2506/cells.json'
    successful(source.parent,1356);saved=json.loads(source.read_bytes())
    audit_path=base/'round2508/audit.json';audit=json.loads(audit_path.read_bytes())
    if (saved['source_catalog_sha256']!=EXPECTED or saved['tested_decoder_classes']!=6
            or audit['source_catalog_sha256']!=EXPECTED or len(audit['local_cell_closures'])!=6
            or audit['sources'][source.relative_to(ROOT).as_posix()]!=sha(source)):
        raise ValueError('independently closed six-class native proof bank required')
    charts={r['chart_id']:r['chart']for r in json.loads((base/'round2496/groups.json').read_bytes())['records']}
    report=dict(status='all_local_context_cut_screen_running',source_catalog_sha256=EXPECTED,
        local_source_sha256=sha(source),independent_audit_sha256=sha(audit_path),parents=[],records=[],
        coefficient_optimizer_used=False,catalog_mutated=False,new_QUBO_leaf_claimed=False,
        scope='ALLone/twooutside-contextsetsforTHESEsix16-portcharts;pairedlaneonlywhenbothdecodershaveexactnegationtransport. '
              'Cut-consistentmodelsareNOTQUBOs. NegativesexcludeONLYtheparticularlocal-rulecontextfamily.')
    started=time.monotonic();deadline=started+260
    for row in saved['records']:
        chart_id=row['chart_id'];chart=charts[chart_id];proofs=[c['proof']for c in row['context_free']['learned_conflicts']]
        if row['context_free']['status']!='THIS_decoder_ALL_LOCAL_cell_rules_exactly_infeasible':
            raise ValueError('complete context-free local source required')
        for proof in proofs:scalar_conflict(dict(chart=chart,care_words=proof['zero_rows'],exact_farkas=proof))
        p=prepare(chart);outside=[i for i in range(chart['variables'])if i not in p['axes']]
        zero=screen(chart,[],proofs,model_cap=1)
        if zero['status']!='THIS_context_rule_family_excluded_by_exact_native_cuts':
            raise ValueError('new cut projection failed to reproduce context-free closure')
        positive=screen(chart,outside[:1],[],model_cap=1)
        if positive.get('surviving_rules_count_exact')!=positive['possible_local_rules']:
            raise ValueError('empty native bank should permit every declared matching rule')
        centered=all((2*chart[s+'_offset']+sum(chart[s+'_weights']))%chart['modulus']==0 for s in('left','right'))
        modes=[False,True]if centered else[False]
        parent=dict(chart_id=chart_id,chart=chart,ambiguity_axes=p['axes'],outside_axes=outside,
            native_cuts_independently_replayed=len(proofs),centered_negation_transport=centered,
            zero_context_control=zero,empty_bank_control=positive)
        report['parents'].append(parent)
        for paired in modes:
            for size in(1,2):
                for axes in combinations(outside,size):
                    if time.monotonic()>deadline:
                        report.update(status='context_cut_screen_budget_incomplete',seconds=time.monotonic()-started)
                        atomic_json(output,report);return
                    result=screen(chart,axes,proofs,paired=paired,seconds=.1,model_cap=4 if size==1 or paired else 1)
                    report['records'].append(dict(chart_id=chart_id,result=result))
            atomic_json(output,report)
        print('CONTEXT_CUT_SCREEN',chart_id[:12],centered,len([r for r in report['records']if r['chart_id']==chart_id]),flush=True)
    expected=sum((len(p['outside_axes'])+len(p['outside_axes'])*(len(p['outside_axes'])-1)//2)
                 *(2 if p['centered_negation_transport']else 1)for p in report['parents'])
    if expected!=len(report['records']):raise ValueError('all declared context families were not screened')
    counts=Counter((len(r['result']['context_axes']),r['result']['paired'],r['result']['status'])for r in report['records'])
    report.update(status='all_declared_one_two_context_cut_screens_complete',seconds=time.monotonic()-started,
        declared_context_families=expected,tested_context_families=len(report['records']),
        all_declared_context_families_tested=True,
        status_counts=[dict(context_bits=k[0],paired=k[1],status=k[2],count=v)for k,v in sorted(counts.items())],
        unique_selector_partitions=len({(r['chart_id'],r['result']['selector_partition_key'])for r in report['records']}))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())

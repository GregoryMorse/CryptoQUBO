"""Independent exact replay of every seven-anchor finite code-table result."""
from pathlib import Path
import argparse
import json
import sys
from collections import Counter
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_current_quarter_retirement import quarter_geometry,quarter_case,uniform_codes
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json
D=ROOT/'research_results/compact_campaign_20261001'


def run(output):
    first=json.loads((D/'round596/anchor16.json').read_text());source=first['source'];base=audited_active_core(source)
    anchors=quarter_geometry(base)[0];records=[];total=0
    if anchors!=(16,17,18,21,22,23,24):raise ValueError('frozen current8192 quarter geometry changed')
    grammar=[(digits,phase,code) for ones in range(3,0,-1) for digits in [(1,)*ones+(2,)*(3-ones)] for phase in range(4) for code in uniform_codes(digits,phase)]
    for anchor in anchors:
        data=json.loads((D/f'round596/anchor{anchor}.json').read_text())
        observed=[(tuple(r['digits']),r['phase'],tuple(r['code'])) for r in data['records']]
        if (data['source']!=source or data['protected_quarter_axes']!=[anchor] or observed!=grammar
                or data['status']!='complete_uniform_quarter_grammar' or data['cases_tested']!=72):
            raise ValueError('anchored finite census is incomplete or changed')
        kept_base=dict(base,protected_quarter_axes=(anchor,));counts=Counter()
        for row in data['records']:
            case=quarter_case(kept_base,tuple(row['digits']),row['phase'],tuple(row['code']))
            count=8+sum(bool(w) for w in case['left_weights'])+sum(bool(w) for w in case['right_weights'])
            if count!=39 or anchor not in case['kept_axes']:raise ValueError('anchor was not physically retained/counted')
            proof=row.get('exact_cube_obstruction')
            if proof is None:
                if row['field']['status']!='exact_field_obstruction':raise ValueError('census contains a merely numeric field rejection')
                proof=row['field']['proof'];kind='field_Farkas'
            else:kind='native_cube'
            replay_farkas(case,proof);counts[kind]+=1;total+=1
        records.append(dict(anchor=anchor,complete_tables=72,counts=dict(counts),actual_counted_variables=39))
    report=dict(format='cryptoqubo.anchored-retirement-independent-audit.v1',exact_certificates_replayed=total,anchors=records,
        all504uniform_tables_exactly_rejected=True,all_physical_anchors_and_offsets_counted=True,
        arbitrary_representatives_or_other_radices_NOT_excluded=True,uniform_linear_compiler_NOT_disproved=True,
        public_catalog_mutated=False)
    atomic_json(output,report);print(dict(exact_cuts=total,anchors=len(anchors)),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output)

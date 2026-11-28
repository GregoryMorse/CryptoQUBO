"""Read-only basis-sum diagnostics of the saved two-enrichment rank points."""
from pathlib import Path
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_pair_span_lifting import prepare,scout


def main():
    base=ROOT/'research_results/compact_campaign_20261001'
    g=json.loads((base/'round2356/directions.json').read_bytes())['compact_quadratic_geometry']
    prior=json.loads((base/'round2386/two_enrichment.json').read_bytes())
    for row in prior['deep_rank_cases']:
        for trial in row.get('rank_searches',[]):
            factors=trial['result'].get('wing_factors')
            if not factors:continue
            result=scout(prepare(g['q'],g['width'],g['wanted'],[f['difference'] for f in factors]))
            print(json.dumps(dict(enrichments=row['directions'],rank=trial['rank'],
                tested=result['tested_nonzero_sums'],feasible=result['feasible_sums'],
                sums=[c['sum_code'] for c in result['cases'] if c['linear_feasible']])))


if __name__=='__main__':main()

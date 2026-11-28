"""Read-only cheap geometry diagnostic; fresh full-care admission still required."""
from pathlib import Path
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.odd_count_characteristic import prepare
from compiler.characteristic_majority_bank import local_characteristic_majorities,finite_cover


def main():
    base=ROOT/'research_results/compact_campaign_20261001'
    saved=json.loads((base/'round2356/directions.json').read_bytes())
    g=saved['compact_quadratic_geometry']
    p=prepare(g['q'],g['width'],g['old'],g['wanted'],saved['difference_bank'])
    prior=json.loads((base/'round2372/quotient.json').read_bytes())
    code=prior['characteristic_census']['classes'][0]['code']
    records=local_characteristic_majorities(p,code)
    result=finite_cover(g['q'],g['width'],g['old'],g['wanted'],records)
    print(json.dumps(dict(local_majorities=len(records),axes=[r['axes'] for r in records],
        status=result['status'],rank=result['bank_syndrome_rank'],minimum=result.get('minimum'),selected=result['selected'])))


if __name__=='__main__':main()

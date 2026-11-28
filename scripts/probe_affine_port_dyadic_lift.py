"""Cheap exact next-bit synthesis using existing root-parity virtual ports."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.affine_port_dyadic_lift import recognize
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():
        raise ValueError('fresh affine-port experiment report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    rewritten=json.loads((base/'round1920/portfolio.json').read_bytes())['records'][0]['candidate']
    count=json.loads((base/'round1898/independent8192.json').read_bytes())['records'][0]['candidate']
    report=dict(status='affine_port_portfolio_in_progress',records=[],public_catalog_mutated=False)
    for name,parent in [('rewritten29',rewritten),('count30',count)]:
        parent['verification']=verify_shared_leaf_certificate(parent)
        result=recognize(parent,seconds=50)
        report['records'].append(dict(name=name,parent=parent,recognition=result))
        atomic_json(output,report)
        print('AFFINE_PORT_LIFT',name,{k:v for k,v in result.items() if k!='candidate'},flush=True)
        if result['candidate']:
            print('POSITIVE',result['candidate']['metrics'],flush=True)
    report['status']='finite_affine_port_portfolio_complete';atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)

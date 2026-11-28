"""Target <=4common-selector cells on the actual compressed8192 parent."""
from pathlib import Path
import argparse
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_promoted_star_carry import run


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=25)
    a=p.parse_args();data=json.loads(a.source.read_text())
    if data['format']!='cryptoqubo.ratio-repaired-six-star-projection.v1':raise ValueError('actual42port8192parent required')
    run(data['compiled']['shared_leaf'],a.output,seconds=a.seconds,maximum_gates=4)

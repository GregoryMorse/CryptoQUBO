"""Try the neighboring corrected teachers of the one care-feasible pair."""
from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(directory):
    source=directory/'round864/literal_gauges7.json';data=json.loads(source.read_text())
    prior=json.loads((directory/'round880_manifest.preparation.json').read_text())
    excluded=set(prior['exactly_replayed_skips']);prototype=data['variants'][889]
    cases=[i for i,v in enumerate(data['variants'])if v['base_case_index']==prototype['base_case_index']and i not in excluded]
    out=directory/'round884';jobs=[]
    for i in cases:
        jobs.append(dict(name=f'neighbor_cover{i}',threads=1,args=['scripts/synthesize_full_teacher_root_cover.py',
            '--source',source.as_posix(),'--case-index',str(i),'--output',(out/f'cover{i}.json').as_posix(),'--seconds','25']))
    atomic_json(directory/'round884_manifest.json',dict(output_directory=out.as_posix(),jobs=jobs))
    print(dict(cases=cases,count=len(cases),repeating_failed889_NOT_scheduled=True))


if __name__=='__main__':run(Path('research_results/compact_campaign_20261001'))

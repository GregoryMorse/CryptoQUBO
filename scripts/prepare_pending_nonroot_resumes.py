"""Resume only terminal unresolved cases with every saved semantic cut."""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(results,moments,checkpoint,orbits,output,seconds=90):
    directory=output.parent/output.stem.removesuffix('_manifest');jobs=[]
    summary=json.loads((results/'campaign_summary.json').read_text())
    if summary['status']!='complete':raise ValueError('do not restart a live or unobserved batch')
    for path in sorted(results.glob('orbit*.json')):
        saved=json.loads(path.read_text())
        if saved['status']!='fixed_cell_embedding_SAT_unresolved_NOT_infeasibility':continue
        index=saved['orbit_index'];jobs.append(dict(name=f'resume_only_unresolved_orbit{index}',threads=1,
            args=['scripts/embed_nonroot_relation_sat.py','--moments',moments.as_posix(),'--checkpoint',checkpoint.as_posix(),
                  '--orbits',orbits.as_posix(),'--orbit-index',str(index),'--resume',path.as_posix(),'--maximum-rows','512',
                  '--output',(directory/f'orbit{index}.json').as_posix(),'--seconds',str(seconds)]))
    atomic_json(output,dict(output_directory=directory.as_posix(),jobs=jobs));print('prepared',len(jobs),'same-problem semantic-cut resumes',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('results','moments','checkpoint','orbits','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=int,default=90);a=p.parse_args();run(a.results,a.moments,a.checkpoint,a.orbits,a.output,a.seconds)

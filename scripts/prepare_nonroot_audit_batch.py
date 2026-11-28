"""Prepare independent source/CNF/proof audits for a completed orbit batch."""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(results,moments,checkpoint,orbits,output):
    directory=output.parent/output.stem.removesuffix('_manifest');jobs=[]
    for path in sorted(results.glob('orbit*.json')):
        saved=json.loads(path.read_text())
        if not saved.get('moment_report_sha256'):raise ValueError('only terminal source-bound results can be audited')
        jobs.append(dict(name=f'independent_{path.stem}_CNF_and_RUP',threads=1,args=['scripts/audit_nonroot_embedding.py',
            '--moments',moments.as_posix(),'--checkpoint',checkpoint.as_posix(),'--orbits',orbits.as_posix(),
            '--result',path.as_posix(),'--output',(directory/(path.stem+'.audit.json')).as_posix()]))
    atomic_json(output,dict(output_directory=directory.as_posix(),jobs=jobs));print('prepared',len(jobs),'independent embedding audits',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('results','moments','checkpoint','orbits','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.results,a.moments,a.checkpoint,a.orbits,a.output)

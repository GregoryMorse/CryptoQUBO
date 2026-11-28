"""Schedule distinct anchored technology-cell orbits,skipping audited closures."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.anchored_relation_cells import canonical_anchored_cell
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(orbits,moments,checkpoint,closed,audit,output,jobs=32,seconds=25,offset=0,prior_results=None,prior_audits=None,diverse=False):
    catalog=json.loads(orbits.read_text());prior=json.loads(closed.read_text());checked=json.loads(audit.read_text())
    if(checked['result_sha256']!=hashlib.sha256(closed.read_bytes()).hexdigest()or not checked['exact_UNSAT_RUP_replayed']
            or prior['moment_report_sha256']!=hashlib.sha256(moments.read_bytes()).hexdigest()
            or prior['source_checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest()):raise ValueError('verified same-dictionary closure required before deduplicating')
    excluded,_=canonical_anchored_cell(tuple(prior['template_coefficients']),prior['anchor_slot'])
    remaining=[(i,entry)for i,entry in enumerate(catalog['entries'])if tuple(entry['coefficients'])!=excluded]
    additionally_closed=set()
    if prior_results:
        if not prior_audits:raise ValueError('independent audit directory required for prior orbit closures')
        result_dirs=prior_results if isinstance(prior_results,list)else[prior_results];audit_dirs=prior_audits if isinstance(prior_audits,list)else[prior_audits]
        if len(result_dirs)!=len(audit_dirs):raise ValueError('each prior result directory needs its own audit directory')
        for result_dir,audit_dir in zip(result_dirs,audit_dirs):
            for path in result_dir.glob('orbit*.json'):
                saved=json.loads(path.read_text())
                if saved['status']!='fixed_cell_distinct_feature_embedding_UNSAT_RUP_verified':continue
                checked_path=audit_dir/(path.stem+'.audit.json')
                if not checked_path.exists():raise ValueError('prior orbit has not yet passed independent source/CNF/proof audit')
                verified=json.loads(checked_path.read_text())
                if verified['result_sha256']!=hashlib.sha256(path.read_bytes()).hexdigest()or not verified['exact_UNSAT_RUP_replayed']:
                    raise ValueError('prior independent closure is not bound to this orbit result')
                if saved['orbit_catalog_sha256']!=hashlib.sha256(orbits.read_bytes()).hexdigest():raise ValueError('prior result has another orbit catalogue')
                additionally_closed.add(saved['orbit_index'])
        remaining=[(i,e)for i,e in remaining if i not in additionally_closed]
    if diverse:
        # Feasibility first:interleave all five families instead of testing
        # only the smallest literal-coefficient band before the others.
        buckets={family:[v for v in remaining if v[1]['family']==family]for family in sorted({v[1]['family']for v in remaining})};remaining=[]
        while any(buckets.values()):
            for family in buckets:
                if buckets[family]:remaining.append(buckets[family].pop(0))
    chosen=remaining[offset:offset+jobs];directory=output.parent/output.stem.removesuffix('_manifest')
    manifest=dict(output_directory=directory.as_posix(),source_orbit_count=len(catalog['entries']),audited_closed_orbits_skipped=1+len(additionally_closed),
                  orbit_catalog_sha256=hashlib.sha256(orbits.read_bytes()).hexdigest(),jobs=[])
    for index,entry in chosen:
        manifest['jobs'].append(dict(name=f"exact_nonroot_anchored_orbit{index}_family{entry['family']}",threads=1,
            args=['scripts/embed_nonroot_relation_sat.py','--moments',moments.as_posix(),'--checkpoint',checkpoint.as_posix(),
                  '--orbits',orbits.as_posix(),'--orbit-index',str(index),'--output',(directory/f'orbit{index}.json').as_posix(),'--seconds',str(seconds)]))
    atomic_json(output,manifest);print('prepared',len(chosen),'distinct orbits;skipped',1+len(additionally_closed),'independently closed orbits',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('orbits','moments','checkpoint','closed','audit','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--jobs',type=int,default=32);p.add_argument('--seconds',type=int,default=25);p.add_argument('--offset',type=int,default=0)
    p.add_argument('--prior-results',type=Path,action='append');p.add_argument('--prior-audits',type=Path,action='append');p.add_argument('--diverse',action='store_true');a=p.parse_args()
    run(a.orbits,a.moments,a.checkpoint,a.closed,a.audit,a.output,a.jobs,a.seconds,a.offset,a.prior_results,a.prior_audits,a.diverse)

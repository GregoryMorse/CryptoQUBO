"""Run a deterministic bounded list of exact retained-count subproblems."""
from pathlib import Path
from itertools import combinations
import argparse,json,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(folder,*,part=0,parts=2,removed=2,outputs=1,seconds=8,masks=None,control=False,exclude_masks=()):
    folder.mkdir(parents=True,exist_ok=True);b=ROOT/'research_results/compact_campaign_20261001';main=sys.executable;cp=ROOT/'tool_envs/ortools_localbox_20261025/bin/python'
    chosen=([sum(1<<j for j in subset)for subset in combinations(range(8),removed)][part::parts])if masks is None else masks
    chosen=[mask for mask in chosen if mask not in exclude_masks]
    if control:
        c=folder/'control';subprocess.run([main,str(ROOT/'scripts/prepare_interval_phase_control.py'),'--folder',str(c),'--kind','and'],check=True)
        chosen=[7];base=[main,str(ROOT/'scripts/export_joint_retained_count.py'),'--source',str(c/'source.json'),'--problem',str(c/'problem.npz'),'--carry',str(c/'carry.json'),'--technology',str(c/'technology.npz'),'--seed-report',str(c/'seed.json')]
    else:base=[main,str(ROOT/'scripts/export_joint_retained_count.py'),'--source',str(b/'round902/atoms7.json'),'--problem',str(b/'round970/root_problem.npz'),'--carry',str(b/'round948/carry8.json'),'--technology',str(b/'round1025/enriched_costs.npz'),'--seed-report',str(b/'round1026/mip.json')]
    report=dict(format='cryptoqubo.retained-count-deterministic-portfolio.v1',control=control,new_count_cells=outputs,requested_masks=chosen,results=[])
    for mask in chosen:
        problem=folder/f'mask{mask}.npz';out=folder/f'mask{mask}.json'
        subprocess.run(base+['--removed-mask',str(mask),'--output',str(problem)],check=True)
        subprocess.run([str(cp),str(ROOT/'scripts/solve_joint_retained_count_cp.py'),'--source',str(problem),'--output',str(out),'--outputs',str(outputs),'--seconds',str(seconds)],check=True)
        saved=json.loads(out.read_text());report['results'].append(dict(mask=mask,status=saved['status'],solver_status=saved['solver_status'],outputs=saved.get('outputs'),seconds=saved['seconds']))
        atomic_json(folder/'portfolio.json',report)
        if not control and saved['status']=='exact_joint_retained_count_REQUIRES_native_composition':break
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--folder',type=Path,required=True);p.add_argument('--part',type=int,default=0);p.add_argument('--parts',type=int,default=2)
    p.add_argument('--removed',type=int,default=2);p.add_argument('--outputs',type=int,default=1);p.add_argument('--seconds',type=float,default=8);p.add_argument('--masks',type=int,nargs='*');p.add_argument('--control',action='store_true');p.add_argument('--exclude-masks',type=int,nargs='*',default=[])
    a=p.parse_args();run(a.folder,part=a.part,parts=a.parts,removed=a.removed,outputs=a.outputs,seconds=a.seconds,masks=a.masks,control=a.control,exclude_masks=a.exclude_masks)

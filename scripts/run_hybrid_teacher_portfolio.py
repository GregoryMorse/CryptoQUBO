"""Explore only genuinely different mixed teacher charts from an exact audit."""
from pathlib import Path
import argparse,json,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(audit,folder,*,part=0,parts=8):
    report=json.loads(audit.read_text());cases=report['fresh_cases'][part::parts];folder.mkdir(parents=True,exist_ok=True)
    b=ROOT/'research_results/compact_campaign_20261001';cp=ROOT/'tool_envs/ortools_localbox_20261025/bin/python'
    base=[sys.executable,str(ROOT/'scripts/export_joint_retained_count.py'),'--source',str(b/'round902/atoms7.json'),'--problem',str(b/'round970/root_problem.npz'),
        '--carry',str(b/'round948/carry8.json'),'--technology',str(b/'round1025/enriched_costs.npz'),'--seed-report',str(b/'round1026/mip.json')]
    out=dict(format='cryptoqubo.hybrid-teacher-count-portfolio.v1',part=part,parts=parts,requested=cases,results=[])
    for case in cases:
        mask=case['removed_mask'];chart=case['teacher_chart'];name=f'chart{chart}_mask{mask}';model=folder/(name+'.npz');result=folder/(name+'.json')
        subprocess.run(base+['--removed-mask',str(mask),'--teacher',f'hybrid:{chart}','--output',str(model)],check=True)
        seconds=20 if mask in(24,72,80)else 8
        subprocess.run([str(cp),str(ROOT/'scripts/solve_joint_retained_count_cp.py'),'--source',str(model),'--output',str(result),'--seconds',str(seconds)],check=True)
        saved=json.loads(result.read_text());out['results'].append(dict(case,status=saved['status'],solver_status=saved['solver_status'],seconds=saved['seconds'],outputs=saved.get('outputs')))
        atomic_json(folder/'portfolio.json',out)
        if saved['status']=='exact_joint_retained_count_REQUIRES_native_composition':break
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--audit',type=Path,required=True);p.add_argument('--folder',type=Path,required=True);p.add_argument('--part',type=int,default=0);p.add_argument('--parts',type=int,default=8)
    a=p.parse_args();run(a.audit,a.folder,part=a.part,parts=a.parts)

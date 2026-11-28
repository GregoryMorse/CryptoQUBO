"""Summarize bounded campaign evidence without assuming missing reports passed."""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(base,output,start=1133,end=1154):
    reports=[];missing=[]
    for index in range(start,end+1):
        if index==1145:continue # Explicitly recorded direct dependency installation.
        path=base/f'round{index}'/'campaign_summary.json'
        if not path.exists():missing.append(index);continue
        saved=json.loads(path.read_text());reports.append(dict(round=index,**saved))
    caps=[sum(int(v)for v in d.get('concurrent_owned_memory_caps',{}).values())for d in reports]
    all_zero=all(d['limits'].get('memory.swap.max')=='0'for d in reports)
    oom_zero=all(all(int(line.split()[1])==0 for line in d.get('final_memory_events','').splitlines()if line.split()[0]in('oom','oom_kill','oom_group_kill'))for d in reports)
    result=dict(format='cryptoqubo.partial-cover-and-complete-zero-space-resources.v1',reports=reports,missing_wrapper_reports=missing,
                all_reported_campaigns_complete=all(d['status']=='complete'for d in reports),
                all_reported_job_exit_codes_zero=all(j['returncode']==0 for d in reports for j in d['jobs']),
                maximum_recorded_aggregate_owned_RAM_cap_bytes=max(caps,default=0),
                maximum_sampled_cgroup_bytes=max((d.get('peak_cgroup_bytes',0)for d in reports),default=0),
                all_recorded_swap_caps_zero=all_zero,all_recorded_OOM_counters_zero=oom_zero,
                dependency_install1145=dict(package='python-flint',environment='existing research venv',hard_RAM_cap_bytes=1<<30,
                    CPU_quota_cores=1,swap_cap_bytes=0,working_import_and_exact_kernel_calculation_verified=True,
                    standalone_systemd_unit_NO_wrapper_peak_or_OOM_report_preserved=True),
                server80_not_used=True)
    atomic_json(output,result);print({k:v for k,v in result.items()if k!='reports'},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.base,a.output)

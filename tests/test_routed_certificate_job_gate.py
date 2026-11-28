import pytest
from scripts.audit_routed_copy_progress import successful_certificate_jobs


PATH='research_results/compact_campaign_20261001/round397/gurobi_nearest1024.json'
MANIFEST={'jobs':[{'name':'good','args':['script.py','--output',PATH]},
    {'name':'unresolved','args':['other.py','--output','other.json']}]}


def test_individually_finished_certificate_survives_unrelated_guard_timeout():
    summary={'status':'stopped_wall_limit','final_memory_events':'oom0',
        'jobs':[{'name':'good','returncode':0}]}
    assert successful_certificate_jobs(summary,MANIFEST,[PATH])==['good']
    checkpoint=PATH.replace('.json','_last_verified_point.json')
    assert successful_certificate_jobs(summary,MANIFEST,[checkpoint])==['good']
    with pytest.raises(ValueError):successful_certificate_jobs(summary,MANIFEST,['other.json'])


def test_unrelated_failed_job_does_not_weaken_the_selected_job_gate():
    summary={'status':'complete_with_failed_jobs','final_memory_events':'oom0',
        'jobs':[{'name':'good','returncode':0},{'name':'unresolved','returncode':1}]}
    assert successful_certificate_jobs(summary,MANIFEST,[PATH])==['good']
    with pytest.raises(ValueError):successful_certificate_jobs(summary,MANIFEST,['other.json'])


@pytest.mark.parametrize('status',['running','stopped_wall_limit','complete'])
def test_missing_finalization_or_failed_producer_fails_closed(status):
    summary={'status':status,'jobs':[{'name':'good','returncode':0}]}
    with pytest.raises(ValueError):successful_certificate_jobs(summary,MANIFEST,[PATH])
    summary['final_memory_events']='oom0';summary['jobs'][0]['returncode']=1
    with pytest.raises(ValueError):successful_certificate_jobs(summary,MANIFEST,[PATH])

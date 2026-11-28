import pytest
from scripts.audit_quarter_family_campaign import successful_producer


def test_audit_gates_on_the_actual_producing_job_not_runner_exit_or_sibling():
    manifest=dict(jobs=[dict(name='certificate',args=['worker.py','--output','result.json']),
                        dict(name='other',args=['comparison.py'])])
    summary=dict(status='complete_with_failed_jobs',final_memory_events='oom 0',
                 jobs=[dict(name='certificate',returncode=0),dict(name='other',returncode=1)])
    assert successful_producer(summary,manifest,'result.json')==['certificate']
    summary['jobs'][0]['returncode']=1
    with pytest.raises(ValueError):successful_producer(summary,manifest,'result.json')


def test_active_or_unrelated_output_is_not_a_completed_certificate():
    manifest=dict(jobs=[dict(name='certificate',args=['worker.py','--output','result.json'])])
    summary=dict(status='running',jobs=[dict(name='certificate',returncode=0)])
    with pytest.raises(ValueError):successful_producer(summary,manifest,'result.json')
    summary.update(status='complete',final_memory_events='oom 0')
    with pytest.raises(ValueError):successful_producer(summary,manifest,'different.json')

from pathlib import Path
import hashlib,json
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.certify_recharted_coefficient_floor import replay_record

D=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
def read(path):return json.loads(path.read_text())


def test_all1493_stored_retiring_teachers_have_independent_exact_infeasibility_replays():
    full=read(D/'round783/all_basis35.json')
    assert full['all_matching_geometries_materialized']and len(full['cases'])==1948
    expected={r['id']:r for r in full['cases']if any(d['retired_axes']for d in r['derivations'])}
    proofs={};source_hashes={}
    paths=[*(D/'round766').glob('case34_*.json'),*(D/'round785').glob('case*.json'),*(D/'round787').glob('case*.json')]
    for p in paths:
        r=read(p)
        if r['status']!='exact_fixed_teacher_infeasible':continue
        assert r['case_id']in expected and r['case']==expected[r['case_id']]['case']
        source=Path(__file__).resolve().parents[1]/r['source']
        if source not in source_hashes:source_hashes[source]=hashlib.sha256(source.read_bytes()).hexdigest()
        assert source_hashes[source]==r['source_sha256']
        assert replay_farkas(r['case'],r['exact_proof'])['status']=='exact_infeasibility_replayed'
        proofs[r['case_id']]=r
    assert len(proofs)==len(expected)==1493 and set(proofs)==set(expected)


def test_all455_stored_nonretiring_layouts_exclude_cap6_but_current_layout_attains7():
    source=D/'round783/all_basis35.json';full=read(source);digest=hashlib.sha256(source.read_bytes()).hexdigest()
    expected={r['id']:i for i,r in enumerate(full['cases'])if not any(d['retired_axes']for d in r['derivations'])}
    seen=set()
    for p in (D/'round789').glob('case*.json'):
        r=read(p);assert r['status']=='exact_fixed_basis_chart_coefficient_bound_verified'
        assert r['case_id']in expected and r['case_index']==expected[r['case_id']]and r['excluded_cap']==6
        record=full['cases'][r['case_index']]
        assert replay_record(r,record,digest)['integer_maxQ_lower_bound']==7
        seen.add(r['case_id'])
    assert seen==set(expected)and len(seen)==455
    upper=read(D/'round775/proof4096_35Q7.json')
    assert upper['case']==full['cases'][68]['case']and upper['metrics']['maxQ']==7

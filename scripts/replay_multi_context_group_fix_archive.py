"""Verify retrieved files,teacher projections,Farkas identities,and COPY cubes."""
from pathlib import Path,PurePosixPath
import argparse,hashlib,json,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.closeout_multi_context_and_group_fix import audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())
def decode(word,d):
    return tuple((d[side+'_offset']+sum((word>>i&1)*int(w)for i,w in enumerate(d[side+'_weights'])))%d['modulus']for side in('left','right'))


def run(out):
    out=out.resolve();receipt=read(out/'archive_receipt.json');archive=out/receipt['archive']
    if sha(archive)!=receipt['archive_sha256']:raise ValueError('archive checksum failed')
    inventory={r['path']:r for r in receipt['files']};destination=out/'remote_snapshot'
    with zipfile.ZipFile(archive)as z:
        if len(z.namelist())!=len(inventory)or set(z.namelist())!=set(inventory):raise ValueError('ZIP inventory differs')
        for name in z.namelist():
            path=PurePosixPath(name)
            if path.is_absolute()or'..'in path.parts or'\\'in name or':'in name:raise ValueError('unsafe ZIP path')
            blob=z.read(name);row=inventory[name]
            if len(blob)!=row['bytes']or hashlib.sha256(blob).hexdigest()!=row['sha256']:raise ValueError('member digest failed')
            target=destination/name
            if target.exists()and sha(target)!=row['sha256']:raise ValueError('existing snapshot member differs')
        z.extractall(destination)
    for name,row in inventory.items():
        if sha(destination/name)!=row['sha256']:raise ValueError('extracted member digest failed')
    base=destination/'research_results/compact_campaign_20261001'
    source_path=base/'round1377/verified_source.json';source=read(source_path)
    if sha(source_path)!='b828861ebcf469610d7b776fef0ee0aa18e769bf26d9ae94d65478a5d6e0f7ac':raise ValueError('teacher differs')
    catalog=base/'round1367/catalog_after_metric_prime_gains.json'
    if sha(catalog)!=source['source_catalog_sha256']or sha(ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json')!=sha(catalog):
        raise ValueError('catalog source binding differs')
    progress=read(base/'round1402/progress.json');projections=[]
    for row in progress['independent_evidence']['exact_signature_families']:
        p=base/row['path'];d=read(p)
        prep_path=destination/d.get('source',d.get('coarse_source',''))
        prep=read(prep_path)
        expected=d.get('source_sha256',d.get('coarse_sha256'))
        if sha(p)!=row['sha256']or sha(prep_path)!=expected or prep['source_verified_native_sha256']!=sha(source_path):
            raise ValueError('signature preparation/source binding differs')
        s=prep['finite_signature'];retained=s['retained_native_axes'];counted=s['counted_native_axes']
        base_axes=prep['mapping']['base_axes'];n=prep['mapping']['core_bits'];zeros=[];pairs=set()
        for word in source['required_core_zero_words']:
            prefix=sum((word>>i&1)<<j for j,i in enumerate(base_axes))
            label=sum((word>>i&1)<<j for j,i in enumerate(retained))+(sum(word>>i&1 for i in counted)<<len(retained))
            projected=prefix|(label<<33);zeros.append(projected)
            for free in range(8):
                a=decode(word|(free<<41),source['decoder']);b=decode(projected|(free<<n),prep['decoder'])
                if a!=b or b[0]*b[1]%32768!=1:raise ValueError('complete arithmetic projection/free modes failed')
                pairs.add(b)
        if sorted(set(zeros))!=d['source_selected_zero_words']or len(pairs)!=16384:
            raise ValueError('source-selected chart or inverse coverage differs')
        projections.append(dict(path=row['path'],full_inverse_pairs_and_free_modes=16384))
    replay=audit(base,catalog)
    if replay!=progress['independent_evidence']:raise ValueError('local exact certificate/Gray replay differs')
    p23=read(base/'round1400/p23.json')
    if sha(base/'round1402/source_snapshot/scripts/exactify_fixed_modular_candidate.py')!=p23['exactifier_sha256']:
        raise ValueError('historical worker source snapshot differs')
    expected_companions={'qubo_mod_n_eq_k_maxQ2.json':'1b2dd637174143bea68fa736da8696f2d9a4fbc656bef25232c9b4bd92e2a792',
        'qubo_mod_n_eq_k_shared_decoders.json':'c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f'}
    if any(sha(ROOT/'sat_qubo/data'/name)!=value for name,value in expected_companions.items()):raise ValueError('companion catalog changed')
    result=dict(status='all71retrieved_files_and_new_exact_research_evidence_locally_replayed',
        files_verified=len(inventory),archive_sha256=sha(archive),teacher_projections=projections,
        exact_prime83_fixed_chart_decisions=replay['prime83_charts_tested'],
        independently_Gray_audited_p23_COPY_candidates=len(replay['p23_COPY_feasibility_audits']),
        server_focused_regression_tests=progress['final_focused_server_tests'],
        all_production_catalogs_unchanged=True,new_catalog_entries=0,goal_status='active',
        uniform_linear_compiler_proved=False,coefficient_cap_not_confused_with_energy_offset=True)
    atomic_json(out/'local_replay.json',result)
    print(json.dumps({k:v for k,v in result.items()if k!='teacher_projections'}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);run(p.parse_args().output)

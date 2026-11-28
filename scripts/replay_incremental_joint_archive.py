"""Verify recovered fast certificates against their original arithmetic source."""
from pathlib import Path,PurePosixPath
import argparse,hashlib,json,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_face_quotient import verify_signature_certificate,certify_free_orbit_validity
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())
def decode(word,d):
    return tuple((d[side+'_offset']+sum((word>>i&1)*int(w)for i,w in enumerate(d[side+'_weights'])))%d['modulus']for side in('left','right'))


def run(out,source):
    out=out.resolve();receipt=read(out/'archive_receipt.json');archive=out/receipt['archive']
    if sha(archive)!=receipt['archive_sha256']:raise ValueError('archive checksum failed')
    inventory={r['path']:r for r in receipt['files']};snapshot=out/'remote_snapshot'
    with zipfile.ZipFile(archive)as z:
        if len(z.namelist())!=len(inventory)or set(z.namelist())!=set(inventory):raise ValueError('ZIP inventory differs')
        for name in z.namelist():
            path=PurePosixPath(name)
            if path.is_absolute()or'..'in path.parts or'\\'in name or':'in name:raise ValueError('unsafe archive path')
            data=z.read(name);r=inventory[name]
            if len(data)!=r['bytes']or hashlib.sha256(data).hexdigest()!=r['sha256']:raise ValueError('member checksum failed')
            target=snapshot/name
            if target.exists()and sha(target)!=r['sha256']:raise ValueError('existing snapshot differs')
        z.extractall(snapshot)
    for name,r in inventory.items():
        if sha(snapshot/name)!=r['sha256']:raise ValueError('extracted member checksum failed')
    progress=read(snapshot/'research_results/compact_campaign_20261001/round1395/progress.json')
    original=read(source);verdicts=[]
    if sha(source)!='b828861ebcf469610d7b776fef0ee0aa18e769bf26d9ae94d65478a5d6e0f7ac':
        raise ValueError('actual production teacher differs')
    if original['source_catalog_sha256']!=sha(ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'):
        raise ValueError('production catalog differs')
    for row in progress['exact_joint_signature_families']:
        p=snapshot/row['path'];d=read(p);prepared=read(snapshot/d['source'])
        if sha(p)!=row['sha256']or sha(snapshot/d['source'])!=d['source_sha256']:
            raise ValueError('certificate/preparation binding differs')
        if prepared['source_verified_native_sha256']!=sha(source):raise ValueError('wrong teacher source')
        base=prepared['mapping']['base_axes'];signature=prepared['finite_signature']
        retained=signature['retained_native_axes'][0];counted=signature['counted_native_axes']
        selected=[];pairs=set()
        for word in original['required_core_zero_words']:
            prefix=sum((word>>i&1)<<j for j,i in enumerate(base))
            label=(word>>retained&1)+2*sum(word>>i&1 for i in counted)
            projected=prefix|(label<<33);selected.append(projected)
            for free in range(8):
                a=decode(word|(free<<41),original['decoder'])
                b=decode(projected|(free<<37),prepared['decoder'])
                if a!=b or a[0]*a[1]%32768!=1:raise ValueError('arithmetic projection/free modes differ')
                pairs.add(b)
        if sorted(set(selected))!=d['source_selected_zero_words']or len(pairs)!=16384:
            raise ValueError('required zero chart or semantic coverage differs')
        verdict=verify_signature_certificate(d['exact_certificate'],d['decoder'],d['prefix_bits'],
            d['source_selected_zero_words'],d['maximum_count'],d['finite_signature'])
        if verdict!=d['independent_scalar_replay']:raise ValueError('exact moment identity differs')
        verdicts.append(dict(axis=row['axis'],seconds=row['seconds'],verdict=verdict,
            complete_inverse_pairs_and_free_modes=16384,
            orbit=certify_free_orbit_validity(d['decoder'],37)))
    result=dict(status='all20incremental_artifacts_and_three_exact_joint_family_proofs_locally_replayed',
        files_verified=len(inventory),archive_sha256=sha(archive),proofs=verdicts,
        production_catalog_NOT_mutated=True,new_QUBO_entries=0,goal_status='active',
        peak_sampled_campaign_RAM_bytes=progress['peak_sampled_cgroup_bytes'],
        uniform_linear_compiler_proved=False,no_general_linear_leaf_lower_bound_claimed=True)
    atomic_json(out/'local_replay.json',result)
    print(json.dumps(dict(status=result['status'],files=len(inventory),proofs=len(verdicts),
        elapsed_times=[r['seconds']for r in verdicts],peak_sampled_campaign_RAM_bytes=result['peak_sampled_campaign_RAM_bytes'])),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--source',type=Path,required=True)
    a=p.parse_args();run(a.output,a.source)

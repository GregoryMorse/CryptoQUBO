"""Verified positive-only collective energy simplification across small leaves."""
from pathlib import Path
import argparse,hashlib,itertools,json,shutil,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.decoder_spectator_quotient import restrict_and_restore_energy
from scripts.probe_small_NAE_merge_charts import cube
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,shared_leaf_rank)


def replay(report,source_loader=None):
    parents={}
    for ref in report['source_catalogs']:
        raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('spectator source catalog snapshot changed')
        data=json.loads(raw)
        for p in data['entries']+data.get('coefficient_frontier_variants',[]):parents[inverse_leaf_fingerprint(p)]=p
    positives=0
    for row in report['records']:
        parent=parents[row['parent_fingerprint']]
        try:point=restrict_and_restore_energy(parent,row['axes'])
        except ValueError:
            if row['candidate']is not None:raise ValueError('invalid collective restriction published')
        else:
            improves=shared_leaf_rank(point)<shared_leaf_rank(parent)
            if improves!=(row['candidate']is not None):raise ValueError('collective spectator rank classification changed')
            if improves:
                if inverse_leaf_fingerprint(point)!=inverse_leaf_fingerprint(row['candidate']):raise ValueError('collective rewrite changed')
                positives+=1
    return dict(exact_collective_rewrites_replayed=len(report['records']),strict_verified_improvements=positives,
        failures_of_single_restrictions_are_NOT_ANY_infeasibility=True)


def run(output):
    if output.exists():raise ValueError('fresh immutable collective spectator report required')
    folder=output.parent/'catalog_inputs';folder.mkdir(parents=True,exist_ok=False)
    refs=[];parents={}
    for source in(SHARED_CATALOG,SHARED_MAXQ2_CATALOG):
        target=folder/source.name;shutil.copy2(source,target);raw=target.read_bytes()
        refs.append(dict(path=target.resolve().relative_to(ROOT.resolve()).as_posix(),sha256=hashlib.sha256(raw).hexdigest()))
        data=json.loads(raw)
        for p in data['entries']+data.get('coefficient_frontier_variants',[]):parents[inverse_leaf_fingerprint(p)]=p
    records=[];portfolio=[];scanned=skipped=0
    for identity,parent in parents.items():
        if not 1<=parent['variables']<=16:skipped+=1;continue
        scanned+=1;n=parent['variables'];_,_,_,valid=cube(parent);words=np.arange(1<<n)
        axes=[i for i in range(n)if np.array_equal(valid,valid[words^(1<<i)])]
        touched={i for i,c in enumerate(parent['coefficients'][:n])if c};index=n
        for i in range(n):
            for j in range(i+1,n):
                if parent['coefficients'][index]:touched.update((i,j))
                index+=1
        active=sorted(set(axes)&touched)
        if not active:continue
        portfolio.append(parent)
        subsets=([list(s)for width in range(1,len(active)+1)for s in itertools.combinations(active,width)]if len(active)<=8 else
            [[i]for i in active]+[active])
        for subset in subsets:
            row=dict(parent_fingerprint=identity,modulus=parent['modulus'],axes=subset,candidate=None)
            try:point=restrict_and_restore_energy(parent,subset)
            except ValueError as exc:row.update(status='not_a_complete_full_unit_encoding',diagnostic=str(exc))
            else:
                if shared_leaf_rank(point)<shared_leaf_rank(parent):row.update(status='strict_verified_collective_energy_improvement',candidate=point)
                else:row['status']='verified_but_not_a_rank_improvement'
            records.append(row)
    result=dict(format='cryptoqubo.collective-spectator-energy.v1',status='finite_collective_spectator_energy_probe_complete',
        source_catalogs=refs,scanned_small_parent_formulas=scanned,skipped_outside1_to16_variables=skipped,
        records=records,verified_candidate_parent_portfolio=portfolio,public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    result['independent_replay']=replay(result);atomic_json(output,result)
    print('COLLECTIVE_SPECTATOR',result['independent_replay'],flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)

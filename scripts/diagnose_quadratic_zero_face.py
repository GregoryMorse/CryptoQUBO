"""Exact redundancy of complementary zero-pair releases in quadratic charts.

Remaining paired spin rows can force every Ising field to vanish. The even
quadratic values then lie in the column span of [1 | x_i XOR x_j]. An exact
row dependency with a nonzero coefficient on a deleted pair forces that
pair back to zero. This is a zero-EQUALITY test, not QUBO infeasibility.
Run the optional full dyadic source audit only under the bounded runner.
"""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.diagnose_complement_zero_redundancy import exact_determinant


def modular_pivots(matrix,prime=1009):
    a=np.asarray(matrix,dtype=np.int64).copy()%prime
    if a.ndim!=2 or max(a.shape,default=0)>512:raise ValueError('bounded exact matrix required')
    rank=0;pivots=[]
    for col in range(a.shape[1]):
        hits=np.flatnonzero(a[rank:,col])
        if not len(hits):continue
        j=rank+int(hits[0]);a[[rank,j]]=a[[j,rank]]
        a[rank]=a[rank]*pow(int(a[rank,col]),-1,prime)%prime
        factors=a[:,col].copy();factors[rank]=0
        a=(a-factors[:,None]*a[rank])%prime
        pivots.append(col);rank+=1
        if rank==len(a):break
    return tuple(pivots)


def cut_rows(selected,width):
    if (not 2<=width<=25 or not selected or len(selected)>512 or len(set(selected))!=len(selected)
            or any(type(w) is not int or not 0<=w<1<<width for w in selected)):
        raise ValueError('distinct bounded exact zero words required')
    mask=(1<<width)-1;words=set(selected)
    if any(mask^w not in words for w in words):raise ValueError('complete antipodal zero pairs required')
    pairs=tuple(sorted(w for w in words if w<mask^w))
    bits=np.asarray([[w>>i&1 for i in range(width)] for w in pairs],dtype=np.int64)
    C=np.column_stack((np.ones(len(bits),dtype=np.int64),*(bits[:,i]^bits[:,j] for i,j in combinations(range(width),2))))
    return pairs,bits,C


def spin_witness(bits,deleted):
    rows=tuple(i for i in range(len(bits)) if i!=deleted)
    spin=2*bits-1
    chosen=tuple(rows[i] for i in modular_pivots(spin[list(rows)].T))
    if len(chosen)!=bits.shape[1]:return None
    determinant=exact_determinant(spin[list(chosen)].tolist())
    if not determinant:raise AssertionError('modular spin minor was not nonzero over integers')
    return dict(pair_indices=chosen,integer_determinant=determinant)


def analyze(selected,width):
    import sympy as sp
    from scripts.recondition_leaf_integer_lattice import primitive_rational_kernel_basis
    pairs,bits,C=cut_rows(selected,width)
    basis=primitive_rational_kernel_basis(C.T)
    if not basis.rows:basis=sp.zeros(0,len(C))
    if max((abs(int(v)) for v in basis),default=0)>10**6:raise ValueError('finite exact relation-height guard reached')
    relations=np.asarray(basis.tolist(),dtype=np.int64).reshape((basis.rows,len(C)))
    rank=len(modular_pivots(C));relation_rank=len(modular_pivots(relations))
    if rank+relation_rank!=len(C) or np.any(relations@C):
        raise ValueError('complete exact row-dependency space not certified')
    witnesses=[];witness_ids={};releases=[]
    for i in range(len(C)):
        hits=np.flatnonzero(relations[:,i])
        if not len(hits):
            releases.append(dict(pair_index=i,status='nonredundant_zero_equality_release'));continue
        witness=spin_witness(bits,i)
        if witness is None:
            releases.append(dict(pair_index=i,status='not_certified_by_zero_field_test'));continue
        key=tuple(witness['pair_indices'])
        if key not in witness_ids:witness_ids[key]=len(witnesses);witnesses.append(witness)
        releases.append(dict(pair_index=i,status='exactly_redundant_zero_equality_release',
            relation_index=int(hits[0]),spin_witness_index=witness_ids[key]))
    result=dict(format='cryptoqubo.quadratic-zero-face-release-analysis.v1',width=width,
        antipodal_pairs=pairs,even_feature_columns=C.shape[1],exact_even_rank=rank,
        exact_relation_rank=relation_rank,integer_row_relations=relations.tolist(),
        spin_rank_witnesses=witnesses,releases=releases,
        zero_equalities_ONLY_not_inequalities_or_general_leaf_infeasibility=True)
    result=json.loads(json.dumps(result));result['independent_replay']=replay(selected,result)
    return result


def replay(selected,report):
    pairs,bits,C=cut_rows(selected,report['width']);n=len(bits[0]);relations=np.asarray(report['integer_row_relations'],dtype=np.int64).reshape((-1,len(C)))
    if (tuple(report['antipodal_pairs'])!=pairs or len(modular_pivots(C))!=report['exact_even_rank']
            or len(modular_pivots(relations))!=report['exact_relation_rank']
            or report['exact_even_rank']+report['exact_relation_rank']!=len(C)
            or np.any(relations@C) or len(report['releases'])!=len(C)):
        raise ValueError('complete exact even-feature dependency replay failed')
    witnesses=report['spin_rank_witnesses'];checked={};redundant=0;nonredundant=0
    for i,row in enumerate(report['releases']):
        if row['pair_index']!=i:raise ValueError('one ordered record per deleted zero pair required')
        if row['status']=='nonredundant_zero_equality_release':
            if np.any(relations[:,i]):raise ValueError('claimed nonredundant pair has an exact dependency')
            nonredundant+=1;continue
        if row['status']=='not_certified_by_zero_field_test':continue
        if row['status']!='exactly_redundant_zero_equality_release':raise ValueError('unrecognized release status')
        relation=relations[row['relation_index']]
        if not relation[i]:raise ValueError('dependency does not force the deleted pair')
        wi=row['spin_witness_index'];w=witnesses[wi];indices=tuple(w['pair_indices'])
        if len(indices)!=n or len(set(indices))!=n or i in indices or any(not 0<=j<len(C) for j in indices):
            raise ValueError('spin witness does not avoid the deleted pair')
        if wi not in checked:checked[wi]=exact_determinant((2*bits[list(indices)]-1).tolist())
        if not checked[wi] or checked[wi]!=w['integer_determinant']:raise ValueError('nonzero integer spin determinant failed replay')
        redundant+=1
    return dict(pairs=len(C),exactly_redundant=redundant,nonredundant_at_zero_equality_level=nonredundant,
        unresolved=len(C)-redundant-nonredundant,quadratic_feasibility_or_compiler_NOT_claimed=True)


def run(source,output):
    from scripts.probe_promoted_orbit_parent_band import audited_active_core
    from scripts.polish_streaming_fixed_leaf import atomic_json
    started=time.monotonic();saved=json.loads(source.read_text());leaf=saved['shared_leaf']
    base=audited_active_core(leaf,deadline=started+100)
    report=analyze(base['selected'],base['width'])
    report.update(source=source.as_posix(),modulus=base['modulus'],selected_zero_words=base['selected'],
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source_active_cube_audit=base['independent_active_cube_audit'],seconds=time.monotonic()-started,
        physical_ports_NOT_reduced=True,public_catalog_mutated=False)
    atomic_json(output,report);print(dict(modulus=base['modulus'],width=base['width'],
        seconds=report['seconds'],**report['independent_replay']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--replay',type=Path);a=p.parse_args()
    if a.replay:
        from scripts.probe_promoted_orbit_parent_band import audited_active_core
        from scripts.polish_streaming_fixed_leaf import atomic_json
        saved=json.loads(a.replay.read_text());source=json.loads(a.source.read_text())
        if (Path(saved['source']).resolve()!=a.source.resolve()
                or saved.get('source_sha256',hashlib.sha256(a.source.read_bytes()).hexdigest())!=hashlib.sha256(a.source.read_bytes()).hexdigest()):
            raise ValueError('different frozen source for face replay')
        base=audited_active_core(source['shared_leaf'])
        if (tuple(saved['selected_zero_words'])!=tuple(base['selected']) or saved['width']!=base['width']
                or saved['modulus']!=base['modulus']):raise ValueError('source cube zero chart differs from the face certificate')
        checked=replay(base['selected'],saved)
        result=dict(format='cryptoqubo.independent-dyadic-zero-face-proof.v1',source=a.source.as_posix(),
            source_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),zero_face=saved,
            core_decoder={k:base[k] for k in ('modulus','width','left_offset','right_offset','left_weights','right_weights')},
            full_source_cube_audit=base['independent_active_cube_audit'],independent_replay=checked,
            no_general_leaf_infeasibility_or_uniform_compiler_claim=True)
        atomic_json(a.output,result);print(checked,flush=True)
    else:run(a.source,a.output)

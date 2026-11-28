"""Exact ANY obstructions from singleton fibers of small decoder charts.

A unit with just one arithmetic-valid representation forces that word to
zero in EVERY encoding. Full rank of these forced quadratic feature rows
or an integer Farkas identity proves infeasibility for this fixed chart,
without fixing representatives of any non-singleton fiber. LP feasibility
alone does not establish a QUBO, and a numerical UNSAT status is not proof.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_small_NAE_merge_charts import cube
from scripts.probe_exact_signed_trit_two_state_cell import recover_farkas,verify_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def independent_row_indices_mod101(matrix):
    """Exact finite-field minor certificate; no floating rank threshold."""
    basis={};selected=[]
    for i,row in enumerate(np.asarray(matrix,dtype=np.int64)%101):
        row=row.copy()
        for j in sorted(basis):
            if row[j]:row=(row-int(row[j])*basis[j])%101
        nonzero=np.flatnonzero(row)
        if not len(nonzero):continue
        j=int(nonzero[0]);row=row*pow(int(row[j]),-1,101)%101
        basis[j]=row;selected.append(i)
        if len(selected)==matrix.shape[1]:break
    return selected


def geometry(chart):
    bits,F,X,valid=cube(chart)
    groups={int(a):np.flatnonzero(valid&(X==a)).tolist()for a in sorted(set(X[valid]))}
    if len(groups)!=len({int(X[w])for w in chart['mapped_source_zero_words']}):
        raise ValueError('source care no longer covers every represented unit')
    forced=sorted(rows[0]for rows in groups.values()if len(rows)==1)
    return F,valid,groups,forced


def replay(chart,proof):
    F,valid,groups,forced=geometry(chart)
    if proof.get('mandatory_zero_words')!=forced:return False
    if proof['kind']=='full_rank_mandatory_zero_rows_mod101':
        rows=proof['independent_mandatory_zero_words'];bad=proof['invalid_word']
        if any(w not in forced for w in rows)or not 0<=bad<len(F)or valid[bad]:return False
        return len(rows)==F.shape[1]and len(independent_row_indices_mod101(F[rows]))==F.shape[1]
    if proof['kind']=='integer_Farkas_using_only_mandatory_zeros':
        return verify_farkas(proof['exact_farkas'],F,(~valid).astype(np.int64),forced)
    return False


def audit_chart(chart,env):
    import gurobipy as gp
    F,valid,groups,forced=geometry(chart)
    independent=independent_row_indices_mod101(F[forced])
    record=dict(modulus=chart['modulus'],variables=chart['variables'],
        arithmetic_valid_words=int(valid.sum()),unit_groups=len(groups),
        singleton_unit_groups=len(forced),quadratic_feature_dimension=F.shape[1],
        mandatory_row_rank_mod101=len(independent),chart=chart,proof=None,
        scope='this exact pair of affine decoders; ALL valid representative choices; no coefficient cap',
        other_decoder_charts_NOT_excluded=True)
    if len(independent)==F.shape[1]and np.any(~valid):
        proof=dict(kind='full_rank_mandatory_zero_rows_mod101',mandatory_zero_words=forced,
            independent_mandatory_zero_words=[forced[i]for i in independent],
            invalid_word=int(np.flatnonzero(~valid)[0]),prime=101)
        if not replay(chart,proof):raise AssertionError('exact mandatory rank proof failed replay')
        record.update(status='exact_ANY_infeasible_for_fixed_decoder_chart',proof=proof)
        return record
    if not forced:
        # This necessary relaxation has no required zeros. Constant Q=1
        # satisfies every semantic gap; solving it adds no information.
        record.update(status='mandatory_zeros_relaxation_feasible_NOT_an_encoding',
            trivial_relaxation_witness_constant=1,numeric_status=None,seconds=0.)
        return record
    with gp.Model('mandatory_zeros_ANY_relaxation',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1
        model.Params.TimeLimit=3;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        model.Params.FeasibilityTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        inequalities=model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
        equalities=model.addMConstr(F[forced].astype(float),q,'=',np.zeros(len(forced)))
        model.setObjective(0);model.optimize()
        record.update(numeric_status=int(model.Status),seconds=float(model.Runtime),
            status='ANY_relaxation_unresolved_NOT_an_encoding')
        if model.SolCount:record['status']='mandatory_zeros_relaxation_feasible_NOT_an_encoding'
        elif model.Status==gp.GRB.INFEASIBLE:
            exact=recover_farkas(inequalities.FarkasDual,equalities.FarkasDual,F,(~valid).astype(np.int64),forced)
            if exact is not None:
                proof=dict(kind='integer_Farkas_using_only_mandatory_zeros',
                    mandatory_zero_words=forced,exact_farkas=exact)
                if not replay(chart,proof):raise AssertionError('mandatory Farkas proof failed exact replay')
                record.update(status='exact_ANY_infeasible_for_fixed_decoder_chart',proof=proof)
    return record


def run(source,output):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable ANY obstruction report required')
    records=[];started=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for old in json.loads(source.read_bytes())['records']:
            if old['candidate']is not None:continue
            record=audit_chart(old['chart'],env);records.append(record)
            atomic_json(output,dict(status='in_progress',records=records))
            print(record['modulus'],record['variables'],record['status'],record['singleton_unit_groups'],flush=True)
    result=dict(status='mandatory_fiber_ANY_obstruction_audit_complete',records=records,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        exact_ANY_obstructions=sum(r['proof']is not None for r in records),
        public_catalog_mutated=False,other_decoder_charts_NOT_excluded=True,
        seconds=time.monotonic()-started)
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.source,a.output)

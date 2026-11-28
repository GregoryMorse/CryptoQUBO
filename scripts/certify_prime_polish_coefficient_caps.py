"""Recover exact small Farkas contradictions for the two fixed prime charts."""
from pathlib import Path
import argparse
import json
import math
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
from sympy import Matrix
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.fixed_chart_coefficient_dual import verify
from scripts.polish_shared_semantic_core import projected_geometry
from scripts.refreshed_count_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped')):
        raise ValueError('fresh post-polish epoch and exact dual controls required')
    before = json.loads((ROOT/'research_results/compact_campaign_20261001/round2364/catalog_before.json').read_bytes())
    started = time.monotonic()
    report = dict(status='exact_fixed_chart_caps_running',catalog_sha256=EXPECTED,records=[],catalog_mutated=False)
    atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for p in (43,47):
            source = next(e for e in before['entries'] if e['modulus']==p)
            g = projected_geometry(source)
            if len(g['active']) != source['variables']:
                raise ValueError('this independent proof uses full unprojected13variable charts only')
            F = g['matrix'].astype(np.int64)
            d = F.shape[1]
            cap = metrics(source)['maxQ']-1
            Z = F[g['zeros']]
            inequalities = np.vstack((F,np.eye(d,dtype=np.int64),-np.eye(d,dtype=np.int64)))
            rhs = np.concatenate((g['threshold'],np.full(2*d,-cap,dtype=np.int64)))
            all_rows = np.vstack((inequalities,Z))
            all_rhs = np.concatenate((rhs,np.zeros(len(Z),dtype=np.int64)))
            record = dict(modulus=p,excluded_cap=cap,certificate=None,exact_lower_bound_proved=False)
            with gp.Model('exact_fixed_chart_cap_contradiction',env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
                model.Params.TimeLimit=8;model.Params.Method=1;model.Params.Presolve=0
                model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
                q = model.addMVar(d,lb=-gp.GRB.INFINITY,ub=gp.GRB.INFINITY)
                a = model.addMConstr(inequalities,q,gp.GRB.GREATER_EQUAL,rhs)
                z = model.addMConstr(Z,q,gp.GRB.EQUAL,np.zeros(len(Z)))
                model.setObjective(0);model.optimize()
                record.update(numeric_status=int(model.Status),numeric_seconds=float(model.Runtime))
                if model.Status == gp.GRB.INFEASIBLE:
                    weights = -np.concatenate((a.FarkasDual,z.FarkasDual))
                    support = np.flatnonzero(np.abs(weights)>1e-8)
                    record['native_dual_support'] = len(support)
                    if len(support) <= d+1:
                        null = Matrix(all_rows[support].T.tolist()).nullspace()
                        if len(null)==1:
                            values = list(null[0]);D=math.lcm(*(int(v.q) for v in values))
                            exact = [int(v*D) for v in values]
                            if sum(w*int(all_rhs[i]) for i,w in zip(support,exact)) < 0:
                                exact = [-w for w in exact]
                            divisor=math.gcd(*exact);exact=[w//divisor for w in exact]
                            rows=[]
                            for i,w in zip(map(int,support),exact):
                                if i < len(F):kind,index='cube',i
                                elif i < len(F)+d:kind,index='lower',i-len(F)
                                elif i < len(F)+2*d:kind,index='upper',i-len(F)-d
                                else:kind,index='zero',int(g['zeros'][i-len(F)-2*d])
                                rows.append(dict(kind=kind,index=index,weight=w))
                            certificate=dict(source_fingerprint=inverse_leaf_fingerprint(source),excluded_maxQ_cap=cap,rows=rows)
                            proof=verify(source,certificate)
                            record.update(certificate=certificate,independent_proof=proof,exact_lower_bound_proved=True)
            report['records'].append(record)
            atomic_json(output,report)
            print('EXACT_FIXED_CAP',p,cap,record['exact_lower_bound_proved'],record.get('native_dual_support'),flush=True)
    report.update(status='exact_fixed_chart_coefficient_caps_verified' if all(r['exact_lower_bound_proved'] for r in report['records']) else
        'fixed_chart_dual_recovery_incomplete_NO_extra_lower_claim',seconds=time.monotonic()-started)
    if sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('read-only coefficient-cap proof changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())

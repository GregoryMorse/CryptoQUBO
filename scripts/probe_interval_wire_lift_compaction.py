"""Broaden the current lift alphabet with zero-cost signed interval wires.

Reuse the exact affine-root closure, not a fresh coefficient solver. Every
wire is Boolean on the COMPLETE re-audited parent zero chart. New roots are
safe on all off-chart integer inputs. Keep the known feasible cell set as
an incumbent and seek a smaller set. A finite partial alphabet/timeout is
never reported as an infeasibility or an all-width result.
"""
from pathlib import Path
import argparse
import itertools
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_count_circuit import expression, literal, value
from compiler.affine_port_dyadic_lift import wires, make_bank, construct
from compiler.affine_port_lift_certificate import attach
from compiler.zero_chart_dyadic_lift import chart
from compiler.sparse_xor_cell_selection import coordinates
from compiler.syndrome_exchange import improve
from compiler.boolean_readout_module import packed
from compiler.majority_polarity_ports import orbit_wires
from scripts.search_current_rank_root_carry import close_roots, root_truth
from scripts.select_sparse_virtual_lift_cells import select
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics


def enrich_bank(bank, old, added, span, mask, *, deadline, maximum=40000):
    tested=0;before=len(bank);complete=True
    # Interleave the added ports so the cap does not spend the entire budget
    # on the first wire. Scope: exactly one new wire per additional cell.
    for size in (1,2):
        for original in itertools.combinations(old,size):
            for new in added:
                ports=[new,*original]
                for phase in range(0,1<<len(ports),2):
                    values=[p['truth']^(mask if phase>>j&1 else 0)for j,p in enumerate(ports)]
                    truth=values[0]&values[1]
                    if len(values)==3:truth|=(values[0]&values[2])|(values[1]&values[2])
                    signature=span.reduce(truth)[0];tested+=1
                    if signature and signature not in bank:
                        bank[signature]=(dict(inputs=[p['form']for p in ports],phase=phase),truth)
                    if len(bank)>=maximum or time.monotonic()>=deadline:
                        complete=False;break
                if not complete:break
            if not complete:break
        if not complete:break
    return dict(initial_cells=before,final_cells=len(bank),new_cells=len(bank)-before,
                cells_tested=tested,complete_for_one_new_wire_per_cell=complete,
                NOT_a_full_affine_port_alphabet=True)


def run(output,mode='interval',only_next=False):
    if output.exists():raise ValueError('fresh immutable interval-wire receipt required')
    base=ROOT/'research_results/compact_campaign_20261001'
    portfolio=base/'round1950/parents16384.json';flatpath=base/'round1962/flat32768.json'
    if sha(portfolio)!='3836f8c32d89dc46d854d094ee49e01e8794034a18397db1307319e2a12de210':
        raise ValueError('reviewed parent portfolio changed')
    p=json.loads(portfolio.read_bytes());flat=json.loads(flatpath.read_bytes())['candidate']
    p14=next(row['candidate']for row in p['records']if row['candidate']['metrics']['maxQ']==7)
    cases=[('reduce16384',p14['affine_port_lift']['parent'],p14),
           ('reduce32768',flat['affine_port_lift']['parent'],flat)]
    if mode=='polarity':
        compact_path=base/'round1964/compact.json'
        if sha(compact_path)!='ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
            raise ValueError('reviewed44-port source changed')
        known=json.loads(compact_path.read_bytes())['records'][1]['candidate']
        cases[1]=('reduce32768',known['affine_port_lift']['parent'],known)
    if only_next:cases=cases[1:]
    report=dict(status='interval_wire_compaction_running',records=[],public_catalog_mutated=False,
                mode=mode,uniform_linear_recurrence_proved=False)
    atomic_json(output,report)
    for label,parent,known in cases:
        started=time.monotonic();parent['verification']=verify_shared_leaf_certificate(parent)
        zeros,columns,carry=chart(parent);n=parent['variables'];mask=(1<<len(zeros))-1
        span=BinarySpan((mask,*columns));target=span.reduce(carry)[0];available=wires(parent,zeros)
        raw=np.asarray(zeros,dtype=np.uint64)
        B=((raw[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        forms=[(p['form']['constant'],tuple(dict(p['form']['terms']).get(i,0)for i in range(n)))for p in available]
        if mode=='interval':
            roots,truths,closure=close_roots(forms,B,maximum=len(available)+12,
                deadline=time.monotonic()+8,complemented=True,maximum_trials=1000000)
            known_truth={min(p['truth'],mask^p['truth'])for p in available};added=[]
            for form,truth in zip(roots,truths):
                if min(truth,mask^truth)in known_truth:continue
                if root_truth(form,B)!=(form,truth):raise ValueError('new interval wire changed on independent replay')
                added.append(dict(name='interval:'+str(len(added)),truth=truth,virtual=True,
                    form=expression(form[0],[(i,v)for i,v in enumerate(form[1])if v])))
        else:
            available,added,closure=orbit_wires(parent,zeros)
        added.sort(key=lambda p:(sum(abs(v)for _,v in p['form']['terms']),len(p['form']['terms'])))
        bank=make_bank(available,span,mask,time.monotonic()+20)
        # Preserve every warm cell even when it used a wire absent from the
        # original alphabet. The current44-port witness remains an incumbent.
        for cell in known['affine_port_lift']['cells']:
            bits=[packed(np.asarray([value(literal(part,cell['phase']>>j&1),w)for w in zeros],dtype=np.int64))
                  for j,part in enumerate(cell['inputs'])]
            truth=bits[0]&bits[1]
            if len(bits)==3:truth|=(bits[0]&bits[2])|(bits[1]&bits[2])
            signature=span.reduce(truth)[0]
            if not signature:raise ValueError('warm point unexpectedly has an affine-only defining cell')
            bank.setdefault(signature,(cell,truth))
        enrichment=enrich_bank(bank,available,added,span,mask,deadline=time.monotonic()+15)
        keys=list(bank);positions={key:i for i,key in enumerate(keys)};warm=[]
        for cell in known['affine_port_lift']['cells']:
            bits=[packed(np.asarray([value(literal(part,cell['phase']>>j&1),w)for w in zeros],dtype=np.int64))
                  for j,part in enumerate(cell['inputs'])]
            truth=bits[0]&bits[1]
            if len(bits)==3:truth|=(bits[0]&bits[2])|(bits[1]&bits[2])
            signature=span.reduce(truth)[0]
            if signature not in positions:raise ValueError('enriched bank lost a known feasible cell')
            warm.append(positions[signature])
        actual=0
        for i in warm:actual^=keys[i]
        if actual!=target or len(warm)!=len(set(warm)):raise ValueError('warm incumbent changed its exact original syndrome')
        priority=[(len(bank[k][0]['inputs'])!=2,sum(len(p['terms'])for p in bank[k][0]['inputs']))for k in keys]
        data=coordinates(keys,target,priorities=priority)
        exchange=improve(data,seconds=10,restarts=12,maximum_queries=20000000,initial_selection=warm)
        row=dict(label=label,parent_fingerprint=inverse_leaf_fingerprint(parent),parent_variables=n,
            known_child_variables=known['variables'],base_wires=len(available),added_wires=added,
            closure=closure,enrichment=enrichment,rank=data['rank'],nonzeros=data['nonzeros'],
            warm_cells=len(warm),exchange=exchange,candidate=None)
        report['records'].append(row);atomic_json(output,report)
        print('INTERVAL_WIRE_BANK',label,'new_wires',len(added),enrichment,'exchange_cells',exchange['cells'],flush=True)
        best=exchange['selected']
        if len(best)==len(warm):
            decision=select(data,'gurobi',40,maximum_cells=len(best),minimum_cells=0,
                hints=best,improve_incumbent=True)
            row['selection']=decision
            if decision['selected']is not None and len(decision['selected'])<len(best):best=decision['selected']
        if len(best)<len(warm):
            residual=carry;actual=0
            for i in best:residual^=bank[keys[i]][1];actual^=keys[i]
            rem,phase=span.reduce(residual)
            if actual!=target or rem:raise ValueError('compacted candidate failed full original syndrome')
            child=attach(parent,construct(parent,[bank[keys[i]][0]for i in best],[(phase>>i)&1 for i in range(n+1)]))
            child['verification']=verify_shared_leaf_certificate(child);child['metrics']=metrics(child)
            row.update(candidate=child,parent=parent,status='exact_interval_wire_compaction_verified')
        else:row['status']='no_smaller_cell_set_within_budget_NOT_infeasibility'
        row['seconds']=time.monotonic()-started;atomic_json(output,report)
        print('INTERVAL_WIRE_DONE',label,row['status'],row['candidate']['metrics']if row['candidate']else'',flush=True)
    report['status']='finite_interval_wire_compaction_finished';atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--mode',choices=('interval','polarity'),default='interval')
    p.add_argument('--only-next',action='store_true');a=p.parse_args()
    run(a.output,a.mode,a.only_next)

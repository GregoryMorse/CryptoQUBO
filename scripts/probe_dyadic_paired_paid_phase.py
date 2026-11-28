"""Test two old-literal substitutions for the ports of a certified dyadic tower."""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.audit_dyadic_frozen_orbit_sections import retained_axes,test_context
from scripts.probe_frozen_joint_count import (
    SHARED_CATALOG, certified_chart, inverse_leaf_fingerprint,
)
from scripts.probe_selected_mod32_orbit import find_address
from scripts.polish_streaming_fixed_leaf import atomic_json


def phase_grid(B,x,frozen):
    """Index rows by odd residue modulo 4096, and original orbit word."""
    phase = B[:,frozen]@np.array([1,2,4,8])
    point = (x%4096)>>1
    p = 16*point+phase
    order = np.argsort(p)
    if not np.array_equal(p[order],np.arange(32768)):
        raise ValueError('frozen phase/residue grid did not replay every row once')
    return order.reshape(2048,16)


def signed_ports(enable,axes):
    """Each retained literal that by itself still covers every residue."""
    if enable.ndim!=3 or enable.shape[1]!=4 or enable.shape[2]!=len(axes):
        raise ValueError('bounded candidate table with four phases required')
    values = enable.astype('uint8').transpose(2,0,1)@np.array([1,2,4,8],dtype='uint8')
    out = []
    for mask,j in zip(values,axes):
        if np.all(mask):
            out.append((j,False,mask))
        if np.all(mask!=15):
            out.append((j,True,mask^15))
    return out


def accepted_pairs(B,grid,frozen,kept):
    """Enumerate complete-coverage literal substitutions with two fixed ports."""
    for slots in combinations(range(4),2):
        fixed = tuple(i for i in range(4) if i not in slots)
        for vals in product((0,1),repeat=2):
            phases = tuple(k for k in range(16) if tuple(k>>i&1 for i in fixed)==vals)
            loc = B[grid[:,phases]]
            old = loc[:,:,kept]
            a,b = [signed_ports(old==loc[:,:,frozen[i],None],kept) for i in slots]
            for left,flip,c in a:
                for right,flop,d in b:
                    w = c&d
                    if not np.all(w):
                        continue
                    rule = dict(frozen_slots=slots,fixed_slots=fixed,fixed_values=vals,
                                aliases=((left,flip),(right,flop)))
                    if np.any(w&(w-1)):
                        yield rule,None
                        continue
                    # Exactly one permitted row for every unit residue.
                    choice = np.array(phases,dtype='uint8')[np.take(np.array([0,0,1,0,2,0,0,0,3]),w)]
                    yield rule,choice


def alias_sweep(source,address,limit,seconds):
    chart = certified_chart(source)
    B = chart['B']
    x,y = (chart[k]%65536 for k in ('L','R'))
    frozen,_ = retained_axes(source,4096)
    kept = [i for i in range(source['variables']) if i not in frozen]
    grid = phase_grid(B,x,frozen)
    slope = (np.array([pow(int(v),-2,32) for v in x])-1)//8
    aa,flags = find_address(B,slope)
    if aa is None or set(aa)&set(frozen):
        raise ValueError('shared address must lie among the retained columns')
    codes = B[:,aa]@np.array([1,2,4])
    rows = np.arange(len(grid))
    joined_codes = codes[grid]
    if np.any(joined_codes!=joined_codes[:,:1]):
        raise ValueError('the chosen address must be a low-residue invariant')
    address_rows = rows[joined_codes[:,0]==address]
    rules = {}
    census = Counter()
    for rule,choice in accepted_pairs(B,grid,frozen,kept):
        census['covering_rules'] += 1
        if choice is None:
            census['nonunique_rules'] += 1
            continue
        census['unique_rules'] += 1
        varied = int(np.bitwise_or.reduce(choice)^np.bitwise_and.reduce(choice))
        if varied.bit_count()<2:
            continue
        census['two_dynamic_rules'] += 1
        periodic = bool(np.all(choice.reshape(-1,16)==choice[:16]))
        census['globally_periodic_rules' if periodic else 'globally_nonperiodic_rules'] += 1
        local = choice[address_rows]
        if np.all(local==local[0]):
            census['constant_at_address_rules'] += 1
            continue  # frozen-constant sections audited separately
        token = local.tobytes()
        if token not in rules:
            # No global rows need to be retained in this local test.
            rules[token] = (rule,periodic,int(np.unique(choice).size))

    stop = time.monotonic()+seconds
    records = []
    checked = 0
    print('PAIRED CENSUS',dict(census),len(rules),flush=True)
    # Test sections which vary beyond mod 32 and use more than two
    # distinct phases first. Prefer genuine mixtures on the bad address.
    ordered = sorted(rules.items(),key=lambda item:(item[1][1],-len(set(item[0]))))
    for token,(rule,periodic,phases) in ordered:
        if len(records)>=limit or time.monotonic()>=stop:
            break
        choice = np.frombuffer(token,dtype='uint8')
        at = grid[address_rows,choice]
        if not np.array_equal(x[at]%4096,2*address_rows+1):
            raise AssertionError('sorted local residue cover not preserved')
        for q,i in zip(rule['aliases'],rule['frozen_slots']):
            j,flip = q
            if np.any(B[at,frozen[i]]!=(B[at,j]^flip)):
                raise AssertionError('the proposed old-literal equality failed its replay')
        rpt = test_context(4096,x[at],y[at],B[np.ix_(at,kept)])
        rec = (rpt['least_degree'],[v['polynomial_rank'] for v in rpt['degree_filtration']])
        checked += 1
        records.append(dict(rule=rule,periodic_mod32=periodic,phases=phases,
                            phases_at_address=len(set(token)),
                            least_degree=rec[0],polynomial_ranks=rec[1]))
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),frozen_axes=frozen,address=address,
                address_axes=aa,complements=flags,total_distinct_nonconstant_address_sections=len(rules),
                complete_policy_check=checked==len(rules),distinct_address_sections_checked=checked,
                phases=census,checked_section_count=checked,records=records,
                scope='Two old literals (with sign) replace two old phase ports; the other pair is fixed. Exact cover comparison, then top-plane degree filtration for unique sections. Ambiguous sections are counted but not excluded.')


def replay_rule(B,grid,frozen,rule):
    phases = [p for p in range(16) if all(p>>i&1==v for i,v in
                                         zip(rule['fixed_slots'],rule['fixed_values']))]
    rows = grid[:,phases]
    ok = np.ones(rows.shape,dtype=bool)
    for f,(j,sign) in zip(rule['frozen_slots'],rule['aliases']):
        ok &= B[rows,frozen[f]]==(B[rows,j]^sign)
    if np.any(ok.sum(axis=1)!=1):
        raise ValueError('the stored rule does not select a single row in each fiber')
    return rows[np.arange(len(rows)),ok.argmax(axis=1)]


def recheck(source,receipt):
    digest = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=digest:
        raise ValueError('the exact paid-port candidate bit chart changed')
    chart = certified_chart(source)
    B = chart['B']
    x,y = (chart[k]%65536 for k in ('L','R'))
    frozen,_ = retained_axes(source,4096)
    kept = [i for i in range(source['variables']) if i not in frozen]
    grid = phase_grid(B,x,frozen)
    slope = (np.array([pow(int(v),-2,32) for v in x])-1)//8
    aa,flags = find_address(B,slope)
    if aa is None or set(aa)&set(frozen):
        raise ValueError('lost the source address ports')
    addresses = B[:,aa]@np.array([1,2,4])
    out = []
    for row in receipt['records']:
        if row['least_degree'] is None or row['least_degree']>4:
            continue
        sel = replay_rule(B,grid,frozen,row['rule'])
        if not np.array_equal(x[sel]%4096,np.arange(1,4096,2)):
            raise AssertionError('alias section must cover every low residue')
        deg = []
        for address in range(8):
            ab = sel[addresses[sel]==address]
            r = test_context(4096,x[ab],y[ab],B[np.ix_(ab,kept)])
            deg.append(r['least_degree'])
        if deg[receipt['address']]!=row['least_degree']:
            raise AssertionError('replayed local degree disagrees with the first certificate')
        print('PAIRED RECHECK',row['rule'],deg,flush=True)
        out.append(dict(rule=row['rule'],unique_low_residues=len(sel),degrees_by_address=deg,
                        all_top_only_degree_at_most_four=all(d is not None and d<=4 for d in deg)))
    return dict(source_fingerprint=digest,source_address=receipt['address'],address_axes=aa,
                flags=flags,replayed_rules=out,
                scope='Each selected physical substitution replayed in every fiber and tested on all eight address slices. Local top-only correction degree, not common coefficients or a materialized inverse lift.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,56),default=40)
    p.add_argument('--limit',type=int,default=512)
    p.add_argument('--address',type=int,choices=range(8),default=1)
    p.add_argument('--recheck',type=Path)
    a = p.parse_args()
    if a.output.exists() or not 1<=a.limit<=1024:
        p.error('fresh receipt and bounded candidate menu required')
    source = next(r for r in json.loads(SHARED_CATALOG.read_bytes())['entries'] if r['modulus']==65536)
    if a.recheck is not None:
        result = recheck(source,json.loads(a.recheck.read_bytes()))
        atomic_json(a.output,result)
        return
    result = alias_sweep(source,a.address,a.limit,a.seconds)
    atomic_json(a.output,result)
    print('PAIRED LOCAL',result['checked_section_count'],result['complete_policy_check'],
          Counter((r['periodic_mod32'],r['least_degree']) for r in result['records']),flush=True)


if __name__=='__main__':
    main()

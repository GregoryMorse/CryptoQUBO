"""Promoted dyadic carry synthesis with certified two-output catalog cells.

The catalog realizes all16 three-input Boolean parity classes modulo affine
functions with two exposed outputs and local maxQ2. Quotient this FINITE
technology alphabet before embedding it on existing physical coordinates.
Cost counts both outputs;no catalog or recurrence claim precedes verification.
"""
from __future__ import annotations

from dataclasses import dataclass,asdict
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank,gate_coefficients
from scripts.search_counted_half_state_merges import contracted_case
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_qubo import qubo_energy
from sat_qubo.shared_inverse_leaf import restrict_coefficients

CATALOG=ROOT/'sat_qubo/data/qubo_zero_aux_vector_cells_unbounded.json'


@dataclass(frozen=True)
class CarryTile:
    kind:str
    inputs:tuple[int,...]
    output_columns:tuple[int,...]
    local_coefficients:tuple[int,...]
    output_words:tuple[int,...]
    catalog_code:int|None=None

    @property
    def cost(self):return len(self.output_columns)

    @property
    def column(self):
        value=0
        for c in self.output_columns:value^=c
        return value


def audit_local_tile(tile):
    if tile.kind=='reused_vector3x2':
        # The fourth bound input is an EXISTING physical output of the
        # original3x2 relation,not a new auxiliary. Audit its original
        # five-port relation on all32 rows before identifying any ports.
        if len(tile.inputs)!=4 or tile.cost!=1 or len(tile.output_words)!=8 or len(tile.local_coefficients)!=16:
            raise ValueError('explicit3x2 relation with one old exposed output required')
        for bits in product((0,1),repeat=5):
            x=sum(b << i for i,b in enumerate(bits[:3]));y=bits[3]+2*bits[4]
            energy=qubo_energy(tile.local_coefficients,bits)
            if energy<0 or (energy==0)!=(y==tile.output_words[x]):
                raise ValueError('reused technology relation failed full integer audit')
        return dict(assignments=32,functional_zero_graph_verified=True,
                    reused_existing_output_count=1,maxQ=max(map(abs,tile.local_coefficients)))
    k=len(tile.inputs);out=tile.cost
    if (k not in (2,3) or out not in (1,2) or len(tile.output_words)!=1 << k or
            len(tile.local_coefficients)!=(k+out)*(k+out+1)//2+1 or
            any(type(v) is not int for v in tile.local_coefficients)):
        raise ValueError('finite explicit deterministic technology cell required')
    for bits in product((0,1),repeat=k+out):
        x=sum(b << i for i,b in enumerate(bits[:k]));y=sum(b << i for i,b in enumerate(bits[k:]))
        energy=qubo_energy(tile.local_coefficients,bits)
        if energy<0 or (energy==0)!=(y==tile.output_words[x]):
            raise ValueError('technology cell failed exhaustive integer graph audit')
    return dict(assignments=1 << (k+out),functional_zero_graph_verified=True,
                maxQ=max(map(abs,tile.local_coefficients)))


@lru_cache(maxsize=2)
def local_parity_templates(path=CATALOG):
    """All16 affine parity classes,recovered from actual integer cells."""
    payload=json.loads(path.read_text());span=BinarySpan((255,*(_column(w >> i & 1 for w in range(8)) for i in range(3))))
    best={}
    for record in payload['records']:
        if record['status']!='sat':continue
        words=tuple(record['output_words_lsb_first']);table=_column((v&1)^((v >> 1)&1) for v in words)
        rem,_=span.reduce(table);q=tuple(record['coefficient_vector']);q=(*q[1:],q[0])
        score=(max(map(abs,q)),sum(bool(v) for v in q),sum(map(abs,q)),record['canonical_code'])
        if rem not in best or score<best[rem][0]:
            cols=tuple(_column(v >> bit & 1 for v in words) for bit in range(2))
            best[rem]=(score,CarryTile('vector3x2',(0,1,2),cols,tuple(q),words,record['canonical_code']))
    if len(best)!=16:raise ValueError('catalog no longer covers all16 local affine parity classes')
    for score,tile in best.values():
        if audit_local_tile(tile)['maxQ']>2:raise ValueError('a local parity template lost its actual maxQ2 certificate')
    return {rem:value[1] for rem,value in best.items()}


def reusable_local_templates():
    """Index labeled,independently audited cells by old/new output truth tables."""
    from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells
    by_old={}
    for cell in unbounded_vector_relation_cells():
        words=cell.output_words
        f0=sum((w&1) << i for i,w in enumerate(words));f1=sum((w >> 1) << i for i,w in enumerate(words))
        native=(*cell.coefficients[1:],cell.coefficients[0]);score=(max(map(abs,native)),cell.nnz,cell.l1_norm)
        previous=by_old.setdefault(f0,{}).get(f1)
        if previous is None or score<previous[0]:by_old[f0][f1]=(score,cell.code,tuple(native),words)
    return by_old


def tile_bank(g,*,reuse_outputs=False):
    direct,physical=direct_gate_bank(g['columns'],g['span']);bank={}
    for rem,signal in direct.items():
        k=len(signal.inputs);local=gate_coefficients(
            type(signal)(signal.name,0,0,signal.kind,tuple(range(k)),(0,)*k),k,k+1)
        words=tuple(int(w.bit_count()==2) if k==2 else int(w.bit_count()>=2) for w in range(1 << k))
        bank[rem]=CarryTile(signal.kind,signal.inputs,(signal.column,),local,words)
    templates=local_parity_templates();mask=(1 << len(g['words']))-1;tested=0;reuse_tested=0
    reusable=reusable_local_templates() if reuse_outputs else {}
    for inputs in combinations(range(len(g['columns'])),3):
        cols=tuple(g['columns'][i] for i in inputs)
        patterns=[]
        for word in range(8):
            value=mask
            for j,c in enumerate(cols):value &= c if word >> j & 1 else c^mask
            patterns.append(value)
        for local_rem,template in templates.items():
            if not local_rem:continue
            out=[]
            for bit in range(2):
                value=0
                for i,w in enumerate(template.output_words):
                    if w >> bit & 1:value|=patterns[i]
                out.append(value)
            parity=out[0]^out[1];rem,_=g['span'].reduce(parity);tested+=1
            if rem and rem not in bank:
                bank[rem]=CarryTile(template.kind,inputs,tuple(out),template.local_coefficients,
                                    template.output_words,template.catalog_code)
        if reuse_outputs:
            live=sum(1 << i for i,pm in enumerate(patterns) if pm)
            for axis,column in enumerate(g['columns']):
                table=0;consistent=True
                for i,pm in enumerate(patterns):
                    if not pm:continue
                    part=pm&column
                    if part==pm:table|=1 << i
                    elif part:consistent=False;break
                if not consistent:continue
                matching=(reusable.get(table,{}) if live==255 else
                          {f1:record for f0,partners in reusable.items() if f0&live==table
                           for f1,record in partners.items()})
                for f1,(score,code,coefficients,words) in matching.items():
                    value=0
                    for i,pm in enumerate(patterns):
                        if f1 >> i & 1:value|=pm
                    rem,_=g['span'].reduce(value);reuse_tested+=1
                    if not rem:continue
                    candidate=CarryTile('reused_vector3x2',(*inputs,axis),(value,),coefficients,words,code)
                    old=bank.get(rem)
                    if old is None or (candidate.cost,*score)<(old.cost,max(map(abs,old.local_coefficients)),
                                                             sum(bool(v) for v in old.local_coefficients),sum(map(abs,old.local_coefficients))):
                        bank[rem]=candidate
    return bank,dict(direct_physical_candidates=physical,vector_physical_candidates=tested,
                     reused_output_candidates=reuse_tested,
                     local_parity_quotient_classes=len(templates),retained_global_cosets=len(bank))


def weighted_sum(target,bank,*,deadline=None):
    """Exhaust1..4 emitted outputs,not simply the number of technology tiles."""
    if not target:return [],dict(status='affine',output_cost=0)
    one={r:t for r,t in bank.items() if t.cost==1};two={r:t for r,t in bank.items() if t.cost==2}
    if target in one:return [one[target]],dict(status='one_output',output_cost=1)
    if target in two:return [two[target]],dict(status='one_vector_tile',output_cost=2)
    for a,ta in one.items():
        b=target^a
        if b in one and b!=a:return [ta,one[b]],dict(status='two_scalar_tiles',output_cost=2)
    for a,ta in one.items():
        b=target^a
        if b in two:return [ta,two[b]],dict(status='scalar_and_vector',output_cost=3)
    incumbent=None
    for a,ta in two.items():
        b=target^a
        if b in two and b!=a:incumbent=[ta,two[b]];break
    items=list(one.items());examined=0
    for i,(a,ta) in enumerate(items):
        for b,tb in items[i+1:]:
            examined+=1
            if examined%1024==0 and deadline is not None and time.monotonic()>=deadline:
                return incumbent,dict(status='deadline_with_cost4_incumbent' if incumbent else 'deadline',
                                      examined=examined,output_cost=4 if incumbent else None)
            c=target^a^b
            if c in one and c not in (a,b):
                return [ta,tb,one[c]],dict(status='three_scalar_tiles',output_cost=3,examined=examined)
            if incumbent is None and c in two:incumbent=[ta,tb,two[c]]
    if incumbent is not None:return incumbent,dict(status='verified_cost4_sum',output_cost=4,examined=examined)
    # The all-scalar four-output grammar is replayed too;do not rely on a
    # previous report's scope or assume this is the identical parent chart.
    pairs={}
    for i,(a,ta) in enumerate(items):
        for j in range(i+1,len(items)):
            examined+=1
            if examined%1024==0 and deadline is not None and time.monotonic()>=deadline:
                return None,dict(status='deadline',examined=examined)
            val=a^items[j][0];old=pairs.get(target^val)
            if old is not None and len({i,j,*old})==4:
                return [ta,items[j][1],items[old[0]][1],items[old[1]][1]],dict(status='four_scalar_tiles',output_cost=4)
            if val not in pairs:
                if len(pairs)>=1500000:return None,dict(status='pair_memory_guard')
                pairs[val]=(i,j)
    return None,dict(status='no_match_in_complete_cost4_grammar',global_leaf_UNSAT=False,examined=examined)


def compile_core(g,tiles):
    n=g['old_width'];cost=sum(t.cost for t in tiles);width=n+1+cost;m=g['parent_modulus'];base=g['base']
    remainder=g['carry'];columns=[]
    for tile in tiles:
        audit_local_tile(tile);remainder^=tile.column;columns.extend(tile.output_columns)
    residual,mask=g['span'].reduce(remainder)
    if residual:raise ValueError('technology tiles do not close the carry coset')
    phase=tuple(mask >> i & 1 for i in range(n+2))
    parent=restrict_coefficients(tuple(base['seed']),tuple((i,0,1) for i in range(n)),width)
    polys=[];cursor=n+1
    for tile in tiles:
        ports=(*tile.inputs,*range(cursor,cursor+tile.cost));cursor+=tile.cost
        polys.append(restrict_coefficients(tile.local_coefficients,tuple((i,0,1) for i in ports),width))
    q=tuple(sum(v) for v in zip(parent,*polys)) if polys else parent
    left=tuple((a+m*d)%(2*m) for a,d in zip((*base['left_weights'],-g['unit']),phase[1:]))+(m,)*cost
    right=(*base['right_weights'],g['unit'])+(0,)*cost
    child=dict(modulus=2*m,width=width,left_offset=(base['left_offset']+m*phase[0])%(2*m),
               right_offset=base['right_offset'],left_weights=left,right_weights=right,seed=q,
               lift_phase=phase,parent_polynomial_component=parent,cell_polynomial_components=polys)
    chosen=[]
    for row,w in enumerate(g['words']):
        word=w+sum((c >> row & 1) << (n+1+i) for i,c in enumerate(columns));chosen.append(word)
        bits=tuple(word >> i & 1 for i in range(width))
        x=child['left_offset']+sum(a*b for a,b in zip(left,bits));y=child['right_offset']+sum(a*b for a,b in zip(right,bits))
        if x*y%(2*m)!=1 or qubo_energy(q,bits):raise AssertionError('compiled zero/carry identity failed')
    child['selected']=tuple(sorted(chosen))
    if any(not a and not b for a,b in zip(left,right)):raise AssertionError('hidden auxiliary in emitted decoder')
    return child


def run(source_report,output,*,seconds=90,reuse_outputs=False):
    if not 1<=seconds<=150:raise ValueError('finite vector-carry experiment required')
    started=time.monotonic();saved=json.loads(source_report.read_text());base=contracted_case(source=saved['source'])
    g=promoted_geometry(base);bank,stats=tile_bank(g,reuse_outputs=reuse_outputs);target,_=g['span'].reduce(g['carry'])
    quadratic_span=BinarySpan(tuple(r for r,t in bank.items() if t.kind in ('and','majority')))
    one_output_span=BinarySpan(tuple(r for r,t in bank.items() if t.cost==1))
    cubic_span=BinarySpan(tuple(bank))
    tiles,decision=weighted_sum(target,bank,deadline=started+seconds)
    result=dict(format='cryptoqubo.promoted-orbit-vector-carry.v1',source=saved['source'],
                parent_modulus=4096,modulus=8192,alphabet=stats,decision=decision,
                existing_output_reuse_enabled=reuse_outputs,
                target_in_direct_quadratic_span=not quadratic_span.reduce(target)[0],
                target_in_one_new_output_span=not one_output_span.reduce(target)[0],
                target_in_vector_cubic_span=not cubic_span.reduce(target)[0],
                status='finite_carry_identity' if tiles is not None else 'no_constructed_lift',
                solver_invoked=False,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
                global_leaf_UNSAT_claimed=False)
    if tiles is not None:
        child=compile_core(g,tiles)
        result.update(tiles=[asdict(t) for t in tiles],compiled_core=child,
                      proposed_disjoint_variables=8+sum(bool(w) for w in child['left_weights'])+sum(bool(w) for w in child['right_weights']),
                      emitted_output_bits=sum(t.cost for t in tiles),max_core_coefficient=max(map(abs,child['seed'])))
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('status','alphabet','decision','target_in_direct_quadratic_span','target_in_vector_cubic_span','proposed_disjoint_variables','max_core_coefficient','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--reuse-outputs',action='store_true')
    a=p.parse_args();run(a.source_report,a.output,seconds=a.seconds,reuse_outputs=a.reuse_outputs)

"""Rewrite carry PARITY modulo existing affine parent coordinates.

All newly added carry digits have the same top dyadic radix weight. Their
XOR is therefore absorbed by the modular decoder:no XOR output gadget is
needed. Search whole subsets of the old carry outputs for affine phases,
one AND of existing Boolean-affine roots,or two such ANDs. A hit is only a
truth identity until native positivity,COPY/decoder and unit coverage are
independently compiled and verified.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def bit_column(values):
    return int.from_bytes(np.packbits(np.asarray(values,dtype=np.uint8),bitorder='little').tobytes(),'little')


class Quotient:
    def __init__(self,columns):
        self.columns=tuple(columns);span=BinarySpan(self.columns)
        self.rows=[(1<<pivot,*span.basis[pivot])for pivot in sorted(span.basis,reverse=True)]
    def reduce(self,word):
        witness=0
        for pivot,row,mask in self.rows:
            if word&pivot:word^=row;witness^=mask
        return word,witness


def search(A,old,forms,*,seconds=90):
    started=time.monotonic();deadline=started+seconds;rows=len(A);columns=[bit_column(A[:,i])for i in range(A.shape[1])];space=Quotient(columns)
    truth=[bit_column(old[:,i])for i in range(old.shape[1])];classes={};subsets={};linear=[]
    for subset in range(1,1<<len(truth)):
        value=0
        for i,v in enumerate(truth):
            if subset>>i&1:value^=v
        residual,phase=space.reduce(value);subsets[subset]=(value,residual)
        if not residual:linear.append(dict(removed_outputs=[i for i in range(len(truth))if subset>>i&1],phase_mask=phase,products=[]))
        classes.setdefault(residual,[]).append(subset)
    bank=[];seen=set()
    for form in forms:
        values=A@np.asarray(form,dtype=np.int64)
        if np.any((values!=0)&(values!=1)):raise ValueError('input root not Boolean on the complete parent care')
        if np.all(values==values[0]):continue
        form=list(map(int,form))
        if values[0]:form=[1-form[0],*(-v for v in form[1:])];values=1-values
        word=bit_column(values)
        if word in seen:continue
        seen.add(word);bank.append(dict(form=form,truth=word,cost=sum(map(abs,form))))
    bank.sort(key=lambda f:(f['cost'],sum(v!=0 for v in f['form']),f['form']))
    products={};matches={};tested=0;complete=True
    for i,j in combinations(range(len(bank)),2):
        if tested%1024==0 and time.monotonic()>=deadline:complete=False;break
        value=bank[i]['truth']&bank[j]['truth'];residual,_=space.reduce(value);tested+=1
        quality=(bank[i]['cost']+bank[j]['cost'],i,j)
        if residual not in products or quality<products[residual][0]:products[residual]=(quality,(i,j),value)
        if residual in classes:
            for subset in classes[residual]:
                if subset.bit_count()<2:continue
                if subset not in matches or quality<matches[subset][0]:matches[subset]=(quality,[(i,j)],value)
    one=[]
    def certificate(subset,pairs,value):
        rem,phase=space.reduce(subsets[subset][0]^value)
        if rem:raise ValueError('candidate product parity has a nonzero quotient')
        check=0
        for i,column in enumerate(columns):
            if phase>>i&1:check^=column
        if check!=(subsets[subset][0]^value):raise ValueError('exact parent affine phase witness failed replay')
        return dict(removed_outputs=[i for i in range(len(truth))if subset>>i&1],phase_mask=phase,
                    products=[dict(left_form=bank[i]['form'],right_form=bank[j]['form'])for i,j in pairs],
                    remaining_carry_states=len(truth)-subset.bit_count()+len(pairs),all_parent_rows_identity_checked=rows)
    for subset,(_,pairs,value)in matches.items():one.append(certificate(subset,pairs,value))
    two=[];two_complete=True
    # Prefer whole-carry replacement,then the largest removable subsets.
    for subset in sorted(subsets,key=lambda s:(-s.bit_count(),s)):
        if subset.bit_count()<3:continue
        if time.monotonic()>=deadline:two_complete=False;break
        target=subsets[subset][1];best=None
        for index,(residual,(quality,pair,value))in enumerate(products.items()):
            if index%4096==0 and time.monotonic()>=deadline:two_complete=False;break
            other=products.get(target^residual)
            if other is None:continue
            score=(quality[0]+other[0][0],pair,other[1])
            if best is None or score<best[0]:best=(score,[pair,other[1]],value^other[2])
        if best is not None:two.append(certificate(subset,best[1],best[2]))
        if not two_complete:break
    result=dict(status='carry_parity_product_dictionary_search_complete'if complete and two_complete else'bounded_carry_product_search_NOT_infeasibility',
                parent_rows=rows,parent_columns=len(columns),parent_GF2_rank=len(space.rows),old_carry_states=len(truth),
                Boolean_affine_root_features=len(bank),product_pairs_tested=tested,product_dictionary_complete=complete,
                distinct_product_quotient_classes=len(products),two_product_subset_scan_complete=two_complete,
                affine_only_rewrites=linear,one_product_rewrites=one,two_product_rewrites=two,
                no_global_modular_leaf_or_uniform_recurrence_proved=True,seconds=time.monotonic()-started)
    allmatches=[*linear,*one,*two]
    if allmatches:
        for c in linear:c['remaining_carry_states']=len(truth)-len(c['removed_outputs'])
        result['best_rewrite']=min(allmatches,key=lambda c:(c['remaining_carry_states'],len(c['products']),sum(sum(map(abs,p['left_form']))+sum(map(abs,p['right_form']))for p in c['products'])))
    return result


def run(source,roots,output,seconds=90):
    if output.exists()or not 1<=seconds<=150:raise ValueError('fresh bounded carry-product scan required')
    bank=json.loads(roots.read_text())
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];meta=json.loads(str(f['metadata']))
    if bank['source_problem_sha256']!=meta['problem_sha256']:raise ValueError('root dictionary and parent care differ')
    result=search(A,old,bank['root_coefficients'],seconds=seconds)
    result.update(format='cryptoqubo.carry-parity-parent-quotient-products.v1',source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
                  public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(result['status'],'product classes',result['distinct_product_quotient_classes'],'one-product',len(result['one_product_rewrites']),'two-product',len(result['two_product_rewrites']),'best',result.get('best_rewrite',{}).get('remaining_carry_states'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--roots',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90);a=p.parse_args();run(a.source,a.roots,a.output,a.seconds)

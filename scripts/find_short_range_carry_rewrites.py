"""Search small grammar extensions of known0..3integer count coordinates.

Each accepted T is affine and lies in[0,3]on the complete parent zero set.
The new digit floor(T/2) is exposed by one globally nonnegative adjacent
root penalty. Its carry parity may replace an entire subset of old carry
digits,up to a parent-input parity absorbed by the top radix weights.
This is an exact finite identity search,not a uniform or globally optimal
coordinate enumeration.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.find_carry_product_quotients import Quotient,bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json


def search(A,old,teachers,root_forms,seconds=45):
    started=time.monotonic();columns=[bit_column(A[:,j])for j in range(A.shape[1])];space=Quotient(columns);counts=A@teachers.T
    if np.any((counts<0)|(counts>3))or not np.array_equal(counts//2,old):raise ValueError('complete published count graph differs')
    targets={};values={};linear=[]
    for subset in range(1,1<<old.shape[1]):
        target=np.bitwise_xor.reduce(old[:,[i for i in range(old.shape[1])if subset>>i&1]],axis=1);word=bit_column(target);rem,phase=space.reduce(word);values[subset]=word
        if not rem:linear.append(dict(removed_outputs=[i for i in range(old.shape[1])if subset>>i&1],phase_mask=phase,remaining_carry_states=old.shape[1]-subset.bit_count(),new_count_states=0))
        if subset.bit_count()>=2:targets.setdefault(rem,[]).append(subset)
    roots=[]
    for form in root_forms:
        image=A@np.asarray(form,dtype=np.int64)
        if np.any((image!=0)&(image!=1)):raise ValueError('parent root not Boolean')
        if np.any(image!=image[0]):roots.append((np.asarray(form,dtype=np.int64),image))
    seen=set();matches={};statistics=dict(proposals=0,range_rejected=0,distinct_short_range_forms=0)
    def consider(form,image,origin):
        statistics['proposals']+=1;low=int(np.min(image));high=int(np.max(image))
        if high-low>3:statistics['range_rejected']+=1;return
        form=form.copy();form[0]-=low;image=image-low;key=tuple(map(int,form))
        if key in seen:return
        seen.add(key);statistics['distinct_short_range_forms']+=1;word=bit_column(image//2);rem,_=space.reduce(word)
        for subset in targets.get(rem,[]):
            residual,phase=space.reduce(values[subset]^word)
            if residual:raise ValueError('short-range carry phase identity differs')
            q=adjacent_root_penalty(int(form[0]),(*map(int,form[1:]),-2));score=(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)))
            if subset not in matches or score<tuple(matches[subset]['cell_score']):
                if np.any(A@form!=image):raise ValueError('integer affine count form does not reproduce source values')
                matches[subset]=dict(removed_outputs=[i for i in range(old.shape[1])if subset>>i&1],phase_mask=phase,count_form=list(map(int,form)),
                    remaining_carry_states=old.shape[1]-subset.bit_count()+1,new_count_states=1,cell_score=score,origin=origin,
                    all_parent_rows_identity_checked=len(A),count_value_min=int(np.min(image)),count_value_max=int(np.max(image)))
    complete=True
    for i,teacher in enumerate(teachers):
        for j,(root,image)in enumerate(roots):
            if time.monotonic()-started>=seconds:complete=False;break
            for sign in(1,-1):consider(teacher+sign*root,counts[:,i]+sign*image,dict(kind='known_count_plus_or_minus_Boolean_root',count=i,root=j,sign=sign))
        if not complete:break
    if complete:
        for i,j in combinations(range(len(teachers)),2):
            for sign in(1,-1):consider(teachers[i]+sign*teachers[j],counts[:,i]+sign*counts[:,j],dict(kind='two_known_counts',counts=[i,j],sign=sign))
    candidates=[*linear,*matches.values()]
    result=dict(status='short_range_parent_grammar_complete'if complete else'bounded_short_range_grammar_NOT_infeasibility',
         parent_rows=len(A),Boolean_root_features=len(roots),old_count_states=old.shape[1],statistics=statistics,
         affine_eliminations=linear,count_rewrites=list(matches.values()),grammar_scope='One known count plus/minus one Boolean-affine root,or two known counts;NOT all integer count coordinates.',
         native_modular_compilation_NOT_done=True,seconds=time.monotonic()-started)
    if candidates:result['best_rewrite']=min(candidates,key=lambda c:(c['remaining_carry_states'],c.get('cell_score',[0,0,0])))
    return result


def run(source,roots,output,seconds=45):
    if output.exists():raise ValueError('fresh short-range grammar output required')
    bank=json.loads(roots.read_text())
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teachers=f['teacher_forms'];meta=json.loads(str(f['metadata']))
    if bank['source_problem_sha256']!=meta['problem_sha256']:raise ValueError('parent root dictionary source changed')
    result=search(A,old,teachers,bank['root_coefficients'],seconds)
    result.update(format='cryptoqubo.short-range-carry-coordinate-grammar.v1',source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
                  public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(result['status'],'forms',result['statistics']['distinct_short_range_forms'],'rewrites',len(result['count_rewrites']),'best states',result.get('best_rewrite',{}).get('remaining_carry_states'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--roots',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=45);a=p.parse_args();run(a.source,a.roots,a.output,a.seconds)

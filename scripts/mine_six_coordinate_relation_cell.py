"""Mine a certified six-literal relation cell against an actual wrong word.

If a wrong word differs from a teacher in only one axis, any separating
literal cell must contain that axis. Enumerate its five-coordinate contexts
by sharing bitset partitions. Projection pattern counts only increase, so
branches exceeding the selected cells' maximum zero-set size are pruned.
Lookup checks ALL teacher patterns,not a sampled subset or one witness.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.small_cut_facets import compatible_facet_indices
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def find_cell(words,width,bad_word,forced_axis,Q,Z,*,deadline=None,maximum_queries=10000,maximum_zeroes=None):
    words=tuple(words);N=len(words);universe=(1<<N)-1
    if not 6<=width<=48 or not 0<=forced_axis<width or bad_word^(1<<forced_axis)not in set(words):
        raise ValueError('actual one-bit teacher neighbor required for exhaustive forced-axis reduction')
    if bad_word in set(words):raise ValueError('wrong word must not be a teacher')
    columns=[sum((w>>axis&1)<<i for i,w in enumerate(words))for axis in range(width)]
    zeros=[universe^column for column in columns];max_zeroes=maximum_zeroes if maximum_zeroes is not None else max(int(v).bit_count()for v in Z)
    counters=dict(nodes=0,pattern_count_prunes=0,leaf_subsets=0,bad_pattern_seen=0,facet_queries=0,cache_hits=0)
    cache={};witness=None;complete=True;others=[i for i in range(width)if i!=forced_axis]
    first=columns[forced_axis];parts=tuple((mask,p)for mask,p in((universe^first,0),(first,1))if mask)
    def visit(axes,parts,start):
        nonlocal witness,complete
        counters['nodes']+=1
        if witness is not None:return
        if(deadline is not None and time.monotonic()>=deadline)or counters['facet_queries']>=maximum_queries:complete=False;return
        if len(parts)>max_zeroes:counters['pattern_count_prunes']+=1;return
        if len(axes)==6:
            counters['leaf_subsets']+=1;mask=sum(1<<p for _,p in parts);bad=sum((bad_word>>axis&1)<<j for j,axis in enumerate(axes))
            if mask>>bad&1:counters['bad_pattern_seen']+=1;return
            key=(mask,bad)
            if key in cache:counters['cache_hits']+=1;matches=cache[key]
            else:matches=compatible_facet_indices(Z,mask,bad);cache[key]=matches;counters['facet_queries']+=1
            if len(matches):
                index=min(map(int,matches),key=lambda i:(max(map(abs,Q[i])),np.count_nonzero(Q[i]),sum(map(abs,Q[i]))))
                witness=dict(axes=axes,catalog_index=index,teacher_pattern_mask=mask,bad_pattern=bad,
                    coefficients=list(map(int,Q[index])),local_quality=[int(np.max(np.abs(Q[index]))),int(np.count_nonzero(Q[index])),int(np.sum(np.abs(Q[index])))])
            return
        needed=6-len(axes)
        for j in range(start,len(others)-needed+1):
            axis=others[j];new=[];bit=1<<len(axes)
            for rows,p in parts:
                lo=rows&zeros[axis];hi=rows&columns[axis]
                if lo:new.append((lo,p))
                if hi:new.append((hi,p|bit))
                if len(new)>max_zeroes:break
            visit((*axes,axis),tuple(new),j+1)
            if witness is not None or not complete:return
    visit((forced_axis,),parts,0)
    return dict(witness=witness,complete=complete and witness is None,counters=counters,maximum_selected_zero_set_size=max_zeroes)


def verify_witness(words,width,bad_word,witness):
    axes=witness['axes'];q=witness['coefficients']
    if len(axes)!=6 or len(set(axes))!=6 or any(type(a)is not int or not 0<=a<width for a in axes)or any(type(v)is not int for v in q):
        raise ValueError('six actual literal axes and exact integer polynomial required')
    _,F=features(range(64),6);energy=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    patterns=[sum((w>>axis&1)<<j for j,axis in enumerate(axes))for w in words];bad=sum((bad_word>>axis&1)<<j for j,axis in enumerate(axes))
    if np.min(energy)<0 or any(energy[p]for p in patterns)or energy[bad]<1:raise ValueError('full64cube/teacher/wrong-word cell audit failed')
    return dict(all64local_assignments_nonnegative=True,all_actual_teacher_rows_zero=True,wrong_word_energy=int(energy[bad]))


def run(source,index,catalog,wrong_word,forced_axis,output,*,seconds=60,nonroot_only=False):
    started=time.monotonic();data=json.loads(source.read_text());_,teacher,target=care_geometry(data,index);width=data['inputs']+data['outputs']
    prefix=wrong_word&((1<<data['inputs'])-1)
    if prefix not in target or (wrong_word>>data['inputs']).bit_count()%2==target[prefix]:raise ValueError('actual wrong-parity care word required')
    metadata=json.loads(catalog.with_suffix('.json').read_text())
    if metadata['artifact_sha256']!=hashlib.sha256(catalog.read_bytes()).hexdigest():raise ValueError('verified facet artifact changed')
    arrays=np.load(catalog,allow_pickle=False);Q=arrays['coefficients'];Z=arrays['zero_masks'];families=arrays['families'];indices=np.arange(len(Q))
    if nonroot_only:
        classified=json.loads(catalog.with_name('nonroot_family_certificate.json').read_text())
        if classified['source_sha256']!=metadata['source_sha256']:raise ValueError('bound exact nonroot classification required')
        allowed=np.isin(families,classified['proved_outside_adjacent_root_cone_families']);indices=indices[allowed];Q=Q[allowed];Z=Z[allowed]
    result=find_cell(sorted(teacher),width,wrong_word,forced_axis,Q,Z,deadline=started+seconds,maximum_zeroes=21 if nonroot_only else None)
    report=dict(format='cryptoqubo.six-literal-cell-wrong-word-mining.v1',status='bounded_scan_no_witness_NOT_general_QUBO_infeasibility',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,catalog_sha256=metadata['artifact_sha256'],wrong_word=wrong_word,
        forced_axis=forced_axis,nonroot_family_filter=nonroot_only,search=result,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if result['witness']:
        witness=result['witness'];selected=int(indices[witness['catalog_index']]);witness['catalog_index']=selected;witness['published_family']=int(families[selected])
        report.update(status='verified_new_global_six_literal_cell_NOT_complete_leaf',independent_replay=verify_witness(sorted(teacher),width,wrong_word,witness))
    elif result['complete']:report['status']='exact_no_selected_six_literal_facet_excludes_this_wrong_word'
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print({k:report[k]for k in('status','case_index','seconds')},flush=True);print(result['counters'],flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,required=True);p.add_argument('--wrong-word',type=int,required=True);p.add_argument('--forced-axis',type=int,required=True)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--nonroot-only',action='store_true');a=p.parse_args()
    if not 5<=a.seconds<=90:raise ValueError('bounded cell scan required')
    run(a.source,a.case_index,a.catalog,a.wrong_word,a.forced_axis,a.output,seconds=a.seconds,nonroot_only=a.nonroot_only)

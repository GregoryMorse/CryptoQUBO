"""Beam-search6..8coordinate cells over EXISTING Boolean-affine coordinates.

The five context functions come from a source-bound verified455root pool;
the final output is the sixth coordinate. Positive matches are extended
to all integer coordinate values before substitution into native bits.
No new variables,unchecked off-parent positivity,or fixed parent multiplier
are hidden. A beam miss is only a restricted search result,not infeasibility.
"""
from pathlib import Path
import argparse,hashlib,heapq,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.small_cut_facets import compatible_facet_indices
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,index,pool,catalog,wrong_word,output,*,seconds=60,beam_width=96,arity=6,maximum_patterns=None):
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record,teacher,target=care_geometry(data,index);saved=json.loads(pool.read_text())
    digest=hashlib.sha256(source.read_bytes()).hexdigest()
    if saved['source_sha256']!=digest or saved['case_index']!=index or data['inputs']!=33 or data['outputs']!=7:
        raise ValueError('actual source-bound455prefix root pool required')
    prefix=saved['prefix_words'];N=len(prefix);universe=(1<<N)-1;width=40;mask=(1<<39)-1
    if wrong_word^(1<<39)not in teacher or wrong_word in teacher:raise ValueError('actual final-bit wrong neighbor required')
    bad_index=prefix.index(wrong_word&mask);Z=saved['target_output_column'];zbad=wrong_word>>39&1
    opposite=Z if zbad else universe^Z;roots=[]
    for i,(column,(c,row))in enumerate(saved['root_functions']):
        if column in(0,universe):continue
        if column>>bad_index&1:column^=universe;c,row=1-c,tuple(-a for a in row)
        if any(c+sum(a*(w>>j&1)for j,a in enumerate(row))!=(column>>k&1)for k,w in enumerate(prefix)):
            raise ValueError('every proposed existing affine root must be Boolean on complete care')
        form=(c,(*row,0));cost=sum(abs(a)for a in(c,*row))
        roots.append((column,form,i,cost))
    roots.sort(key=lambda r:(-(r[0]&opposite).bit_count(),r[3],r[2]))
    metadata=json.loads(catalog.with_suffix('.json').read_text());classification=json.loads(catalog.with_name('nonroot_family_certificate.json').read_text())
    if hashlib.sha256(catalog.read_bytes()).hexdigest()!=metadata['artifact_sha256']or classification['source_sha256']!=metadata['source_sha256']:
        raise ValueError('bound verified facet cache and nonroot classification required')
    arrays=np.load(catalog,allow_pickle=False);select=np.flatnonzero(np.isin(arrays['families'],classification['proved_outside_adjacent_root_cone_families']))
    Q=arrays['coefficients'][select];zeroes=arrays['zero_masks'][select];parts=tuple((rows,p)for rows,p in((universe^Z,0),(Z,1))if rows)
    # Each state:(score,chosen root IDs,teacher partition,covered opposite rows).
    beam=[((opposite.bit_count(),2,0,()),(),parts,0)];stats=dict(candidates=0,pattern_prunes=0,facet_queries=0);witness=None;trace=[]
    maximum_patterns=({6:21,7:127,8:255}[arity]if maximum_patterns is None else maximum_patterns);local_oracle=None;local_env=None
    if arity>6:
        import gurobipy as gp
        from scripts.local_boolean_cell_oracle import LocalBooleanCellOracle
        local_env=gp.Env(empty=True);local_env.setParam('OutputFlag',0);local_env.setParam('ThreadLimit',1);local_env.start()
        local_oracle=LocalBooleanCellOracle(arity,local_env)
    for depth in range(arity-1):
        def expand():
            nonlocal witness
            for _,chosen,parts,covered in beam:
                start=chosen[-1]+1 if chosen else 0
                for i in range(start,len(roots)):
                    if time.monotonic()>=deadline:return
                    column,_,_,cost=roots[i];new=[];bit=1<<(depth+1);stats['candidates']+=1
                    for rows,p in parts:
                        lo=rows&(universe^column);hi=rows&column
                        if lo:new.append((lo,p))
                        if hi:new.append((hi,p|bit))
                        if len(new)>maximum_patterns:break
                    if len(new)>maximum_patterns:stats['pattern_prunes']+=1;continue
                    ids=(*chosen,i);union=covered|column;missing=(opposite&~union).bit_count();quality=sum(roots[j][3]for j in ids)
                    if depth==arity-2 and missing==0:
                        teacher_mask=sum(1<<p for _,p in new);stats['facet_queries']+=1
                        if arity==6:
                            matches=compatible_facet_indices(zeroes,teacher_mask,zbad)
                            if len(matches):
                                k=min(map(int,matches),key=lambda k:(np.max(np.abs(Q[k])),np.count_nonzero(Q[k]),np.sum(np.abs(Q[k]))))
                                witness=dict(chosen=ids,local_coefficients=list(map(int,Q[k])),catalog_index=int(select[k]),teacher_pattern_mask=teacher_mask)
                                return
                        else:
                            cell=local_oracle.solve(teacher_mask,zbad,seconds=max(.05,min(1,deadline-time.monotonic())))
                            if cell is not None:
                                witness=dict(chosen=ids,local_coefficients=cell['coefficients'],teacher_pattern_mask=teacher_mask,
                                    exact_local_oracle_verification=cell['verification'])
                                return
                    yield((missing,len(new),quality,ids),ids,tuple(new),union)
        beam=heapq.nsmallest(beam_width,expand(),key=lambda state:state[0])
        trace.append(dict(context_roots=depth+1,beam_states=len(beam),best_score=None if not beam else beam[0][0][:3],seconds=time.monotonic()-started))
        if witness or not beam or time.monotonic()>=deadline:break
    if local_env is not None:local_env.dispose()
    report=dict(format='cryptoqubo.affine-chart-integer-safe-relation-cell.v1',status='bounded_affine_chart_beam_no_cell_NOT_infeasibility',
        source_sha256=digest,case_index=index,pool_sha256=hashlib.sha256(pool.read_bytes()).hexdigest(),catalog_sha256=metadata['artifact_sha256'],
        wrong_word=wrong_word,root_pool=len(roots),beam_width=beam_width,stats=stats,trace=trace,
        local_arity=arity,maximum_projection_patterns=maximum_patterns,
        local_oracle_calls=0 if local_oracle is None else local_oracle.calls,
        local_oracle_status_counts={}if local_oracle is None else dict(local_oracle.status_counts),
        numeric_local_points=0 if local_oracle is None else local_oracle.numeric_feasible,
        unrecovered_numeric_local_points=[]if local_oracle is None else local_oracle.unrecovered_points,
        new_variables=0,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if witness:
        forms=[(0,tuple(int(j==39)for j in range(width))),*(roots[i][1]for i in witness['chosen'])]
        q,weights=extend_on_affine_forms(witness['local_coefficients'],forms)
        identity=verify_integer_safe_substitution(witness['local_coefficients'],forms,q,weights)
        oracle=CareOutputOracle(data,index);E=oracle.energies(q,integer=True)
        if np.min(E)<0 or any(E[i,c]for i,c in enumerate(record['output_codes'])):raise ValueError('integer-safe cell failed full native care/output audit')
        row=data['input_words'].index(wrong_word&((1<<33)-1));code=wrong_word>>33
        if E[row,code]<1:raise ValueError('new cell did not exclude the targeted wrong word')
        covered=[i for i,c in enumerate(record['output_codes'])if E[i,c^(1<<6)]>0]
        report.update(status='verified_integer_safe_affine_relation_cell_NOT_complete_leaf',witness=witness,affine_forms=forms,
            domain_extension_weights=weights,integer_cell=dict(coefficients=q,maxQ=max(map(abs,q)),NNZ=sum(bool(a)for a in q),L1=sum(map(abs,q))),
            covered_last_flip_rows=covered,wrong_word_energy=int(E[row,code]),all262144care_output_energies_nonnegative=True,
            global_integer_safe_extension_proved=True,parent_uniform_multiplier=1,all_teacher_words_exact_zero=True)
        report['independent_coefficient_identity']=identity
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print({k:report[k]for k in('status','root_pool','stats','seconds')},flush=True)
    if witness:print(dict(cell_metrics=report['integer_cell']|dict(coefficients='omitted'),coverage=len(report['covered_last_flip_rows'])),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','pool','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,required=True);p.add_argument('--wrong-word',type=int,required=True);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--beam-width',type=int,default=96);p.add_argument('--arity',type=int,choices=(6,7,8),default=6)
    p.add_argument('--maximum-patterns',type=int);a=p.parse_args()
    if not 5<=a.seconds<=90 or not 16<=a.beam_width<=256:raise ValueError('bounded affine chart beam required')
    if a.maximum_patterns is not None and not 1<=a.maximum_patterns<1<<a.arity:raise ValueError('bounded projection pattern count required')
    run(a.source,a.case_index,a.pool,a.catalog,a.wrong_word,a.output,seconds=a.seconds,beam_width=a.beam_width,arity=a.arity,maximum_patterns=a.maximum_patterns)

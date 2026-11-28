"""Mine solver-free single-output cells conditioned on certified parent relations.

Each window uses the three inputs and existing output of a parent majority,
plus one further existing Boolean-affine root. Enumerate ALL116764 published
six-coordinate facets,without a coefficient cap. A facet is a deterministic
new coordinate only if every actually observed five-input pattern has exactly
one zero output. No unobserved input pattern is assumed required.

Pack those output functions into exact GF2 columns,modulo physical affine
phases. Look for one/two new coordinates replacing subsets of the eight known
carry outputs. Each chosen coordinate costs ONE counted radix output and has
a globally nonnegative integer-safe polynomial. This finite lookup is not an
all-width theorem,and a candidate still needs complete modular compilation.
"""
from pathlib import Path
from itertools import combinations
from collections import Counter
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_sparse_care_relation_atoms import load_atlas,hydrate,compile_solution
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def bit_column(values):return int.from_bytes(np.packbits(np.asarray(values,dtype=np.uint8),bitorder='little').tobytes(),'little')


def run(source,parent_carry,atlas_path,output,*,seconds=90,facet_sums=False,maximum_new_cells=2,
        parent_remainders=False,root_closure_limit=0,emit_bank=False,preferred_nonroot_pairs=False):
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());old=json.loads(parent_carry.read_text())
    if data['inputs']!=33 or data['source_parent_carry_sha256']!=hashlib.sha256(parent_carry.read_bytes()).hexdigest():
        raise ValueError('source-bound actual six-output parent carry required')
    if data['atlas_sha256']!=hashlib.sha256(atlas_path.read_bytes()).hexdigest():raise ValueError('published atlas changed')
    words=data['input_words'];n=data['inputs'];N=len(words);B=np.asarray([[(w>>j)&1 for j in range(n)]for w in words],dtype=np.int64)
    if N!=2048 or len(old['cells'])!=6:raise ValueError('complete current parent care and six actual parent cells required')
    affine=BinarySpan(((1<<N)-1,*(bit_column(B[:,j])for j in range(n))))
    carry=bit_column(data['carry_bits']);target=affine.reduce(carry)[0]
    atlas=load_atlas(atlas_path);Q=atlas['coefficients'];families=atlas['families'];zeros=atlas['zero_masks']
    A=zeros&np.uint64((1<<32)-1);C=zeros>>np.uint64(32)
    quality=[(int(np.max(np.abs(q))),int(np.count_nonzero(q)),int(np.sum(np.abs(q))),i)for i,q in enumerate(Q)]
    roots=[];root_ids={};root_values=[];root_columns=[];root_rules=Counter()
    def root(c,row):
        row=tuple(row)+(0,)*(n-len(row))
        if len(row)!=n:raise ValueError('old-input integer affine root only')
        values=c+B@np.asarray(row,dtype=np.int64)
        if np.any((values!=0)&(values!=1)):raise ValueError('proposed old root is not Boolean on complete parent care')
        if values[0]:c=1-c;row=tuple(-a for a in row);values=1-values
        key=bit_column(values)
        if key not in root_ids:
            root_ids[key]=len(roots);roots.append((int(c),row));root_values.append(values.astype(np.uint8));root_columns.append(key)
        return root_ids[key]
    for j in range(n):root(0,tuple(int(i==j)for i in range(n)))
    for group in data['feature_groups']:
        for c,row in group['forms']:root(c,row)
    centers=[]
    for j,cell in enumerate(old['cells']):
        if cell['kind']!='majority'or len(cell['forms'])!=3:raise ValueError('actual majority parent relation required')
        forms=[(c,tuple(row)+(0,)*(n-len(row)))for c,row in cell['forms']]
        expected=(sum(c+B@np.asarray(row,dtype=np.int64)for c,row in forms)>=2).astype(np.uint8)
        if not np.array_equal(expected,B[:,26+j]):raise ValueError('native parent majority output did not replay')
        centers.append(tuple(root(c,row)for c,row in forms)+(root(0,tuple(int(i==26+j)for i in range(n))),))
        if parent_remainders:
            row=[sum(values[i]for _,values in forms)for i in range(n)];row[26+j]-=2
            before=len(roots);root(sum(c for c,_ in forms),row);root_rules['parent_majority_remainder']+=len(roots)-before
    root_closure_saturated=False
    if root_closure_limit:
        for _round in range(10):
            before=len(roots);count=len(roots)
            def offer(expected,terms,kind):
                if not expected or expected in root_ids or len(roots)>=root_closure_limit:return
                c=sum(scale*roots[j][0]for scale,j in terms);row=tuple(sum(scale*roots[j][1][i]for scale,j in terms)for i in range(n))
                index=root(c,row)
                if root_columns[index]!=expected:raise ValueError('Boolean affine closure identity failed exact replay')
                root_rules[kind]+=1
            for i in range(count):
                for j in range(i):
                    a,b=root_columns[i],root_columns[j]
                    if not a&b:offer(a|b,((1,i),(1,j)),'disjoint_union')
                    if not b&~a:offer(a^b,((1,i),(-1,j)),'nested_difference')
                    if not a&~b:offer(a^b,((1,j),(-1,i)),'nested_difference')
                    if len(roots)>=root_closure_limit:break
                if len(roots)>=root_closure_limit:break
            if len(roots)==before:
                for i in range(count):
                    for j in range(i):
                        a,b=root_columns[i],root_columns[j];meet=a&b;union=a|b
                        for k in range(count):
                            c=root_columns[k]
                            if k not in(i,j)and not meet&~c and not c&~union:
                                offer(a^b^c,((1,i),(1,j),(-1,k)),'between_intersection_and_union')
                            if len(roots)>=root_closure_limit:break
                        if len(roots)>=root_closure_limit:break
                    if len(roots)>=root_closure_limit:break
            if len(roots)==before:root_closure_saturated=True;break
            if len(roots)>=root_closure_limit or time.monotonic()>=deadline-5:break
    groups=list(data['feature_groups']);bank=[];lookup={};known=[];hist=Counter();stats=[];seen_groups=set();libraries={};preferred=set()
    def add(column,item,proxy):
        quotient=affine.reduce(column)[0]
        if not quotient:return None
        if quotient in lookup:return lookup[quotient]
        index=len(bank);lookup[quotient]=index;bank.append(dict(column=column,quotient=quotient,item=item,proxy=proxy));return index
    # The known eight carry cells are an upper bound,not constraints.
    for j in range(8):
        item=data['atoms'][j*data['outputs']];feature=item['feature'];pattern=np.asarray(groups[feature]['patterns'])
        column=bit_column(np.asarray([int(int(x).bit_count()>=2)for x in pattern]));idx=add(column,dict(kind='integer_adjacent_root',feature=feature),(-1,j))
        if idx is not None:known.append(idx)
    expected=0
    for j in known:expected^=bank[j]['quotient']
    if expected!=target:raise ValueError('source eight-cell upper bound lost affine carry quotient')
    full=True;functional_facets=0;nonroot_facets=0;candidate_functions=0
    for center in centers:
        for extra in range(len(roots)):
            if time.monotonic()>=deadline-5:full=False;break
            axes=tuple(sorted(set((*center,extra))))
            if len(axes)!=5 or axes in seen_groups:continue
            seen_groups.add(axes);patterns=sum(root_values[axis]<<j for j,axis in enumerate(axes))
            observed=sorted(set(map(int,patterns)));care=sum(1<<x for x in observed);u=np.uint64(care)
            valid=np.flatnonzero((((A|C)&u)==u)&(((A&C)&u)==0));functional_facets+=len(valid)
            nonroot_facets+=sum(int(families[i])in(1,4,6,7,8)for i in valid)
            nonroot_columns=[]
            for cell_id in valid:
                if int(families[cell_id])in(1,4,6,7,8):
                    nonroot_columns.append(bit_column((np.uint64(int(C[cell_id])&care)>>patterns.astype(np.uint64))&np.uint64(1)))
            forms=[roots[j]for j in axes];library=None
            if facet_sums:
                from compiler.conditional_six_cell_functions import canonical_input_domain,ConditionalSixCellFunctions
                canonical,perm,flips=canonical_input_domain(care)
                patterns=sum((((patterns>>perm[j])&1)^flips[j])<<j for j in range(5))
                forms=[(1-forms[perm[j]][0],tuple(-a for a in forms[perm[j]][1]))if flips[j]else forms[perm[j]]for j in range(5)]
                if sum(1<<int(x)for x in set(patterns))!=canonical:raise ValueError('canonical input domain failed exact pattern replay')
                if canonical not in libraries:libraries[canonical]=ConditionalSixCellFunctions(atlas,canonical)
                library=libraries[canonical];functions={f:None for f in library.function_ids()};observed=library.patterns
            else:
                functions={}
                for i in valid:
                    f=int(C[i])&care;old_i=functions.get(f)
                    if old_i is None or quality[int(i)]<quality[old_i]:functions[f]=int(i)
            gid=len(groups);groups.append(dict(forms=forms,patterns=[int(p)for p in patterns],
                conditioned_parent_relation=tuple(center),extra_root=extra))
            pattern_columns={x:bit_column(patterns==x)for x in observed}
            for f,cell_id in functions.items():
                column=0
                for j,x in enumerate(observed):
                    if f>>(j if facet_sums else x)&1:column|=pattern_columns[x]
                if facet_sums:item=dict(kind='compiled_six_cell',feature=gid,function_id=f,function_domain=canonical);proxy=(0,0,0)
                else:item=dict(kind='published_six_cell',feature=gid,cell_id=cell_id);proxy=quality[cell_id]
                before=len(bank);add(column,item,proxy)
                if len(bank)>before:hist['facet_sum'if facet_sums else str(int(families[cell_id]))]+=1
            candidate_functions+=len(functions);stats.append(dict(root_ids=axes,observed_inputs=len(observed),functional_facets=len(valid),functions=len(functions)))
            for column in nonroot_columns:
                index=lookup.get(affine.reduce(column)[0])
                if index is not None:preferred.add(index)
        if not full:break
    # Enumerate every subset of the existing bound,then price one/two new
    # coordinates against it. Exact XOR,not a floating coefficient fit.
    subsets={}
    for mask in range(1<<len(known)):
        value=0;chosen=[]
        for i,j in enumerate(known):
            if mask>>i&1:value^=bank[j]['quotient'];chosen.append(j)
        if value not in subsets or len(chosen)<len(subsets[value]):subsets[value]=chosen
    best=known[:]
    def accept(indices):
        nonlocal best
        chosen=sorted(j for j,count in Counter(indices).items()if count%2)
        value=0
        for j in chosen:value^=bank[j]['quotient']
        if value!=target:raise ValueError('candidate exchange lost exact affine carry')
        if len(chosen)<len(best):best=chosen
    for i,entry in enumerate(bank):
        other=subsets.get(target^entry['quotient'])
        if other is not None:accept([i,*other])
    pair_complete=True
    for value,chosen in sorted(subsets.items(),key=lambda p:len(p[1])):
        if len(chosen)+2>=len(best):continue
        for i,entry in enumerate(bank):
            if time.monotonic()>=deadline:pair_complete=False;break
            j=lookup.get(target^value^entry['quotient'])
            if j is not None and i!=j:accept([*chosen,i,j])
        if not pair_complete:break
    exchange=dict(maximum_new_cells=maximum_new_cells,pair_table_complete=False,three_cell_exchange_complete=False,four_cell_exchange_complete=False)
    if maximum_new_cells>=3 and len(best)>3 and time.monotonic()<deadline-3:
        # Replace 2048-bit truth columns by coordinates in their EXACT span.
        # Using independent echelon vectors gives compact rank-bit keys,
        # not2354-bit provenance masks or a dense truth feature matrix.
        raw_span=BinarySpan(tuple(entry['quotient']for entry in bank))
        basis=tuple(v for _,(v,_)in sorted(raw_span.basis.items(),reverse=True));compact_span=BinarySpan(basis)
        compact=[]
        for entry in bank:
            rem,value=compact_span.reduce(entry['quotient'])
            if rem:raise ValueError('coordinate bank escaped its exact compact span')
            replay=0
            for j,v in enumerate(basis):
                if value>>j&1:replay^=v
            if replay!=entry['quotient']:raise ValueError('compact coordinate identity failed exact replay')
            compact.append(value)
        rem,t=compact_span.reduce(target)
        if rem:raise ValueError('known carry upper bound escaped coordinate span')
        compact_subsets=[(compact_span.reduce(value)[1],chosen)for value,chosen in sorted(subsets.items(),key=lambda p:len(p[1]))]
        pairs={};complete=True;limit=3000000
        for i,a in enumerate(compact):
            if time.monotonic()>=deadline-2:complete=False;break
            for j in range(i):
                if preferred_nonroot_pairs and i not in preferred and j not in preferred:continue
                value=a^compact[j]
                if value not in pairs:pairs[value]=(i,j)
            if len(pairs)>limit:complete=False;break
        exchange.update(compact_span_rank=len(basis),raw_column_bits=N,pair_table_entries=len(pairs),pair_table_limit=limit,pair_table_complete=complete,
            pair_table_scope='at_least_one_newly_functional_nonroot_coordinate'if preferred_nonroot_pairs else'all_coordinate_pairs',
            preferred_nonroot_coordinate_classes=len(preferred),
            three_output_motif_scope='at_least_one_preferred'if preferred_nonroot_pairs else'unrestricted',
            four_output_motif_scope='at_least_two_preferred'if preferred_nonroot_pairs else'unrestricted')
        three_complete=complete
        for value,chosen in compact_subsets:
            if len(chosen)+3>=len(best):continue
            for j,a in enumerate(compact):
                if time.monotonic()>=deadline:three_complete=False;break
                other=pairs.get(t^value^a)
                if other is not None:accept([*chosen,j,*other])
            if not three_complete:break
        exchange['three_cell_exchange_complete']=three_complete
        four_complete=complete and maximum_new_cells>=4
        if maximum_new_cells>=4:
            for value,chosen in compact_subsets:
                if len(chosen)+4>=len(best):continue
                want=t^value
                for number,(a,pair)in enumerate(pairs.items()):
                    if number%4096==0 and time.monotonic()>=deadline:four_complete=False;break
                    other=pairs.get(want^a)
                    if other is not None:accept([*chosen,*pair,*other])
                if not four_complete:break
        exchange['four_cell_exchange_complete']=four_complete
    result=dict(format='cryptoqubo.conditioned-single-facet-carry-mining.v1',
        status='finite_conditioned_coordinate_scan_no_smaller_carry'if len(best)>=len(known)else'new_smaller_carry_REQUIRES_complete_leaf_compilation',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source=source.as_posix(),parent_carry_sha256=hashlib.sha256(parent_carry.read_bytes()).hexdigest(),
        old_majority_relations=6,Boolean_affine_root_bank=len(roots),windows_scanned=len(stats),all_generated_windows_scanned=full,
        parent_remainders_included=parent_remainders,root_closure_limit=root_closure_limit,
        root_closure_rule_counts=dict(root_rules),root_closure_saturated_for_these_rules=root_closure_saturated,
        preferred_nonroot_coordinate_classes=len(preferred),
        all_published_six_facets_considered_per_window=True,coefficient_cap_NOT_used=True,
        complete_facet_sum_function_libraries=facet_sums,
        canonical_libraries=[dict(domain=care,input_patterns=lib.arity,feasible_functions=lib.feasible_count,
            partial_facet_signatures=len(lib.signatures))for care,lib in libraries.items()],
        functional_facets=functional_facets,nonroot_functional_facets=nonroot_facets,
        distinct_window_functions=candidate_functions,distinct_nonaffine_coordinate_classes=len(bank),new_class_families=dict(hist),
        known_output_upper_bound=len(known),best_output_count=len(best),one_or_two_coordinate_exchange_complete=pair_complete,
        collective_exchange=exchange,
        windows=stats,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if len(best)<len(known):
        columns=[bank[j]['column']for j in best];phase_column=carry
        for column in columns:phase_column^=column
        rem,mask=affine.reduce(phase_column)
        if rem:raise ValueError('winning carry is not physically affine-correctable')
        phase=[mask>>j&1 for j in range(n+1)];codes=[sum((column>>i&1)<<j for j,column in enumerate(columns))for i in range(N)]
        items=[]
        for i,j in enumerate(best):
            item=dict(bank[j]['item'],output_axes=[i])
            if item['kind']=='compiled_six_cell':item.update(libraries[item['function_domain']].construct(item['function_id']))
            items.append(item)
        candidate=dict(data,outputs=len(best),feature_groups=groups,atoms=items,
            phase_hint=phase,label_hint=codes,known_eight_gate_positive_control=False)
        atoms,F=hydrate(candidate,atlas);solution=dict(selected_atoms=list(range(len(best))),labels=codes,affine_phase=phase)
        result['candidate_codebook']=candidate;result['solution']=solution;result['compiled_carry']=compile_solution(candidate,atlas,atoms,F,solution)
    if emit_bank:
        result['coordinate_bank']=bank;result['coordinate_feature_groups']=groups;result['known_bank_indices']=known
        result['original_carry_column']=carry;result['target_affine_quotient']=target
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result[k]for k in('status','windows_scanned','functional_facets','nonroot_functional_facets','distinct_nonaffine_coordinate_classes','best_output_count','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--parent-carry',type=Path,required=True)
    p.add_argument('--atlas',type=Path,default=Path('compiler/data/six_coordinate_facets.npz'));p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--facet-sums',action='store_true');p.add_argument('--maximum-new-cells',type=int,choices=(2,3,4),default=2)
    p.add_argument('--parent-remainders',action='store_true');p.add_argument('--root-closure-limit',type=int,default=0);p.add_argument('--emit-bank',action='store_true')
    p.add_argument('--preferred-nonroot-pairs',action='store_true');a=p.parse_args()
    if not 15<=a.seconds<=120:p.error('finite15..120second enumeration required')
    if a.root_closure_limit and not 64<=a.root_closure_limit<=256:p.error('finite64..256root closure required')
    run(a.source,a.parent_carry,a.atlas,a.output,seconds=a.seconds,facet_sums=a.facet_sums,maximum_new_cells=a.maximum_new_cells,
        parent_remainders=a.parent_remainders,root_closure_limit=a.root_closure_limit,emit_bank=a.emit_bank,preferred_nonroot_pairs=a.preferred_nonroot_pairs)

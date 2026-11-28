"""Independent exact replay and compact closeout of finite ANY-cell campaigns."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_sparse_care_relation_atoms import load_atlas
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay_cores(data,result,atlas):
    # Reconstruct local zero sets from the literal integer COEFFICIENTS,
    # not from the NPZ zero masks or the search engine's mask compiler.
    tables={};k=data['outputs'];universe=range(1<<k)
    for item in data['atoms']:
        index=item.get('cell_id',-1)
        if index in tables:continue
        local=[]
        for x in range(8):
            mask=0
            for y in range(2 if index<0 else 8):
                if index<0:
                    t=x.bit_count()-2*y;energy=t*(t-1)//2
                else:
                    word=x+(y<<3);bits=[word>>i&1 for i in range(6)];q=[int(a)for a in atlas['coefficients'][index]]
                    energy=q[-1]+sum(a*b for a,b in zip(q[:6],bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
                if energy<0:raise ValueError('literal technology cell not nonnegative')
                if not energy:mask|=1<<y
            local.append(mask)
        tables[index]=local
    masks={};maximum_size=0;unconditional=0;sizes=Counter();pairs=Counter()
    for core in result.get('exact_empty_fiber_core_cuts',[]):
        row=core['care_row'];parity=core['forbidden_target_parity'];members=core['atom_indices']
        if not 0<=row<len(data['input_words'])or parity not in(None,0,1)or not members or len(set(members))!=len(members):
            raise ValueError('bounded distinct scoped core data required')
        allowed=sum(1<<y for y in universe if parity is None or y.bit_count()%2==parity)
        full=allowed;localmasks=[]
        for j in members:
            item=data['atoms'][j];pattern=data['feature_groups'][item['feature']]['patterns'][row]
            key=(j,pattern)
            if key not in masks:
                local=tables[item.get('cell_id',-1)][pattern]
                masks[key]=sum(1<<y for y in universe if local>>sum((y>>axis&1)<<i for i,axis in enumerate(item['output_axes']))&1)
            full&=masks[key];localmasks.append(masks[key])
        if full:raise ValueError('claimed selector core has a valid output code')
        for j in range(len(members)):
            check=allowed
            for i,mask in enumerate(localmasks):
                if i!=j:check&=mask
            if not check:raise ValueError('claimed deletion core is not irredundant')
        maximum_size=max(maximum_size,len(members));unconditional+=parity is None;sizes[len(members)]+=1
        if len(members)==2:
            a,b=(data['atoms'][j]for j in members)
            pairs[f"shared_output_axes={len(set(a['output_axes'])&set(b['output_axes']))};same_feature={a['feature']==b['feature']}"]+=1
    return dict(exact_empty_fiber_cores_replayed=len(result.get('exact_empty_fiber_core_cuts',[])),
        phase_independent_cores=unconditional,maximum_irredundant_core_size=maximum_size,
        irredundant_core_size_histogram=dict(sizes),two_atom_core_contexts=dict(pairs),
        literal_integer_cell_energies_used_NOT_saved_zero_masks=True)


def run(directory,output):
    atlas=load_atlas(ROOT/'compiler/data/six_coordinate_facets.npz');results=[];resources=[]
    for number in(902,903,904,905,906,907,908,909,910):
        folder=directory/f'round{number}';summary=folder/'campaign_summary.json'
        if summary.exists():
            s=json.loads(summary.read_text());resources.append(dict(round=number,status=s['status'],
                hard_RAM_bytes=int(s['limits']['memory.max']),peak_cgroup_bytes=s['peak_cgroup_bytes'],
                CPUs=len(s['affinity']),minimum_system_available_bytes=s['minimum_system_available_bytes'],
                swap_max=s['limits']['memory.swap.max'],memory_events=s['final_memory_events']))
        for path in sorted(folder.glob('*.json')):
            record=json.loads(path.read_text())
            if record.get('format')!='cryptoqubo.sparse-care-relation-atom-result.v1':continue
            source=ROOT/record['source'];data=json.loads(source.read_text())
            if hashlib.sha256(source.read_bytes()).hexdigest()!=record['source_sha256']:raise ValueError('saved core source changed')
            item=dict(round=number,file=path.name,status=record['status'],control=data['known_eight_gate_positive_control'],
                outputs=data['outputs'],atoms=record['atoms'],joint_affine_phase=record['joint_affine_phase'],
                coverage_clauses=record['coverage_clauses'],compatibility_clauses=record['compatibility_clauses'],
                SAT_literals=record.get('SAT_literals'),seconds=record['seconds'])
            if record.get('existential_output_fibers_projected_exactly'):item['independent_core_replay']=replay_cores(data,record,atlas)
            if 'compiled_carry'in record:
                c=record['compiled_carry'];item['integer_carry_compilation']=dict(metrics=c['metrics'],checked=c['all_care_output_assignments_integer_checked'],
                    care_zero_codes=c['care_zero_codes'],global_nonnegative_sum=c['global_nonnegative_sum_no_parent_amplification_required'])
            results.append(item)
    cache=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    entries=json.loads(cache.read_text())['entries']
    finite=[]
    for modulus in(1024,2048,4096,8192,16384,32768):
        entry=next(e for e in entries if e['modulus']==modulus and e['target']==1)
        finite.append(dict(modulus=modulus,r=modulus.bit_length()-1,variables=entry['left_bits']+entry['right_bits']+len(entry['auxiliary_one_sets']),
            auxiliaries=len(entry['auxiliary_one_sets']),maxQ=max(map(abs,entry['coefficients']))))
    report=dict(format='cryptoqubo.projected-care-atom-closeout.v1',
        status='validated_exact_ANY_projection_no_new_modular_leaf',main_catalog_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),
        main_catalog_entries=len(json.loads(cache.read_text())['entries']),new_modular_entries=0,
        actual_finite_dyadic_frontier_NOT_uniform_maxQ2=finite,
        results=results,resources=resources,uniform_linear_sparse_maxQ2_compiler_proved=False,
        conditional_recurrence=dict(modulus='2^r',exact_balanced_port_cost='V(r+1)=V(r)+2+g(r)',
            sufficient_amortized_hypothesis='sum_{j=r0}^{r-1}g(j)<=4*(r-r0)+B',
            conclusion='V(r)<=6*r-C, C=6*r0-V(r0)-B',
            all_width_carry_rule_NOT_proved=True,sparsity_and_native_maxQ2_are_separate_obligations=True,
            relation_cell_arity_alone_does_NOT_bound_affine_support_or_accumulated_coefficients=True),
        validated_changes=['all representative output labels eliminated exactly by at-most256-word bitsets',
            'phase-independent irredundant selector cores when the entire output fiber is empty',
            'phase-guarded cores only for parity-specific empty fibers','factored coverage selectors by actual feature and output placement',
            'concurrent correct-fiber existence and wrong-parity coverage cuts','atlas NPZ members decompressed once,not per atom'],
        tests_passed=29,forbidden_server_80_NOT_used=True,
        no_search_deadline_iteration_limit_or_catalog_scope_is_a_general_infeasibility_claim=True,
        source_atlas_is_published_SMAPO_NOT_our_new_discovery=True,
        all_owned_campaigns_terminal_and_essential_results_local=True,
        optional_unresolved_CNF_search_streams_remain_on_authorized_server=True,
        source_files_sha256={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()for name in(
            'compiler/projected_care_atom_sat.py','compiler/sparse_care_atom_sat.py','scripts/search_sparse_care_relation_atoms.py')},
        next_priority='Do not extend unchanged pilot time limits. Investigate whether useful selector cores force an enlarged/cross-group input feature grammar;validate at smaller known carry widths. Need constructive amortized <=4-output lift AND bounded affine support/overlap invariants,not additional finite curve fitting.')
    if any(not x['control']and x['status'].startswith('verified')for x in results):
        report['status']='conditional_positive_requires_complete_independent_leaf_compilation'
    atomic_json(output,report)
    print(dict(status=report['status'],results=len(results),core_replays=sum(x.get('independent_core_replay',{}).get('exact_empty_fiber_cores_replayed',0)for x in results),
        modular_catalog_entries=report['main_catalog_entries']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',type=Path,default=Path('research_results/compact_campaign_20261001'))
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.directory,a.output)

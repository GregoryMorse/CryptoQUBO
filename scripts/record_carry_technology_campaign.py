"""Record verified finite-cell progress without claiming a new modular leaf."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def read(path):return json.loads(path.read_text())


def run(directory,output):
    resources=[]
    for number in range(911,928):
        path=directory/f'round{number}'/'campaign_summary.json'
        if path.exists():
            d=read(path);resources.append(dict(round=number,status=d['status'],hard_RAM_bytes=int(d['limits']['memory.max']),
                measured_peak_bytes=d['peak_cgroup_bytes'],CPUs=len(d['affinity']),swap_max=d['limits']['memory.swap.max'],
                aggregate_owned_hard_caps=sum(map(int,d['concurrent_owned_memory_caps'].values())),
                minimum_host_available_bytes=d['minimum_system_available_bytes'],memory_events=d['final_memory_events']))
    block_replays=[read(directory/'round913'/name)for name in('fixed4.json','joint4.json','fixed7.json','joint7.json','cold7.json')]
    scans={}
    for label,folder,name in(
        ('single_facets','round914','single_output_coordinates.json'),('facet_sum_functions','round915','facet_sum_coordinates.json'),
        ('four_coordinate_exchange','round916','four_coordinate_exchange.json'),('parent_remainders','round917','remainder_bank.json'),
        ('root_closure128','round917','closure128_bank.json'),('preferred_nonroot_motifs','round919','nonroot_motif_exchange.json')):
        d=read(directory/folder/name);scans[label]={k:d.get(k)for k in('status','Boolean_affine_root_bank','windows_scanned',
            'all_generated_windows_scanned','nonroot_functional_facets','distinct_nonaffine_coordinate_classes','known_output_upper_bound',
            'best_output_count','one_or_two_coordinate_exchange_complete','collective_exchange','preferred_nonroot_coordinate_classes','seconds')}
    code=read(directory/'round920/gurobi7.json');sat=read(directory/'round920/sat7.json');packing=read(directory/'round921/count_bound.json')
    local=read(directory/'round922/localized_targets.json');unions=read(directory/'round923/pair_union_scan.json');roots=read(directory/'round927/root_gate_exchange.json')
    joint=[]
    for name in('union012.json','union124.json','union014.json','union124_normalized.json'):
        d=read(directory/'round926'/name);s=d['local_search'];joint.append(dict(file=name,status=d['status'],inputs=d['inputs'],outputs=d['outputs'],
            care_patterns=len(d['actual_input_patterns']),stages=s['stages'],integer_cell_found=s['integer_cell']is not None,seconds=d['seconds']))
    cache=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json';technology=read(directory/'round925/conditional_cells.json')
    report=dict(format='cryptoqubo.carry-technology-campaign-closeout.v1',
        status='verified_complete_conditional_cell_catalog_no_new_modular_leaf',
        main_modular_catalog_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),main_modular_catalog_entries=len(read(cache)['entries']),
        new_modular_entries=0,uniform_linear_sparse_maxQ2_compiler_proved=False,
        compatibility_blocks=dict(independent_template_pair_checks=sum(d['template_pairs_checked']for d in block_replays),
            all_block_matrices_replayed_from_literal_coefficients_and_full_outputs=True,
            fixed_phase_four_output_scoped_model='Gurobi/SAT master returned UNSAT;NOT an independent general-QUBO certificate',
            other_bounded_pilots='resource/deadline limits,not infeasibility'),
        complete_conditional_technology_catalog=technology,
        conditional_completeness_scope='All eight input domains have integer quadratics P>=0 exposing exactly that domain. Any conditional quadratic can be made globally nonnegative by adding lambda*P,without changing care energies. Published six-coordinate facet completeness then justifies exhaustive function classification. Positive formulas are independently integer cube-verified.',
        technology_catalog_paths=['compiler/data/conditioned_six_function_cells.json','compiler/data/conditioned_six_function_cells.txt'],
        coefficient_optimality_NOT_claimed=True,native_coefficients_sparsity_and_degree_after_affine_substitution_NOT_bounded=True,
        exact_coordinate_scans=scans,
        full_one_output_palette_code=dict(functions=code['coordinate_functions'],rank=code['checks']['rank'],max_outputs=7,
            status=code['status'],solver_status=code['solver_status'],seconds=code['seconds'],
            independent_SAT_status=sat['status'],independent_count_packing_status=packing['status'],
            packing_numeric_only=packing.get('numeric_packing_bound_NOT_certificate'),general_QUBO_lower_bound_NOT_proved=True),
        five_input_collective_localization={k:local[k]for k in('status','windows','original_output_subsets','matches','seconds')},
        actual_pair_input_unions={k:unions[k]for k in('status','examined','seconds')},
        joint_multi_output_probes=joint,
        free_root_gate_exchange={k:roots[k]for k in('status','roots','distinct_gate_cosets','AND_pairs','majority_triples_examined',
            'all_triples_scanned','two_gate_exchange_complete','old_subsets_priced','outputs','seconds')},
        resources=resources,failed_catalog_export924_corrected_and_verified_in925=True,
        all_owned_jobs_terminal_and_essential_research_results_local=True,tests_passed=44,tests_skipped=1,
        next_priority='Target actual multi-output residuals,not longer one-output-catalog runs. The3->2 actual-gate-union models have no integer incumbent yet,not UNSAT. Next validate a rich3-output constructive control and try structured representative/phase warm starts or LP-guided cuts on those small9-variable cells. A true positive needs integer-safe arity9 support or an exact alternative parent repair,then complete32768 orbit/COPY verification before promotion. No point was promoted. The131094-cross-root palette was only priced for1/2new-gate exchanges;the6905-code UNSAT does NOT apply to it. New phase/radix/old-state rechart families remain open. Never.80;only.78/.111with aggregate hard RAM/CPU<=half,swap0.')
    atomic_json(output,report);print(dict(status=report['status'],modular_entries=report['main_modular_catalog_entries'],
        conditional_functions=technology['functions'],template_pair_replays=report['compatibility_blocks']['independent_template_pair_checks']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',type=Path,default=Path('research_results/compact_campaign_20261001'))
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.directory,a.output)

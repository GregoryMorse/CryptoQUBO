"""Independent scalar replay of binary-selector all-alias campaign clauses.

Rebuild complete alias domains, replay native integer moments, and regenerate
each binary clause from its EXACT zero support. Numeric failures and deadline
results remain unresolved; no UNSAT inference from incomplete searches.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_recharted_all_fiber_energy import all_pair_domains
from scripts.verify_collective_release_rechart import verify_alias_census
from scripts.search_binary_alias_benders import binary_selector_cnf,proof_clause,restrict_alias_domains
from scripts.build_wire_retirement_slices import wire_words
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(directory,output):
    started=time.monotonic();cache={};reports=[]
    for path in sorted(directory.glob('case*.json')):
        data=json.loads(path.read_text());base=data['case'];identifier=(data['geometry_id'],json.dumps(data.get('wire_slice'),sort_keys=True))
        if identifier not in cache:
            domains,_,census=all_pair_domains(base);pool=verify_alias_census(base,domains,census)
            if 'wire_slice' in data:
                wire=data['wire_slice'];required=wire_words(data['source_case'],data['geometry_record'],wire['axis'],wire['phase'])
                if list(required)!=data['mandatory_zero_words'] or list(required)!=wire['matched_zero_words']:
                    raise ValueError('conditional wire changed its exact required witnesses')
                if data['all_native_aliases_allowed'] or data['mandatory_inherited_zeros']!=len(required):
                    raise ValueError('conditional wire grammar mislabelled as unrestricted')
                domains=restrict_alias_domains(domains,(1<<base['width'])-1,required,coefficients=wire['partial_coefficients'],width=base['width'])
                if list(map(len,domains))!=data['domain_sizes']:raise ValueError('conditional domain sizes changed')
            groups,initial=binary_selector_cnf(tuple(map(len,domains)));mask=(1<<base['width'])-1;lookup={}
            for g,domain in enumerate(domains):
                for i,w in enumerate(domain):lookup[w]=lookup[mask^w]=(g,i)
            cache[identifier]=(census,pool,groups,initial,lookup)
        census,pool,groups,initial,lookup=cache[identifier]
        if census!=data['alias_census'] or list(map(list,groups))!=data['selector_groups'] or initial!=data['initial_clauses']:
            raise ValueError('selector grammar changed')
        for cut in data['exact_cuts']:
            case=dict(base,selected=cut['selected_words']);clause=proof_clause(case,cut['proof'],lookup,groups,cut['indices'])
            if clause!=cut['clause']:raise ValueError('learned clause differs from exact supported zero choices')
        reports.append(dict(source=path.as_posix(),recorded_search_status=data['status'],
            exact_clauses_independently_replayed=len(data['exact_cuts']),selected_charts_tested=len(data['trace']),
            clause_lengths=[len(c['clause']) for c in data['exact_cuts']],alias_pool_replay=pool,
            scope=('conditional_literal_wire_grammar_NOT_all_aliases' if 'wire_slice' in data else 'all_native_aliases_for_fixed_geometry'),
            selector_bits=sum(map(len,groups)),no_general_infeasibility_claim=True))
    result=dict(format='cryptoqubo.binary-alias-campaign-replay.v1',status='all_available_exact_clauses_replayed',
        searches=reports,unique_geometries=len(cache),public_catalog_mutated=False,
        does_NOT_certify_UNSAT_or_any_positive_leaf=True,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(replayed=sum(r['exact_clauses_independently_replayed'] for r in reports),searches=len(reports),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.directory,a.output)

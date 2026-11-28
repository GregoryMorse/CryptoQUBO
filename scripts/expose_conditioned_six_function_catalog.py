"""Export complete finite conditional function libraries with usable formulas."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.conditional_six_cell_functions import ConditionalSixCellFunctions
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from scripts.search_sparse_care_relation_atoms import load_atlas
from scripts.polish_streaming_fixed_leaf import atomic_json


def formula(q):
    terms=[];names=['a','b','c','d','e','y']
    for coefficient,monomial in zip(q,[*names,*(f'{names[i]}*{names[j]}'for i,j in combinations(range(6),2)),'1']):
        if not coefficient:continue
        sign='+'if coefficient>0 else'-';value=abs(coefficient)
        body=str(value)if monomial=='1'else monomial if value==1 else f'{value}*{monomial}'
        terms.append((sign,body))
    return ''.join((('-'if sign=='-'else'')if j==0 else sign)+body for j,(sign,body)in enumerate(terms))or'0'


def run(source,output,report):
    started=time.monotonic();mined=json.loads(source.read_text());atlas=load_atlas(ROOT/'compiler/data/six_coordinate_facets.npz')
    face=FiniteRelationCellCatalog();entries=[];domains=[];lines=[
        '# Conditional six-coordinate QUBO cells:five EXISTING Boolean inputs a,b,c,d,e and ONE counted output y.',
        '# Zero extra quadratization auxiliaries does NOT mean the output is free.',
        '# Domain patterns use a as bit0,...,e as bit4. f bit j is output on patterns[j].',
        '# Full Boolean nonnegativity and all care graph zeros are integer verified.',
        '# Coefficients use greedy facet covers plus exact gcd normalization;NOT coefficient-optimal.',
        '# After integer-affine input substitution,use integer-safe extension;native coefficients/sparsity need not match these literal cells.'
    ];hist=Counter();totalchecked=0
    for item in sorted(mined['canonical_libraries'],key=lambda x:x['domain']):
        care=item['domain'];library=ConditionalSixCellFunctions(atlas,care);exposure=face.synthesize(care,5)
        if library.feasible_count!=item['feasible_functions']:raise ValueError('saved complete function count changed')
        domain=dict(domain_mask=care,patterns=library.patterns,feasible_functions=library.feasible_count,
            exposing_input_quadratic=exposure,
            complete_for_arbitrary_conditional_quadratic_cells_if_exposed=exposure['status']=='verified')
        domains.append(domain);lines.append(f"# domain={care:08x} patterns={tuple(library.patterns)} feasible={library.feasible_count} exposed={exposure['status']=='verified'}")
        for function in library.function_ids():
            cell=library.construct(function);q=cell['coefficients'];maxQ=max(map(abs,q));nnz=sum(bool(a)for a in q)
            couplers=sum(bool(a)for a in q[6:-1]);h=[q[i]/2 for i in range(6)]
            for(i,j),a in zip(combinations(range(6),2),q[6:-1]):h[i]+=a/4;h[j]+=a/4
            entry=dict(domain_mask=care,function=function,**cell,counted_outputs=1,extra_quadratization_auxiliaries=0,
                literal_maxQ=maxQ,literal_NNZ=nnz,literal_L1=sum(map(abs,q)),literal_couplers=couplers,
                literal_maxh=max(map(abs,h)),literal_maxJ=max(map(abs,q[6:-1]))/4)
            entries.append(entry);hist[maxQ]+=1;totalchecked+=64
            lines.append(f'domain={care:08x} f={function:04x} output=1 aux=0 maxQ={maxQ} nnz={nnz} Q={formula(q)}')
    result=dict(format='cryptoqubo.conditioned-six-coordinate-function-catalog.v1',
        source_carry_scan_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        published_facet_source=face.metadata['source'],published_facet_completeness_used_only_for_exhaustive_negative_claims=True,
        domain_input_patterns_little_endian=True,coefficient_order='linear6,pairs15,constant',
        completeness_proof='For an exposed input domain D={P=0},P>=0,any quadratic valid on D can be made globally nonnegative by adding a sufficiently large multiple of P without changing care energies. Published facet completeness then makes the bitset facet-cover criterion necessary and sufficient.',
        native_after_affine_substitution_coefficient_and_sparsity_bounds_NOT_claimed=True,
        coefficient_optimality_NOT_claimed=True,domains=domains,entries=entries)
    atomic_json(output,result);output.with_suffix('.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    summary=dict(status='all_conditional_function_formulas_integer_verified',domains=len(domains),functions=len(entries),
        all_domains_have_exact_quadratic_exposure=all(d['exposing_input_quadratic']['status']=='verified'for d in domains),
        full_cube_integer_assignments_checked=totalchecked,literal_maxQ_histogram=dict(hist),
        output=output.as_posix(),sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        no_modular_catalog_entry_added=True,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(report,summary);print(summary,flush=True);return summary


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output','report'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.output,a.report)

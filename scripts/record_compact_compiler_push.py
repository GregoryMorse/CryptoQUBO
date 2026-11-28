"""Record source-bound research outcomes without confusing controls with leaves."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tests(path):
    suites = list(ET.parse(path).getroot().iter('testsuite'))
    return {k: sum(int(s.get(k, 0)) for s in suites) for k in ('tests', 'failures', 'errors', 'skipped')}


def run(output):
    base = ROOT/'research_results/compact_campaign_20261001'
    protected = json.loads((base/'round2116/turn_progress.json').read_bytes())['catalogs_unchanged']
    actual = {n: digest(ROOT/'sat_qubo/data'/n) for n in protected}
    if actual != protected:
        raise ValueError('catalog changed:independently admit and describe the gain before recording this no-gain ledger')
    resources, archived, receipts = [], {}, {}
    for r in range(2254, 2290, 2):
        folder = base/f'round{r}'
        campaign = json.loads((folder/'campaign_summary.json').read_bytes())
        if campaign['status'] != ('complete_with_failed_jobs' if r == 2286 else 'complete'):
            raise ValueError('do not close a live or incomplete campaign as terminal')
        resources.append(dict(round=r, terminal_status=campaign['status'], peak_bytes=campaign['peak_cgroup_bytes'],
            minimum_available_bytes=campaign['minimum_system_available_bytes'],
            caps=campaign['limits'], affinity=campaign['affinity'], jobs=campaign['jobs'],
            final_memory_events=campaign['final_memory_events']))
        archived[str(r)] = digest(folder/'source_snapshot.tar')
        receipts[str(r)] = {p.name: tests(p) for p in folder.glob('*.xml')}
    mixed = json.loads((base/'round2288/mixed.json').read_bytes())
    if mixed.get('useful_candidate'):
        raise ValueError('useful candidate needs independent admission,not a no-gain handoff')
    certificate = json.loads((base/'round2284/certificate2282.json').read_bytes())
    four = json.loads((base/'round2288/certificate2284.json').read_bytes())
    finite = []
    for name, report in [('three_counts_plus_ports', certificate), ('four_counts_only', four)]:
        for c in report['cases']:
            finite.append(dict(family=name, Boolean_ports=c['Boolean_ports'], status=c['status'],
                contexts=c['reconstruction']['declared_feature_contexts'],
                row_trades=c['reconstruction']['original_row_trades_replayed'],
                independent_RUP=c.get('independent_RUP'), proof_sha256=c.get('proof_sha256')))
    latest = tests(base/'round2288/full_regression.xml')
    if any(latest[k] for k in ('failures', 'errors', 'skipped')):
        raise ValueError('latest regression not clean')
    report = dict(date='2026-11-05', goal_remains_active=True,
        classification='Progress:verified technology constructor,independent finite-family exclusions,and new joint feature-master architecture. NO new modular leaf or uniform linear recurrence.',
        previous_goal_turn_classification='progress', new_modular_entries=0, new_moduli=0,
        physical_variable_reductions=0, protected_catalog_hashes=actual,
        current_verified_shared_frontier=[dict(modulus=16384, variables=35, auxiliary_bits=0, maxQ=6, nnz=160),
            dict(modulus=32768, variables=43, auxiliary_bits=0, maxQ=7, nnz=265)],
        scope='Overlapping affine shared decoders,notdisjoint legacy L/R. Counts excludebinary/range adapters,COPY,andembedding. Modulusbits areNOTfactoringbits.',
        positive_building_blocks=dict(integer_virtual_port_quadratic_extension='compiler/integer_domain_cell.py',
            bounded_three_input_parity_cells='sat_qubo/data/qubo_three_input_parity_cells.json',
            bounded_three_input_summary='sat_qubo/data/qubo_three_input_parity_cells.txt',
            complete_input_functions=256, affine_coset_templates=16, physical_technology_states_upper_bound=2,
            all_coefficients_including_offset_bounded_by=2,
            qualification='Affine parity output readout,NOTa free ordinary circuit wire;state minimality and multiplicationcompiler NOTproved.'),
        source_fixed_finite_exclusions=finite,
        coefficient_selection=dict(module='compiler/count_bank_coefficient_selection.py',
            exact_minimum_count_states=[5, 7], objectives=['total physicalcountwidth', 'assembledmaxQ', 'NNZ', 'L1'],
            selector_status='finite bank/fixed oldgauge objectives proved optimal;no gain afterfullzero-origin gaugecensus',
            hidden_costs='Every actualcount/helper/orbit state charged;no GF2-affine wire assumed integerBoolean.'),
        final_distinct_chart_scan=dict(parent_fingerprint=mixed['parent_fingerprint'],
            status=mixed['status'], best_output_cost=mixed['result']['best_output_cost'],
            complete_iterator=mixed['result']['complete_iterator'],
            declared_cells=mixed['result']['records_declared'], cells_filled=mixed['result']['records_filled'],
            cached_count_target_supported=True),
        engineering_failures_fixed=dict(round2280='Large row trades hit16row generalencoding guard;matchingcuts removedthat encoding bottleneck,not a raisedRAMceiling.',
            round2286='Tinyin-span controlfailedbecause legacyproductlabel function requiredthreeoldsyndromes. Twoindependent syndromes arevalid;18related controls passed afterfix. FrontierwasgatedOFFinthefailedround.'),
        regression=latest, regression_receipts=receipts, executed_source_snapshot_sha256=archived,
        source_snapshot_note='2258executed regression runner isinside nested2256snapshot;do not substitute a later runner.',
        resources=dict(authorized_server='157.181.172.78', prohibited_server_never_contacted='157.181.172.80',
            enforced_memory_max_bytes=5368709120, child_address_space_bytes=4294967296, swap_max_bytes=0,
            actual_cpu_affinity=[126, 127], cpu_max_unavailable_NOT_claimed_enforced=True,
            maximum_sampled_cgroup_bytes=max(r['peak_bytes'] for r in resources),
            minimum_host_available_bytes=min(r['minimum_available_bytes'] for r in resources)),
        bounded_campaign_resources=resources)
    atomic_json(output, report)
    atomic_json(output.parent/'next_hypotheses.json', dict(
        first='All2254..2288evidence andexactsources arelocal. No modularcataloggain;do notrerun closed fixed-bank families as freshsearch.',
        main_open_target='GenuinelyNEW integer-affine count primitives,or adifferentcompleteparentchart that lowers the costofthenextcarry. Current103-count bank plus upfour countfeatures isnow measured;thatbankisNOTcomplete.',
        methodological_gain='Jointfeaturemaster+originalrow matchingcuts canclosebillionsof candidate contexts inseconds. Reuse these residualtrades to steer primitive discovery ratherthanenumeratingallradixes orlocaltruth tables.',
        source_caution='The primary35parent andactualembedded35parent aredifferentcertifiedcharts. Do nottransfernegativeorpositive receipts without transporting energy,bothdecoders,andcompletecare.',
        next_test='Joint NEWcount plusthree selectedoldcount features. Unknown0..3values ontheexactunimodularaffineminor determineallintegercoefficients;learnfull-care heightconstraints lazily. SlaveasksANYgroupfunction+ANYoldphase. A failedslave givesliteralpairedrowtrade:oldselectedfeatures splitapair ORthenewcountmustsplitapair. Model the latter withtwo-bitcountrowcodes,not a Sidoncondition. This searches genuinelynewprimitivecounts ratherthanrelabelingtheclosed103-bank.',
        calibration='Native controls first,thenactual-parent teacherH=XORhigh(threecounts)+high(heldoutfourthcount),referencesnotseeded. Requirecoldfull-care recovery beforefrontier. Fixed-parity rangeLPscreensareuseful;unrestricted joint unknown-label LPcanbevacuous,as2254showed. Everynewcountdigit/helperstillcharged.',
        promotion='Onuseful full-carepositive,STOPscouting:rebuildglobalnonnegativequadratic program,completearithmetic coverage,portabletypedproof,independentreplay,thenrankandpromote. Preserveoffsets and allphysicalstatecosts.',
        no_claims='Noall-widthO(r),nogloballowerbound,noRSA4096orhardwareclaim fromthese finiteleaf counts.',
        safety='Only.78/.111;NEVER.80. HardRAMceilingpluszero swap,twoCPUaffinity,andaggregateownedcapsbelowhalfhostRAM.'))
    print('COMPACT_PUSH_LEDGER', output, 'regression', latest, 'modular gains0', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

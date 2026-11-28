"""Lossless contextual compaction of an archived native Farkas cut bank.

The caller must independently verify native identities. This module proves
only combinatorial equivalence after selector reprojection: omit matching
tautologies, duplicate forbidden choices, and subsumed constraints. It
never drops old cuts merely because a storage limit was reached.
"""
from compiler.context_cut_screen import rule_coordinates,exhaustive_rules
from compiler.local_pair_section_master import prepare,local_clause


def compact(chart,conflicts,*,context_axes=(),unit_context_bits=(),paired=False):
    if len(conflicts)>4096:raise ValueError('bounded archived native cut bank required')
    p=prepare(chart,context_axes,paired,unit_context_bits=unit_context_bits)
    coordinates=rule_coordinates(p)
    if coordinates is None:raise ValueError('self-opposite matching needs its direct empty-family certificate')
    mapping,free=coordinates
    if free>16:raise ValueError('explicit exact truth-table compaction profile required')
    distinct={};tautologies=0;clauses=[]
    for row in conflicts:
        clause=local_clause(p,row['proof']['zero_rows'],row['proof']);clauses.append(clause)
        forbidden={};tautology=False
        for literal in clause:
            axis,wanted=mapping[abs(literal)];false=1-wanted if literal>0 else wanted
            if axis in forbidden and forbidden[axis]!=false:tautology=True;break
            forbidden[axis]=false
        if tautology:tautologies+=1;continue
        key=frozenset(forbidden.items())
        if key not in distinct:distinct[key]=row
    keys=sorted(distinct,key=lambda k:(len(k),sorted(k)));kept=[]
    for key in keys:
        if not any(old<=key for old in kept):kept.append(key)
    active=[distinct[k]for k in kept]
    if len(active)>1024:raise ValueError('lossless active bank exceeds the existing oracle profile; do not truncate')
    before=exhaustive_rules(p,[*p['base_CNF'],*clauses],model_cap=1)
    reduced=[local_clause(p,r['proof']['zero_rows'],r['proof'])for r in active]
    after=exhaustive_rules(p,[*p['base_CNF'],*reduced],model_cap=1)
    if (before['surviving_rules_count_exact']!=after['surviving_rules_count_exact']
            or before['satisfying_rule_bitset_sha256']!=after['satisfying_rule_bitset_sha256']):
        raise ValueError('active cut compaction changed the exact remaining selector rules')
    return dict(active_conflicts=active,archived_conflicts=len(conflicts),tautologies_removed=tautologies,
        distinct_nontrivial_forbidden_choices=len(distinct),active_conflict_count=len(active),
        exact_remaining_rules=after['surviving_rules_count_exact'],matching_rule_bitset_sha256=after['satisfying_rule_bitset_sha256'],
        exact_combinatorial_equivalence_verified=True,native_Farkas_validation_performed_here=False)

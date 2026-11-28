"""One fresh count clique plus a bounded number of known syndrome templates."""
from scripts.probe_quaternary_affine_carry_cell import geometry_master


def problem(quadratic, target, templates, width, *, maximum_known=6):
    if not 0 <= maximum_known <= 8 or len(templates) > 16:
        raise ValueError('bounded known count-template budget required')
    # One fixed target selector. Unlike retirement, zero other selectors
    # must be allowed: a single new count might encode the whole target.
    clauses, variables = geometry_master(quadratic, [target, *templates], width, minimum_selected=1)
    clauses.append([width+1])
    selectors = list(range(width+2, width+2+len(templates)))
    if maximum_known == 0:
        clauses.extend([-v] for v in selectors)
    elif maximum_known < len(selectors):
        from pysat.card import CardEnc, EncType
        bound = CardEnc.atmost(lits=selectors, bound=maximum_known, top_id=variables, encoding=EncType.seqcounter)
        clauses.extend(bound.clauses)
        variables = max(variables, bound.nv)
    return clauses, variables, selectors

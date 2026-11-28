"""Exact port accounting for a proposed dyadic recurrence, not its synthesis.

For modulus 2**r, balance_promoted_top_phase counts an increment 2+g_r
when an appropriate g_r-output carry cell actually exists. Consequently

  V_R = V_r + 2*(R-r) + sum(g_j).

An inductive nonnegative potential satisfying
  g_j-4 <= Phi_j-Phi_(j+1)
implies V_R <= 6*R - (6*r-V_r-Phi_r). A finite list of measured g_j does
NOT supply that inductive invariant. Nor do counts bound coefficients,
edges, graph degree, decoder cost, or the time to construct the cells.

This module computes/test-drives cost contracts only. It never labels a
cell feasible and never promotes an empirical sequence to a compiler.
"""
from fractions import Fraction


def _nonnegative_integer(value,name):
    if type(value)is not int or value<0:raise ValueError(f'{name} must be a nonnegative integer')
    return value


def counted_lift_prefix(initial_bits,initial_variables,output_counts):
    """Return exact finite costs, including both promoted-input ports."""
    r=_nonnegative_integer(initial_bits,'initial_bits')
    variables=_nonnegative_integer(initial_variables,'initial_variables')
    points=[dict(bits=r,variables=variables,six_r_minus_variables=6*r-variables)]
    for count in output_counts:
        _nonnegative_integer(count,'output count');r+=1;variables+=2+count
        points.append(dict(bits=r,variables=variables,six_r_minus_variables=6*r-variables))
    return points


def periodic_six_port_contract(initial_bits,initial_variables,cycle):
    """Conditional cost bound IF this actual transition cycle repeats.

    Each complete cycle contributes sum(g-4) excess above six ports per
    bit. If that is nonpositive, the maximum prefix excess B bounds EVERY
    number of cycle repetitions, with V_R <= 6*R-C and
    C=6*initial_bits-initial_variables-B. No repeatability is inferred.
    """
    _nonnegative_integer(initial_bits,'initial_bits');_nonnegative_integer(initial_variables,'initial_variables')
    cycle=tuple(cycle)
    if not cycle:raise ValueError('a nonempty proposed transition cycle is required')
    excess=0;prefix_max=0
    for count in cycle:
        _nonnegative_integer(count,'output count');excess+=count-4;prefix_max=max(prefix_max,excess)
    supports=excess<=0
    return dict(cycle=cycle,cycle_ports=sum(2+g for g in cycle),cycle_bits=len(cycle),
        average_ports_per_bit=Fraction(sum(2+g for g in cycle),len(cycle)),
        cycle_excess_over_six=excess,maximum_within_cycle_excess=prefix_max,
        six_port_cost_bound_if_cycle_repeats=supports,
        conditional_C=6*initial_bits-initial_variables-prefix_max if supports else None,
        actual_cell_existence_proved=False,transition_cycle_repeatability_proved=False,
        assembled_coefficient_or_sparsity_bound_proved=False)


def check_potential_step(outputs,potential_before,potential_after):
    """Arithmetic check of one proposed amortization inequality only."""
    for value,name in((outputs,'outputs'),(potential_before,'potential_before'),(potential_after,'potential_after')):
        _nonnegative_integer(value,name)
    return outputs-4<=potential_before-potential_after

"""Auxiliary-free safe substitution of integer-affine virtual Boolean ports.

Let E be a quadratic cell nonnegative on its Boolean cube. For virtual
integer ports I,set L_i=max|linear_i+sum_j coupling_ij*b_j| over Boolean b,
gamma_i=L_i+sum_(j in I)|coupling_ij|+1. Then
 E(t)+sum_(i in I)gamma_i*t_i*(t_i-1)/2
is nonnegative for all integer virtual ports and Boolean other ports,and
its zeros have every virtual port Boolean and E=0. Proof:clamp each virtual
integer to0/1;for its displacement d,P(t)>=|d| and P(t)>=d^2/2. Bound each
linear variation by L_i*|d_i| and each cross variation by
 |J_ij|*(d_i^2+d_j^2)/2. The extra1 makes off-domain energy strict.

Substitution into Boolean physical coordinates is quadratic and has
INTEGER coefficients,with no new physical variables. This is a local
composition lemma,NOT a uniform linear multiplication compiler.
"""
from itertools import combinations


def energy(coefficients, values):
    n = len(values)
    return (coefficients[-1] + sum(coefficients[i]*values[i] for i in range(n))
            + sum(c*values[i]*values[j] for c, (i, j) in zip(coefficients[n:-1], combinations(range(n), 2))))


def certify(coefficients, variables, virtual_ports):
    n = variables
    if (type(n) is not int or not 1 <= n <= 6 or len(coefficients) != n+n*(n-1)//2+1
            or any(type(v) is not int for v in coefficients) or sum(map(abs, coefficients)) >= 2**24
            or not isinstance(virtual_ports, (tuple, list)) or len(set(virtual_ports)) != len(virtual_ports)
            or any(type(i) is not int or not 0 <= i < n for i in virtual_ports)):
        raise ValueError('small exact quadratic Boolean cell and distinct virtual integer ports required')
    zeros = []
    for word in range(1 << n):
        value = energy(coefficients, [word >> i & 1 for i in range(n)])
        if value < 0:
            raise ValueError('technology cell is not globally Boolean-nonnegative')
        if not value:
            zeros.append(word)
    J = [[0]*n for _ in range(n)]
    for value, (i, j) in zip(coefficients[n:-1], combinations(range(n), 2)):
        J[i][j] = J[j][i] = value
    gamma = {}
    for i in virtual_ports:
        lower = coefficients[i]+sum(min(0, v) for v in J[i])
        upper = coefficients[i]+sum(max(0, v) for v in J[i])
        local = max(abs(lower), abs(upper))
        gamma[str(i)] = local+sum(abs(J[i][j]) for j in virtual_ports)+1
    return dict(format='cryptoqubo.integer-domain-cell.v1', variables=n,
                coefficients=list(coefficients), virtual_ports=list(virtual_ports), padding_gamma=gamma,
                all_boolean_vertices_verified=1 << n, boolean_zero_words=zeros,
                global_integer_nonnegativity_by_clamping_and_strict_domain_padding=True,
                no_additional_physical_variables=True,
                scope='Integer virtual ports;all other ports must be Boolean. No multiplication-size theorem.')


def extended_energy(certificate, values):
    if len(values) != certificate['variables'] or any(type(v) is not int for v in values):
        raise ValueError('exact integer port values required')
    virtual = set(certificate['virtual_ports'])
    if any(v not in (0, 1) for i, v in enumerate(values) if i not in virtual):
        raise ValueError('nonvirtual ports must remain Boolean')
    return energy(certificate['coefficients'], values)+sum(
        certificate['padding_gamma'][str(i)]*values[i]*(values[i]-1)//2 for i in virtual)


def substitute(certificate, forms):
    """Return linear,pair,offset QUBO coefficients in physical variable order."""
    n = certificate['variables']
    if (len(forms) != n or not forms or not 2 <= len(forms[0]) <= 49
            or any(len(f) != len(forms[0]) or any(type(v) is not int for v in f)
                   or sum(map(abs, f)) >= 2**20 for f in forms)):
        raise ValueError('small aligned exact integer-affine port substitutions required')
    d = len(forms[0])-1
    virtual = set(certificate['virtual_ports'])
    # A nonvirtual substituted port must be a globally Boolean constant,
    # literal or complemented literal. Promised readouts belong in virtual.
    for i, f in enumerate(forms):
        if i not in virtual:
            support = [v for v in f[1:] if v]
            if not (not support and f[0] in (0, 1) or
                    len(support) == 1 and (f[0], support[0]) in ((0, 1), (1, -1))):
                raise ValueError('nonvirtual substitution is not a global Boolean literal')
    # Recompute the certificate,never trust a supplied gamma/claim bit.
    expected = certify(certificate['coefficients'], n, certificate['virtual_ports'])
    if certificate != expected:
        raise ValueError('integer-domain cell certificate was modified')
    linear = [0]*d
    pairs = {(i, j): 0 for i, j in combinations(range(d), 2)}
    offset = certificate['coefficients'][-1]
    for value, f in zip(certificate['coefficients'][:n], forms):
        offset += value*f[0]
        for i in range(d):
            linear[i] += value*f[i+1]
    for value, (i, j) in zip(certificate['coefficients'][n:-1], combinations(range(n), 2)):
        a, b = forms[i], forms[j]
        offset += value*a[0]*b[0]
        for k in range(d):
            linear[k] += value*(a[0]*b[k+1]+b[0]*a[k+1]+a[k+1]*b[k+1])
        for k, l in pairs:
            pairs[k, l] += value*(a[k+1]*b[l+1]+a[l+1]*b[k+1])
    for i in certificate['virtual_ports']:
        f = forms[i]
        gamma = certificate['padding_gamma'][str(i)]
        offset += gamma*f[0]*(f[0]-1)//2
        for k in range(d):
            numerator = gamma*f[k+1]*(f[k+1]+2*f[0]-1)
            if numerator % 2:
                raise ValueError('integer domain diagonal unexpectedly fractional')
            linear[k] += numerator//2
        for k, l in pairs:
            pairs[k, l] += gamma*f[k+1]*f[l+1]
    return [*linear, *pairs.values(), offset]

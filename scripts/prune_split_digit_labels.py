"""Exact radix-label Benders cut for one counted COPY split.

For fixed bits, changing split digit d changes X by(d-d0)*(clone-old).
Every positively weighted counterexample can become valid for at most one
d (unit target1); all teacher equalities have clone==old and stay true.
Thus one exact coefficient obstruction prunes every digit except a small
explicit exception set. This is conditional on the fixed COPY teacher.
"""
from math import gcd


def prune_digits(case,certificate,cap=2):
    split=case['state_split'];axes=tuple(split['axes']);clones=tuple(split['clones']);m=case['modulus'];n=case['width']
    if len(axes)!=1 or len(clones)!=1:raise ValueError('one split digit at a time required')
    axis,clone=axes[0],clones[0];current=case['left_weights'][clone]
    original=case['original_offset_case']['left_weights'][axis]
    if case['right_weights'][axis] or case['right_weights'][clone]:raise ValueError('L-only split required')
    if (case['left_weights'][axis]+current)%m!=original:raise ValueError('the split does not contract to its original weight')
    for word,multiplier in certificate['zero_word_weights']:
        if ((word>>axis)^(word>>clone))&1:raise ValueError('teacher zero would change with the digit')
    terms=[];exceptions=set()
    for word,multiplier in certificate['inequality_word_weights']:
        if type(word) is not int or not 0<=word<1<<n or type(multiplier) is not int or multiplier<0:
            raise ValueError('exact nonnegative inequality words required')
        bits=tuple(word>>i&1 for i in range(n))
        left=(case['left_offset']+sum(w*b for w,b in zip(case['left_weights'],bits)))%m
        right=(case['right_offset']+sum(w*b for w,b in zip(case['right_weights'],bits)))%m
        delta=bits[clone]-bits[axis];terms.append((left,right,delta,multiplier))
        if multiplier and delta and gcd(right,m)==1:
            exceptions.add((current+(pow(right,-1,m)-left)*delta)%m)
    threshold=cap*certificate['full_weighted_coefficient_l1']
    def rhs(digit):return sum(multiplier*int((left+(digit-current)*delta)*right%m!=1) for left,right,delta,multiplier in terms)
    if rhs(current)!=certificate['rhs'] or rhs(current)<=threshold:
        raise ValueError('an exact strict obstruction at the current digit is required')
    admissible=set(range(1,m))-{original}
    escapes=sorted(d for d in exceptions&admissible if rhs(d)<=threshold)
    # Independent finite replay over the complete digit family, not a sample.
    direct=[d for d in sorted(admissible) if rhs(d)<=threshold]
    if escapes!=direct:raise AssertionError('unit-equation exception formula missed an admissible digit')
    return dict(current_digit=current,original_weight=original,admissible_digits=len(admissible),
        raw_unit_equation_exceptions=sorted(exceptions),candidate_digits=escapes,
        candidate_rhs=tuple((d,rhs(d)) for d in escapes),pruned_digits=len(admissible)-len(escapes),
        coefficient_cap=cap,weighted_coefficient_l1=certificate['full_weighted_coefficient_l1'],
        exact_all_digit_replay_verified=True,
        scope='Same original radix except one split weight;fixed COPY-lifted teacher;not all radix pairs or all representatives')

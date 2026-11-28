"""Construct compact teacher charts from retained states plus a binary residue.

All old window states participate ONLY in offline chart construction. The
emitted decoder has precisely three binary residue digits and zero/one/two
retained anchor digits; a full new-cube quadratic audit is still required.
"""
from scripts.eighth_state_geometry import EIGHTH_AXES,EIGHTH_WEIGHTS,eighth_code_fibers
from scripts.search_routed_copy_inverse_leaf import rows
import numpy as np


def anchor_layout(anchors):
    anchors=tuple(anchors)
    if len(anchors)>2 or tuple(sorted(set(anchors)))!=anchors or any(i not in EIGHTH_AXES for i in anchors):
        raise ValueError('zero to two distinct source-window anchors in sorted order required')
    source=dict(zip(EIGHTH_AXES,EIGHTH_WEIGHTS));roles=[(1,'binary',0),(2,'binary',1),(4,'binary',2)]
    phase=0
    for axis in anchors:
        weight=source[axis];roles.append((min(weight,8-weight),'anchor',axis))
        if weight>4:phase+=weight
    roles=tuple(sorted(roles,key=lambda r:(r[0],int(r[1]=='anchor'),r[2])))
    raw_phase=phase%8
    return roles,raw_phase%4,raw_phase>=4


def window_code(window_word,anchors):
    roles,phase,flip=anchor_layout(anchors);source=dict(zip(EIGHTH_AXES,EIGHTH_WEIGHTS))
    bits={axis:(window_word >> j)&1 for j,axis in enumerate(EIGHTH_AXES)}
    total=sum(source[i]*bits[i] for i in EIGHTH_AXES) % 8
    residual=(total-sum(source[i]*bits[i] for i in anchors)) % 8
    if flip:residual^=4
    values=[]
    for weight,kind,index in roles:
        value=(residual >> index)&1 if kind=='binary' else bits[index]^int(source[index]>4)
        values.append(value)
    if (phase+sum(role[0]*b for role,b in zip(roles,values))) % 8 != total:
        raise AssertionError('anchored binary residual changed its decoded Z/8 sum')
    return tuple(values)


def anchored_case(base,anchors,*,fold=True):
    roles,phase,flip=anchor_layout(anchors);digits=tuple(r[0] for r in roles)
    case,_=eighth_code_fibers(base,digits,affine_phase=phase);kept=case['kept_axes'];selected=[]
    for word in base['selected']:
        window=sum((word >> i & 1) << j for j,i in enumerate(EIGHTH_AXES))
        values=window_code(window,anchors)
        selected.append(sum((word >> i & 1) << j for j,i in enumerate(kept))+
                        sum(b << (len(kept)+j) for j,b in enumerate(values)))
    case=dict(case,selected=tuple(sorted(selected)),eighth_anchor_source_axes=tuple(anchors),
              eighth_anchor_roles=roles,representative_rule='retained_anchors_plus_binary_window_residual')
    if len(set(selected))!=256 or np.any(rows(case,selected)[2]):
        raise AssertionError('anchored chart changed the inverse semantics or coverage')
    if fold:
        from scripts.fold_required_chart import fold_required_chart
        case=fold_required_chart(case)
    return case

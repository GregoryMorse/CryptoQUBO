"""A coefficient-routing COPY cell, with no hidden variables.

For binary x,y,z,t, let C=x+y+z-xy-xz-yz. Then

 R=C+x(1-y)+(y-x)t
  =2x+y+z-2xy-xz-yz-xt+yt.

C is zero exactly when x=y=z and otherwise equals1. The additional
term is0 when x=y,1-t when x=1,y=0,and t when x=0,y=1.
Thus R>=C and has the SAME zero relation x=y=z,t arbitrary.
Replacing C by R beside a +3xt source term makes it +2xt+yt,
at the cost of one extra linear x and one extra negative xy.
The complete assembled coefficient envelope must still be checked.
"""


def copy_routing_cell_coefficients():
    """Order: x,y,z,t; xy,xz,xt,yz,yt,zt; constant."""
    return (2,1,1,0,-2,-1,-1,-1,1,0,0)


def copy_routing_delta(x,y,t):
    """Return the exact sparse change R-C, not an independent penalty."""
    if any(type(i) is not int or i<0 for i in (x,y,t)) or len({x,y,t})!=3:
        raise ValueError('three distinct counted ports required')
    return {x:1}, {tuple(sorted((x,y))):-1,tuple(sorted((x,t))):-1,tuple(sorted((y,t))):1}

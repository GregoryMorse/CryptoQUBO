"""Exact meet-in-the-middle for TWO multi-output count words, not individual bits.

The outside key is the FULL original truth remainder, not a hash/proxy.
Inside keys retain every distinct old-count syndrome. One representative
per exact pair of keys suffices for FEASIBILITY, not coefficient optimality.
All exposed digits of a selected word are physically charged.
"""
from itertools import combinations


def old_cover_table(columns,maximum):
    if (not 1<=len(columns)<=64 or not 0<=maximum<=4
            or any(type(v) is not int or not 0<v<1 << 128 for v in columns)):
        raise ValueError('bounded positive old-count coordinate bank required')
    table={0:0}
    for size in range(1,maximum+1):
        for indices in combinations(range(len(columns)),size):
            key=mask=0
            for i in indices:key^=columns[i];mask|=1 << i
            table.setdefault(key,mask)
    return table


def find_against(table,outside,inside,target_outside,target_inside,old_table,*,maximum_old):
    if not 0<=maximum_old<=4:raise ValueError('bounded old-state allowance required')
    bucket=table.get(outside^target_outside,{})
    for code,point in bucket.items():
        wanted=inside^code^target_inside;old=old_table.get(wanted)
        if old is None or old.bit_count()>maximum_old:continue
        if outside^point['outside']!=target_outside or inside^point['inside']^wanted!=target_inside:
            raise ValueError('literal outside/inside word join identity failed')
        return dict(other=point,old_mask=old)
    return None


def add(table,point):
    # NO projection collision can erase a vector: full truth remainders are
    # the dictionary keys, and every distinct inside coordinate is retained.
    key,code=point['outside'],point['inside']
    if type(key) is not int or key<0 or type(code) is not int or not 0<=code<1 << 128:
        raise ValueError('literal exact truth/coordinate keys required')
    bucket=table.setdefault(key,{})
    if code in bucket:return False
    bucket[code]=point
    return True

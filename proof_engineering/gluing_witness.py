"""Check rule maps against already-certified ordered GF(2) bases.

Completeness/equality of spaces must be checked upstream. This module never
treats reconstruction on a supplied list as a proof of its completeness.
"""
from meet_witness import _words, lincomb


def maps_check(n, left, right, overlap, parent, agree, split):
    if type(n) is not int or n < 0:
        return False
    if not all(_words(x,n) for x in (left,right,overlap,parent)):
        return False
    if any(len(x)>n for x in (left,right,overlap,parent)):
        return False
    if not (type(agree) is tuple and len(agree) == len(overlap)
            and type(split) is tuple and len(split) == len(parent)):
        return False

    def check(target, pair, both):
        if type(pair) is not tuple or len(pair)!=2:
            return False
        a,b = pair
        if not (_words((a,),len(left)) and _words((b,),len(right))):
            return False
        x,y = lincomb(a,left),lincomb(b,right)
        return (x==target and y==target) if both else ((x ^ y)==target)

    return (all(check(v,p,True) for v,p in zip(overlap,agree))
            and all(check(v,p,False) for v,p in zip(parent,split)))

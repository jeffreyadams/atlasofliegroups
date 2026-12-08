#!/usr/bin/env python3
"""Convert a batched preLeviTheta_nu preload file (preload_wits calling numatch_witness per record) to the
by-index witness format: each real form's K-type table is hashed once (K_type_indices) and its witness
records are stored by big_unitary_hash.nu_witnesses_by_index. Same loaded state, faster load.
usage: python3 convert_preload_wits_index.py old.at new.at"""
import sys
src, dst = sys.argv[1:3]
NEW_HELPER = '''set preload_wits([Param] ps, [int] ks, [int] hts, vec v) = void:
    big_unitary_hash.nu_witnesses_by_index(ps,ks,hts,v)
'''
s = open(src).read()
a = s.index("set preload_wits([Param] ps, [KType] ks, vec v) = void:\n")  # the old helper ends with its "od" line
b = s.index("\n       od\n", a) + len("\n       od\n")
assert "numatch_witness" in s[a:b]
s = s[:a] + NEW_HELPER + s[b:]
out = []
for l in s.split("\n"):
    if l.startswith("void: preload_wits(tempnuParams,tempKs,vec:"):
        l = l.replace("preload_wits(tempnuParams,tempKs,", "preload_wits(tempnuParams,tempKidx,tempKhts,", 1)
    out.append(l)
    if l.startswith("set tempKs = [KType]: ##["):
        out.append("set tempKidx = big_unitary_hash.K_type_indices(tempKs)")
        out.append("set tempKhts = for k in tempKs do height(k) od")
open(dst, "w").write("\n".join(out))

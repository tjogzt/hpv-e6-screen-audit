#!/usr/bin/env python3
# 58b — superscript spacing/punctuation cleanup for ACS style (attached, after period)
import re, sys
P = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/manuscript/merged_manuscript_v2.md"
t = open(P, encoding="utf-8").read()

n1 = len(re.findall(r"\s+(\^[\d,\u2013]+\^)", t))
t = re.sub(r"\s+(\^[\d,\u2013]+\^)", r"\1", t)
n2 = len(re.findall(r"(\^[\d,\u2013]+\^)\.", t))
t = re.sub(r"(\^[\d,\u2013]+\^)\.", r".\1", t)
open(P, "w", encoding="utf-8").write(t)
print(f"spaces removed: {n1}; periods swapped: {n2}")
assert re.search(r"\s(\^[\d,\u2013]+\^)", t) is None, "residual space before superscript"
print("OK")

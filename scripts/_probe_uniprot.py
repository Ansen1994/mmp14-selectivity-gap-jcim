#!/usr/bin/env python
# -*- coding: utf-8 -*-
import urllib.request

for acc in ["P03956", "P45452", "P50281"]:
    url = "https://rest.uniprot.org/uniprotkb/%s.fasta" % acc
    try:
        txt = urllib.request.urlopen(url, timeout=30).read().decode()
        print(acc, txt.splitlines()[0][:80], len(txt))
    except Exception as e:
        print(acc, "ERR", repr(e))

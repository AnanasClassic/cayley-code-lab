from pathlib import Path
import hashlib,json,random
import numpy as np
from prepare import rref
ROOT=Path(__file__).resolve().parent
def matrix():
    data=(ROOT/'matrices/QR200.txt').read_bytes()
    assert hashlib.sha256(data).hexdigest()==json.loads((ROOT/'case.json').read_text())['sha256']
    h=[int(s[::-1],2) for s in data.decode().splitlines()]
    reduced,pivot=rref(h,200)
    free=[j for j in range(200) if j not in pivot]
    cols=[sum(((row>>i)&1)<<k for k,row in enumerate(reduced)) for i in pivot+free]
    assert len(pivot)==len(free)==100 and cols[:100]==[1<<i for i in range(100)]
    return h,cols,pivot+free

def xor_indices(cols,indices):
    s=0
    for i in indices:s^=cols[i]
    return s

def bits(s):return [(s>>i)&1 for i in range(100)]
def read_queries():return json.loads((ROOT/'queries.json').read_text())

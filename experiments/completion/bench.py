import csv,json,random,time,sys
import torch
from common import *

from cayleypy import CayleyGraphDef,CayleyGraph,Predictor
from cayleypy.algo import BeamSearchAlgorithm
torch.set_num_threads(2)
torch.use_deterministic_algorithms(True)

def encode(s):
    return [v for bit in bits(s) for v in (bit,1-bit)]

def graph_for(cols,a):
    moves=[i for i in range(200) if i!=a]
    perms=[[j ^ ((cols[i]>>(j//2))&1) for j in range(200)] for i in moves]
    gd=CayleyGraphDef.create(perms,central_state=encode(0),name=f'QR200-anchor-{a}')
    graph=CayleyGraph(gd,device='cpu',random_seed=2741,bit_encoding_width=None)
    # Check every legal generator against its binary syndrome action.
    states=graph.get_neighbors_decoded(torch.tensor([encode(cols[a])]))
    expected=torch.tensor([encode(cols[a]^cols[i]) for i in moves])
    assert torch.equal(states,expected)
    return graph,moves

def check(path,start,moves,h,cols,perm,anchor,initial_mask):
    mask=initial_mask
    if path is None:return None
    ids=[moves[k] for k in path]
    assert anchor not in ids and xor_indices(cols,ids)==start
    for i in ids:mask^=1<<perm[i]
    assert mask>>perm[anchor]&1 and all((mask&r).bit_count()%2==0 for r in h)
    return f'{mask:050x}'


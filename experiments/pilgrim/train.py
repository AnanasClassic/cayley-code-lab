import os,time
import torch
from common import *
from cayleypy_pilgrim_model import Pilgrim
def model():return Pilgrim(state_size=107,hd1=96,hd2=64,nrd=1,dropout_rate=0,num_classes=2)
def train():
    h,cols,perm=matrix();rng=random.Random(51011);qs=read_queries()
    held={s for q in qs for s in [cols[q['anchor']],*(xor_indices(cols,q['route'][-d:]) for d in (1,4,8))]}
    states=[];labels=[];anchors=[]
    for _ in range(131072):
        a=rng.randrange(100,200);d=rng.randrange(1,17)
        moves=[k+(k>=a) for k in rng.sample(range(199),d)]
        s=xor_indices(cols,moves)
        if s in held:continue
        states.append(s);labels.append(d);anchors.append(a)
    # Below half the minimum distance, two distinct generator subsets cannot
    # produce the same syndrome with a shorter legal representation.
    blocks=np.array([(s & ((1<<64)-1),s>>64) for s in states],dtype='<u8')
    x=np.unpackbits(blocks.view(np.uint8),axis=1,bitorder='little')[:,:100]
    anchor_bits=((np.array(anchors)-100)[:,None]>>np.arange(7))&1
    x=torch.tensor(np.concatenate([x,anchor_bits],axis=1),dtype=torch.float32)
    y=torch.tensor(labels,dtype=torch.float32)
    torch.manual_seed(42791);torch.set_num_threads(2);torch.use_deterministic_algorithms(True)
    net=model();opt=torch.optim.AdamW(net.parameters(),lr=.001)
    begin=time.perf_counter()
    for epoch in range(12):
        for ix in torch.randperm(len(x)).split(1024):
            if len(ix)<2:continue
            opt.zero_grad(set_to_none=True);loss=(net(x[ix])-y[ix]).square().mean()
            loss.backward();opt.step()
    torch.save(net.eval().state_dict(),ROOT/'pilgrim.pt')
    print(dict(training=len(x),epochs=12,seconds=round(time.perf_counter()-begin,3)),flush=True)
if __name__=='__main__':train()

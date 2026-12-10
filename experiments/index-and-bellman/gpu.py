"""Fitted Bellman updates on a fixed bank of full successor sets."""
import time
started=time.monotonic()
import copy, json, os, sys, traceback
import numpy as np
import torch
from torch import nn
from run import TRAIN, OUT, directory, save, STEPS

def network(width):
    return nn.Sequential(nn.Linear(12,width),nn.ReLU(),nn.Linear(width,width),nn.ReLU(),nn.Linear(width,1))

@torch.no_grad()
def labels(target,batch,rank):
    child=batch[:,1:]
    valid=child[:,:,0]>=0
    stop=(child[:,:,0]*rank).round()
    saving=(target(child).squeeze(-1)*rank).clamp_min(0)
    saving=torch.minimum(saving,(stop-1).clamp_min(0))
    remaining=torch.where(child[:,:,2]>0,stop-saving,stop)
    future=1+remaining.masked_fill(~valid,torch.inf).amin(dim=1)
    parent=(batch[:,0,0]*rank).round()
    return (parent-future).clamp_min(0)/rank

def export(net,path):
    # C++ reads each output neuron's bias followed by its incoming weights.
    blocks=[torch.cat((layer.bias[:,None],layer.weight),dim=1).detach().cpu().numpy()
            for layer in net if isinstance(layer,nn.Linear)]
    tmp=path.with_suffix('.tmp')
    with tmp.open('w') as stream:
        print(len(blocks[0]),file=stream)
        for block in blocks:np.savetxt(stream,block,fmt='%.9g')
    tmp.replace(path)

def fit(index,width,pilot=False):
    name,seed=TRAIN[index]
    source=directory('collect',name,seed)
    data_file=source/'data.bin'
    rank=k=100
    collection=0
    if pilot:data_file=__import__('pathlib').Path('pilot/data.bin')
    else:
        info=json.loads((source/'result.json').read_text())
        rank,k=info['diagnostic'][-2:]
        collection=info['wall']+info['verification']
    dest=directory('gpu-pilot' if pilot else 'gpu',name,seed)/str(width)
    dest.mkdir(parents=True,exist_ok=True)
    if (dest/'done.json').exists():return
    start=time.monotonic()
    torch.manual_seed(seed)
    bank=torch.from_numpy(np.fromfile(data_file,dtype=np.float32).reshape(65536,k+1,12)).to('cuda')
    net=network(width).cuda()
    target=copy.deepcopy(net).eval()
    optimizer=torch.optim.Adam(net.parameters(),lr=.001,fused=True)
    resume=dest/'resume.pt'
    step=0
    prior=0
    if resume.exists():
        state=torch.load(resume,map_location='cpu',weights_only=True)
        net.load_state_dict(state['net'])
        target.load_state_dict(state['target'])
        optimizer.load_state_dict(state['optimizer'])
        torch.cuda.set_rng_state(state['rng'])
        step=state['step']
        prior=state['elapsed']
    end=256 if pilot else 128000
    losses=[]
    # Sample whole parent transitions. Padded children never participate in the minimum.
    while True:
        if step in STEPS or step==end or step%2000==0:
            torch.cuda.synchronize()
            elapsed=prior+time.monotonic()-start
            if step in STEPS or step==end:export(net,dest/f'{step}.net')
            loss=torch.stack(losses).mean().item() if losses else None
            if loss is not None and not np.isfinite(loss):raise ValueError('nonfinite loss')
            info=dict(name=name,seed=seed,width=width,step=step,seconds=elapsed,collection_seconds=collection,
                      startup_seconds=startup_seconds,
                      loss=loss,gpu=torch.cuda.get_device_name(),job=os.getenv('SLURM_JOB_ID'))
            if losses or step==0:save(dest/f'{step}.json',info)
            print(info,flush=True)
            losses.clear()
            torch.save(dict(net=net.state_dict(),target=target.state_dict(),optimizer=optimizer.state_dict(),
                            rng=torch.cuda.get_rng_state(),step=step,elapsed=elapsed),dest/'resume.tmp')
            (dest/'resume.tmp').replace(resume)
            if step==end:
                save(dest/'done.json',info)
                return
        batch=bank[torch.randint(len(bank),(128,),device='cuda')]
        y=labels(target,batch,rank)
        prediction=net(batch[:,0]).squeeze(-1)
        loss=nn.functional.smooth_l1_loss(prediction,y)
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        losses.append(loss.detach())
        step+=1
        if step%16==0:target.load_state_dict(net.state_dict())

if __name__=='__main__':
    pilot=sys.argv[1]=='pilot'
    print(torch.__version__,torch.cuda.get_device_name(),flush=True)
    startup_seconds=time.monotonic()-started
    failed=[]
    for i in ([0] if pilot else list(map(int,sys.argv[1:]))):
        for width in [64,256]:
            for attempt in range(2):
                try:
                    fit(i,width,pilot)
                    break
                except Exception:
                    traceback.print_exc()
            else:failed.append((i,width))
    print('process seconds',time.monotonic()-started,'failed',failed)
    if failed:raise SystemExit(1)

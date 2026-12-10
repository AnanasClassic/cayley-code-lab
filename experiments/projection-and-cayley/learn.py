"""Pilgrim walk supervision, fitted Bellman updates and replay from stock beam search."""
from graph import *
import copy,sys
import torch.nn.functional as F

PILOT=os.getenv('PILOT')=='1'
WARM=24 if PILOT else 8000
END=32 if PILOT else 24000
REFRESH=16 if PILOT else 1000
BATCH=64
DEVICE=os.getenv('DEVICE','cuda')
def dump(path,obj):
    tmp=path.with_suffix('.tmp')
    torch.save(obj,tmp)
    tmp.replace(path)

def walks(cols,free_ids,generator,count,max_length):
    # Uniform subset without replacement, excluding the anchor.
    a=torch.randint(80,(count,),generator=generator,device=DEVICE)
    length=torch.randint(1,max_length+1,(count,),generator=generator,device=DEVICE)
    keys=torch.rand(count,len(cols),generator=generator,device=DEVICE)
    keys.scatter_(1,free_ids[a,None],2.)
    order=keys.argsort(dim=1).argsort(dim=1)
    x=((order<length[:,None]).float()@cols).remainder(2)
    return x,a,length.float()

@torch.no_grad()
def backup(net,kind,x,a,free):
    # Pivot moves can be postponed. Only the anchor is forbidden.
    n=len(x)
    children=(x[:,None,:]-free[None,:,:]).abs()
    t=children.sum(2)
    anchors=a[:,None].expand(n,100).reshape(-1)
    estimate=predict(net,kind,children.reshape(-1,100),anchors,free).reshape(n,100)
    estimate=torch.minimum(estimate.clamp_min(1),t)
    estimate.scatter_(1,a[:,None],torch.inf)
    return torch.minimum(x.sum(1),1+estimate.amin(1))

def harvest(net,kind,name,seed,step,folder):
    frozen=copy.deepcopy(net).cpu().eval()
    xs=[];anchors=[];logs=[]
    for a in random.Random(seed+step).sample(range(80),2 if PILOT else 4):
        z,states=search(name,a,kind,16,32,frozen,collect=True)
        logs.append(z)
        x=torch.cat(states)
        xs.append(x)
        anchors.append(torch.full((len(x),),a))
    save(folder/f'paths-{step}.json',logs)
    return torch.cat(xs),torch.cat(anchors)

def train(name,seed,kind,mode):
    root=OUT/'models'/f'{name}-{seed}'/kind
    folder=root/mode
    folder.mkdir(parents=True,exist_ok=True)
    if (folder/'done.json').exists():return
    start=CLOCK()
    torch.manual_seed(seed)
    generator=torch.Generator(device=DEVICE).manual_seed(seed+(mode!='warm')*10000)
    net=model(kind).to(DEVICE)
    warm_seconds=0
    if mode!='warm':
        init=torch.load(root/'warm'/f'{WARM}.pt',map_location=DEVICE,weights_only=True)
        net.load_state_dict(init)
        warm_seconds=json.loads((root/'warm'/'done.json').read_text())['seconds']
    target=copy.deepcopy(net).eval()
    optimizer=torch.optim.AdamW(net.parameters(),lr=.001)
    cols,piv,free_ids=basis(name)
    columns=torch.tensor([bits(x,len(piv)) for x in cols],dtype=torch.float32,device=DEVICE)
    indices=torch.tensor(free_ids,device=DEVICE)
    free=columns[indices]
    bank=None
    step=0
    elapsed=0
    resume=folder/'resume.pt'
    if resume.exists():
        state=torch.load(resume,map_location='cpu',weights_only=True)
        net.load_state_dict(state['net'])
        target.load_state_dict(state['target'])
        optimizer.load_state_dict(state['optimizer'])
        generator.set_state(state['rng'])
        step=state['step']
        elapsed=state['elapsed']
        if state['bank'] is not None:bank=tuple(v.to(DEVICE) for v in state['bank'])
    end=WARM if mode=='warm' else END
    losses=[]
    while True:
        if step%REFRESH==0 or step==end:
            if DEVICE=='cuda':torch.cuda.synchronize()
            seconds=elapsed+CLOCK()-start
            loss=torch.stack(losses).mean().item() if losses else None
            if loss is not None and not np.isfinite(loss):raise ValueError('nonfinite loss')
            info=dict(name=name,seed=seed,kind=kind,mode=mode,step=step,seconds=seconds,
                      warm_seconds=warm_seconds,loss=loss,replay=len(bank[0]) if bank else 0,
                      device=torch.cuda.get_device_name() if DEVICE=='cuda' else DEVICE,job=os.getenv('SLURM_JOB_ID'))
            if losses or step==0:save(folder/f'{step}.json',info)
            if step in (0,2000,8000,end):dump(folder/f'{step}.pt',net.state_dict())
            dump(resume,dict(net=net.state_dict(),target=target.state_dict(),optimizer=optimizer.state_dict(),
                             rng=generator.get_state(),step=step,elapsed=seconds,bank=bank))
            print(info,flush=True)
            losses.clear()
            if step==end:
                save(folder/'done.json',info)
                return
            if mode=='own':
                new=tuple(v.to(DEVICE) for v in harvest(net,kind,name,seed,step,folder))
                bank=new if bank is None else tuple(torch.cat([a,b])[-32768:] for a,b in zip(bank,new))
        x,a,y=walks(columns,indices,generator,BATCH,16)
        if mode in ('td','own'):
            # Keep 1/4 short walk targets to constrain bootstrapping near zero.
            deep,anchors,_=walks(columns,indices,generator,48,40)
            if mode=='own':
                ids=torch.randint(len(bank[0]),(32,),device=DEVICE,generator=generator)
                deep[:32]=bank[0][ids].float()
                anchors[:32]=bank[1][ids]
            x[:48],a[:48]=deep,anchors
            y[:48]=backup(target,kind,deep,anchors,free)
        value=predict(net,kind,x,a,free)
        loss=F.smooth_l1_loss(value,y)
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        losses.append(loss.detach())
        step+=1
        if step%32==0:target.load_state_dict(net.state_dict())

if __name__=='__main__':
    name,seed=TRAIN[int(sys.argv[1])]
    failed=[]
    for kind in ['raw','context']:
        for mode in ['warm','walk','td','own']:
            for attempt in range(2):
                try:
                    train(name,seed,kind,mode)
                    break
                except Exception:traceback.print_exc()
            else:failed.append((kind,mode))
    if failed:raise SystemExit(str(failed))

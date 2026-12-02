from learning import *
def fit():
    torch.set_num_threads(2);torch.manual_seed(56712);torch.use_deterministic_algorithms(True)
    with np.load(ROOT/'examples.npz') as data:
        for name,family,epochs in [('numeric',Ranker,12),('raw',raw_model,12)]:
            x=torch.from_numpy(data[name]);model=family()
            opt=torch.optim.AdamW(model.parameters(),lr=.001)
            for e in range(1,epochs+1):
                for ix in torch.randperm(len(x)).split(64):
                    batch=x[ix].reshape(-1,x.shape[-1]).float()
                    vals=model(batch).reshape(-1,16);labels=torch.zeros(len(ix),dtype=torch.long)
                    loss=torch.nn.functional.cross_entropy(-vals,labels)
                    opt.zero_grad(set_to_none=True);loss.backward();opt.step()
                if e in (2,6,12):torch.save(model.state_dict(),ROOT/f'{name}{e}.pt')
if __name__=='__main__':fit()

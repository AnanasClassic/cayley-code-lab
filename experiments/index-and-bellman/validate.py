"""Numerical parity of CPU inference and Bellman targets, plus tiny exact codes."""
from gpu import network,labels,export,torch,np
from run import *
import tempfile

def check():
    torch.manual_seed(55)
    data=np.fromfile('pilot/data.bin',dtype=np.float32,count=32*101*12).reshape(32,101,12)
    for width in [64,256]:
        net=network(width)
        path=Path('pilot')/f'validation-{width}.net'
        export(net,path)
        x=data[:,0]
        values=subprocess.check_output(['./validate',str(path)],text=True,
            input='\n'.join(' '.join(map(str,row)) for row in x))
        np.testing.assert_allclose(np.fromstring(values,sep=' '),net(torch.tensor(x)).detach().numpy()[:,0],atol=2e-6)
        expected=[]
        predictions=net(torch.tensor(data[:,1:])).detach().numpy()[:,:,0]
        for row,pred in zip(data,predictions):
            stop=round(100*row[0,0])
            costs=[stop]
            for child,v in zip(row[1:],pred):
                if child[0]<0:continue
                t=round(child[0]*100)
                saving=min(max(100*v,0),max(0,t-1)) if child[2]>0 else 0
                costs.append(1+t-saving)
            expected.append((stop-min(costs))/100)
        np.testing.assert_allclose(labels(net,torch.tensor(data),100).numpy(),expected,atol=2e-6)
        for name in ['CT_5','CT_6','CT_9']:
            for method in ['idx:2:3:4:0','idx:3:3:2:1','span','net','hand']:
                out=subprocess.check_output(['./experiment','inputs/'+name+'.txt',method,'12','.15',str(path),'0'],text=True,timeout=8)
                for a in map(str.split,out.splitlines()):
                    if a[0]=='W':
                        best=int(a[2])
                        verify(name,best,list(map(int,a[3:])))
                assert META[name][2] and best==META[name][1],(name,method,best)
    print('Both widths, Bellman labels and 30 known-distance runs passed')
if __name__=='__main__':check()

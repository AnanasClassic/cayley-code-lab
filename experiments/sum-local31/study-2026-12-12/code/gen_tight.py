from pathlib import Path
src=Path('branch.cpp').read_text().replace('cap>30','cap>40')
a,b=src.index('    template<int RULE> inline int choose'),src.index('    template<int D,int RULE> void dfs')
src=src[:a]+Path('tight.inc').read_text()+ '\n'+src[b:]
src=src.replace('int c=choose<RULE>(b,t);','U P=0;int slack=0;int c=choose<D,RULE>(b,t,P,slack);')
src=src.replace('            opts[nopt]=v;', '''            if constexpr(RULE>=0){
                if(slack<=2 && !price<D,RULE>(v,P,slack))continue;
            }
            opts[nopt]=v;''')
pos=src.index('            case 0:')
rules=[*range(10),10,11,13,20,21,30,31,40,41,50,51,60,61,70,71,80,81,90,91]
src=src[:pos]+''.join('            case %s:run<D,%s>(lo,hi);break;\n'%(i,i)for i in rules)+src[src.index('            default:',pos):]
src=src.replace('        for(int i=0;i<m;i++)left[i]=L;', '''        for(int v=0;v<n;v++)for(int u=0;u<v;u++){
            int c=0;
            for(int l=0;l<J;l++)c+=neighbors[v][l]==neighbors[u][l];
            if(c>=2)throw runtime_error("4-cycle unsupported");
        }
        for(int i=0;i<m;i++)left[i]=L;''')
src=src.replace('level>=2 && level<=4 || level>=7','(level>=2 && level<=4) || level>=7')
Path('tight.cpp').write_text(src)

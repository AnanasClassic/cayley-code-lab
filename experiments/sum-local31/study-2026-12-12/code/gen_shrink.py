from pathlib import Path
src=Path('branch.cpp').read_text().replace('cap>30','cap>40').replace('static constexpr int N','static constexpr int N')
a,b=src.index('    template<int RULE> inline int choose'),src.index('    template<int D,int RULE> void dfs')
src=src[:a]+Path('shrink.inc').read_text()+ '\n'+src[b:]
src=src.replace('choose<RULE>(b,t)','choose<D,RULE>(b,t)')
pos=src.index('            case 0:')
src=src[:pos]+''.join('            case %s:run<D,%s>(lo,hi);break;\n'%(i,i)for i in [3,*range(7,22)])+src[src.index('            default:',pos):]
src=src.replace('        for(int i=0;i<m;i++)left[i]=L;', '''        if(rule==17||rule>=18){
            for(int v=0;v<n;v++)for(int u=0;u<v;u++){
                int c=0;
                for(int l=0;l<J;l++)c+=neighbors[v][l]==neighbors[u][l];
                if(c>=2)throw runtime_error("4-cycle unsupported by this rule");
            }
        }
        for(int i=0;i<m;i++)left[i]=L;''')
Path('shrink.cpp').write_text(src)

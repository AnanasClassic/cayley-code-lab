from pathlib import Path
src=Path('pack.cpp').read_text()
i=src.index('            case 0:')
src=src[:i]+'            case 31:run<D,31>(lo,hi);break;\n'+src[src.index('            default:',i):]
i=src.index('    template<int D,int RULE> void dfs')
src=src[:i]+Path('flow.inc').read_text()+src[i:]
src=src.replace('        int nopt=0;','''        int credit=1000000000;
        if(t>=startD && bound(t,b,c,credit)){cut[t]++;skipped[t]++;return;}
        int nopt=0;''')
src=src.replace('            opts[nopt]=v;', '''            if(store[t].cash[v]>credit)continue;
            opts[nopt]=v;''')
src=src.replace('        cout<<"P";', '''        cout<<"T";for(int j=1;j<=cap;j++)cout<<" "<<called[j]<<":"<<effort[j]<<":"<<skipped[j];cout<<endl;
        cout<<"P";''')
src=src.replace('s.rule=stoi(argv[4]);','s.rule=stoi(argv[4]);s.config();')
src=src.replace('build/pack','build/flow')
Path('flow.cpp').write_text(src)

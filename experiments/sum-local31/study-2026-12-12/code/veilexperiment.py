from suitegen import sub,Path
def build():
    s=Path("suite.cpp").read_text()
    s=sub(s,'flags>=256','flags>=512')
    s=sub(s,'        if(sparse){\n            via=restore?2:1;', '''        if(plan.flags&256){
            // Oracle diagnostic only. Its driver provides the original row
            // representation. All H constraints, including dense rows, remain.
            for(auto&v:h)if(v.wt()>=2 && v.wt()<=16){guide.push_back(v);degree+=v.wt();}
            if(guide.empty())throw logic_error("a visible guide was requested");
            degree/=n;via=5;sparse=true;
        }else if(sparse){
            via=restore?2:1;''')
    s=sub(s,'            q->runenergy(strategy,seed,move(guide));return;', '''            if(begins(strategy,"top-")&&!q->budget_bases){
                q->budget_bases=1024;q->limit=q->wall_target+90.;
            }
            q->runenergy(strategy,seed,move(guide));return;''')
    Path("veilsuite.cpp").write_text(s)
if __name__=="__main__":build()

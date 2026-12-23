"""Exact changes for three independent work ceilings in the matched test."""
from pathlib import Path
def build():
    s=Path('matched.cpp').read_text()
    s=s.replace('int fifo=0','double end_time=0.;\n    long long base_goal=0,fast_goal=0,full_goal=0;\n    int fifo=0')
    src='while(!timeup()&&bases<budget_bases&&best>1){'
    assert s.count(src)==1
    s=s.replace(src,'''while((elapsed()<end_time || bases<base_goal || quick<fast_goal || checks<full_goal)
              &&bases<budget_bases&&best>1){''')
    src='choose(way);singles_pairs();'
    assert s.count(src)==1
    s=s.replace(src,'''choose(way);singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-L);
            fast_goal=((400000000+chunk-1)/chunk)*chunk;
            base_goal=fast_goal/(16LL*bin(k-L));
            full_goal=checks+200000;
            limit+=100.;
        }''')
    s=s.replace('stats();','''if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("fixed work incomplete");
        stats();
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);''')
    Path('fair.cpp').write_text(s)
    sh=Path('match.sh').read_text().replace('matched.cpp','fair.cpp')
    sh=sh.replace('srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py','export FLOOR_WORK=1\nsrun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py')
    sh=sh.replace('date -u;hostname;',"""date -u;hostname;
g++ -dM -E -march=native -x c++ /dev/null | grep -E '__AVX512VPOPCNTDQ__|__POPCNT__'
""")
    Path('fair.sh').write_text(sh)
if __name__=='__main__':build()

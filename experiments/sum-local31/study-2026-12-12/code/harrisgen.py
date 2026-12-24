from pathlib import Path
from xmake import replace as sub
def main():
    s=Path("foldtest.cpp").read_text()
    s=sub(s,'#include "family.inc"','#include "harris.inc"\n#include "family.inc"')
    s=sub(s,'        if(method=="e-policy")fit_parameters();','        if(method.rfind("e-h",0)==0)star_config(method);\n        else if(method=="e-policy")fit_parameters();')
    s=sub(s,'            restart();update_counts();','            restart();update_counts();if(onStar)reset_star();')
    s=sub(s,'            int q=decrease(p[j]);q+=increase(f[i]);','''            int q;
            if(onStar)q=swap_star(p[j],f[i]);
            else {q=decrease(p[j]);q+=increase(f[i]);}''')
    s=sub(s,'                decrease(f[i]);increase(p[j]);continue;','''                if(onStar){
                    int reverse_delta=swap_star(f[i],p[j]);if(check&&reverse_delta!=-q)throw logic_error("inconsistent reversal");
                }else{decrease(f[i]);increase(p[j]);}continue;''')
    s=sub(s,'        if(budget_bases>0&&slots==8&&tau==18&&!toprule)','        if(getenv("QUOTA_FULL")&&budget_bases>0&&slots==8&&tau==18&&!toprule)')
    s=sub(s,'                validate_basis();','                validate_basis();audit_star();')
    s=sub(s,'            if(bases==budget_bases){','            if((bases&31)==1)stratify();\n            if(bases==budget_bases){')
    s=sub(s,'        finish();stats();','        cout<<"F star "<<stars<<" "<<n1sum<<" "<<n2sum<<" "<<n3sum<<" "<<truthSum<<char(10);\n        finish();stats();')
    Path('harris.cpp').write_text(s)
if __name__=="__main__":main()

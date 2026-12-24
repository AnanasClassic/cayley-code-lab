from atomgen import kernel,assemble,sub,Path
def make():
    s=assemble(kernel())
    s=sub(s,'prefer>5)','prefer>6)')
    s=sub(s,'            if(plan.prefer==5)apply=true;',"""            if(plan.prefer==5)apply=true;
            if(plan.prefer==6){
                if(via==1||via==2||via==3||20*localrank>23*expansion)apply=false;
                if(q->geo.bad>n/10||q->active0<24)apply=false;
            }""")
    return s
if __name__=="__main__":Path("geosearch.cpp").write_text(make())


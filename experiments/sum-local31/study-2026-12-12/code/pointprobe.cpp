// Sweep the singletons of a fixed number of fresh information sets.
// Only the starting distribution changes, including in the controls.
#define BUNDLE_LIBRARY
#include "projective.cpp"
struct Probe : Bundle{
    using Bundle::Bundle;
    template<int D> void repeat_sets(int count){
        for(int i=1;i<=count;i++){
            // Independent random requests are pivoted into the current table.
            // Greedy acceptance is independent of the particular representation.
            bases=i;synchronize<D>();
        }
    }
    void go_probe(int q,int v,int count){
        if(q<20||q>28||k>512||count<1)throw logic_error("unsupported single-row test");
        width=6;scheme=q;intensity=v;detect();configure_projective();
        if(r<=128)repeat_sets<2>(count);else if(r<=256)repeat_sets<4>(count);
        else if(r<=512)repeat_sets<8>(count);else repeat_sets<16>(count);
        if(schedule_count!=count||obligatory!=1LL*k*count||checks!=obligatory||count4||count2)throw logic_error("sweeps");
        stats();
        cout<<"F modes "<<mixed_initial<<" "<<whole_initial<<" "<<marks_total<<" "<<geo.bad<<char(10);
        cout<<"F valid "<<schedule_count<<" "<<missed<<" "<<overlap<<" "<<marks<<"\n";
    }
};
int main(int argc,char**argv){
    try{
        if(argc!=8)throw runtime_error("basisprobe H scheme intensity seed sweeps clock debug");
        cout<<setprecision(12);
        double start=stod(argv[6]);if(!start)start=now();
        auto solver=make_unique<Probe>(argv[1],stoull(argv[4]),start,180.);
        solver->check=stoi(argv[7])!=0;
        solver->go_probe(stoi(argv[2]),stoi(argv[3]),stoi(argv[5]));
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}

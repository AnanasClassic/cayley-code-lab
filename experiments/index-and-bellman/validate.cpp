#define VALIDATE_EXPORT
#include "experiment.cpp"
int main(int argc,char** argv){
    if(argc!=2)return 2;
    frozen.load(argv[1]);
    if(frozen.width==64)copy(frozen.weights.begin(),frozen.weights.end(),learner.net.w.begin());
    X f;
    while(cin>>f[0]){
        for(int i=1;i<F;i++)cin>>f[i];
        cout<<setprecision(10)<<frozen.predict(f)<<"\n";
    }
}

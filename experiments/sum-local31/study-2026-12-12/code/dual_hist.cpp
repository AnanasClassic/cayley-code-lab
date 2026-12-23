// Independent MacWilliams audit. Rows are computed from the original H
// in Python, without any dependencies on the tested C++ search code.
#include <cstdint>
#include <cstdio>
#include <stdexcept>
using namespace std;
template<int D>void read_and_run(int m,int d){
    unsigned long long row[22][D]{},y[D]{};
    for(int i=0;i<d;i++)for(int j=0;j<D;j++)if(scanf("%llx",&row[i][j])!=1)throw runtime_error("truncated dual data");
    int count[257]{};
    count[0]=1;
    for(int t=1;t<(1<<d);t++){
        int i=__builtin_ctz(t),weight=0;
        for(int j=0;j<D;j++){y[j]^=row[i][j];weight+=__builtin_popcountll(y[j]);}
        ++count[weight];
    }
    for(int i=0;i<=m;i++)if(count[i])printf("%d %d ",i,count[i]);
    puts("");fflush(stdout);
}
int main(){
    int m,d;
    while(scanf("%d%d",&m,&d)==2){
        if(m<1||m>256||d<0||d>22||d>m)return 2;
        if(m<=64)read_and_run<1>(m,d);
        else if(m<=128)read_and_run<2>(m,d);
        else if(m<=192)read_and_run<3>(m,d);
        else read_and_run<4>(m,d);
    }
}

// Fixed-basis audit: compare retention of the lightest triples under each rule.
#define main solver_main
#include "solver.cpp"
#undef main
int main(int argc,char** argv){
 if(argc!=2)return 2;
 readH(argv[1]);rng.seed(80121);endTime=limit=1e8;
 cout<<"basis,method,q,keep,eligible,retained,minimum,optimal,optimal_retained\n";
 for(int trial=0;trial<8;trial++){
  fresh();vector<int> ids(k);iota(ids.begin(),ids.end(),0);
  auto triples=halves(ids,3);int opt=n+1;
  for(auto &t:triples)opt=min(opt,wt(t.x));
  for(int q:{1,2,4,8,16,32}){
   B m;for(int z=0;z<q;z++)m|=projection(3);
   for(string kind:{"inter","vote","random","safe"}){
    for(int keep:{10,25,50,100}){
     if((kind=="inter"||kind=="safe")&&keep!=100)continue;
     if(kind=="safe"&&q!=1)continue;
     B selected;
     if(kind=="vote"||kind=="random"){
      auto candidates=ids;shuffle(candidates.begin(),candidates.end(),rng);auto v=rankCols(candidates,Config(kind+":3:3:"+to_string(q)+":"+to_string(keep)));
      for(int i:v)selected.set(i);
     }
     int kept=0,total=0,hits=0;
     int incumbent=n+1;for(auto x:G)incumbent=min(incumbent,wt(x));
     for(auto &t:triples){
      bool ok=true;
      if(kind=="inter")ok=(t.x&m).none();
      else if(kind=="safe"){
       int b=3;for(int i=0;i<r;i+=3){
        bool nz=false;for(int j=i;j<min(i+3,r);j++)nz|=t.x[piv[j]];
        b+=nz;
       }
       ok=b<incumbent;
      }else for(int i:t.ids)ok&=selected[i];
      bool good=wt(t.x)==opt;total+=good;kept+=ok;hits+=ok&&good;
     }
     if(kind=="safe"&&opt<incumbent&&hits!=total)return 3;
     cout<<trial<<","<<kind<<","<<q<<","<<keep<<","<<triples.size()<<","<<kept<<","<<opt<<","<<total<<","<<hits<<"\n";
    }
   }
  }
 }
}

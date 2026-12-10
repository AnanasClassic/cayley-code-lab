void selftest(){
    rng.seed(123);
    for(int bits=1;bits<=8;bits++)for(int trial=0;trial<100;trial++){
        Ids sig(9);
        for(int& v:sig)v=rng()%(1<<bits);
        for(int p:{2,3})for(int b:{0,1})for(int u:{3,4,8}){
            B expected;
            for(int mask=1;mask<512;mask++)if(__builtin_popcount(mask)==p){
                int z=0;
                for(int i=0;i<9;i++)if(mask>>i&1)z^=sig[i];
                int t=__builtin_popcount(z);
                if(t<=b&&p+t<u)expected|=B(mask);
            }
            assert(expected==participants(sig,bits,p,b,u));
        }
    }
    // Every index survives with changing partners, no pair survives both.
    assert((participants({0,0,1,1},1,2,0,9)&participants({0,1,0,1},1,2,0,9))==B(15));
    n=9;r=6;k=3;G={B(60+64),B(51+128),B(15+256)};
    H.clear();
    for(int i=0;i<6;i++)H.push_back(B((1<<i)|((60>>i&1)<<6)|((51>>i&1)<<7)|((15>>i&1)<<8)));
    best=999;limit=endTime=1e6;
    span_search(B(7),false);
    assert(best==3&&bestword==B(448));
    cerr<<"projection oracle, changing partners and exact span passed\n";
}

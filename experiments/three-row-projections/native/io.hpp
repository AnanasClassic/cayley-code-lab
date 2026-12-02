#pragma once
#include "kernels.hpp"
struct Input {Basis b;Model net;};
Input read_input(){
    Input x{};int r,k;std::cin>>r>>k;if(r!=K||k!=K)throw std::runtime_error("QR200 expected");
    for(int i=0;i<N;++i)x.b.perm[i]=i;
    for(auto& col:x.b.col){std::string h;std::cin>>h;col=0;for(char c:h)col=(col<<4)|(c<='9'?c-'0':c-'a'+10);}
    for(auto& w:x.net.weights)std::cin>>w;
    return x;
}

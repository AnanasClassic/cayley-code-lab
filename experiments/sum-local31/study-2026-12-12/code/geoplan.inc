        vector<LocalStructure::Basis> base(N0);
        vector<int> direct,request,backup;
        if(locmode==9){
            vector<int> quota=geo.ranks;
            vector<GeoBlocks::Set> flats(N0);
            for(auto&group:geo.per){
                vector<int> idx=group;
                shuffle(idx.begin(),idx.end(),policy_rng);
                for(size_t j=0;j<group.size();j++){
                    int i=idx[j],s=geo.ranks[group[j]];
                    quota[i]=s;auto&list=geo.parts[i].winners[s];
                    flats[i]=list[policy_rng()%list.size()];
                }
            }
            for(int pass=0;pass<2;pass++)for(int x:points){
                int v=geo.component[x];
                if(GeoBlocks::in(flats[v],geo.mask[x])!=(pass==0))continue;
                if(!base[v].insert(geo.mask[x],x))continue;
                direct.push_back(x);
                if(!pass)request.push_back(x);
                else backup.push_back(x);
            }
            if(int(request.size())!=k)throw logic_error("partial count");
            if(check){
                vector<int> cnt(N0);
                for(int x:request)cnt[geo.component[x]]++;
                if(quota!=cnt)throw logic_error("wrong partial quotas");
            }
            request.insert(request.end(),backup.begin(),backup.end());
        }else{
            for(int x:points)if(base[geo.component[x]].insert(geo.mask[x],x))direct.push_back(x);
            if(locmode==0||locmode==1||locmode==8)request=direct;
            else{
                vector<int> order(N0);iota(order.begin(),order.end(),0);
                shuffle(order.begin(),order.end(),policy_rng);
                vector<int> take=localwant;
                for(int v:order){
                    auto&u=geo.parts[v];
                    for(int j=0;j<u.p;j++){
                        int x=base[v].positions[j];
                        if(locmode==2)request.push_back(x);
                        else if(take[u.type]){request.push_back(x);--take[u.type];}
                        else backup.push_back(x);
                    }
                }
                if(locmode!=2){
                    if(int(request.size())!=k)throw logic_error("initial count mismatch");
                    shuffle(request.begin(),request.end(),policy_rng);
                    shuffle(backup.begin(),backup.end(),policy_rng);
                    request.insert(request.end(),backup.begin(),backup.end());
                }
            }
        }
        if(int(direct.size())!=geo.dims||request.size()!=direct.size())throw logic_error("basis extraction");

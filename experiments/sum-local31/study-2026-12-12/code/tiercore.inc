    U storage=0,from=0,until=0,touched=0,emitted=0,skip=0;
    int passes=0;
    inline bool consume(K z){
        if(visits==until && 2*price!=D && price==plans[0].price){why="range";return true;}
        U no=visits++;emitted++;
        if(skip){--skip;return false;}
        if(deadline && !(touched&4095) && elapsed()>=deadline){why="time";return true;}
        if(touched>=limit){why="record";return true;}
        ++touched;
        auto&q=table.slot(z);
        if(q.pos){
            ++collisions;
            if(q.wt+price<best){
                update(from+q.pos-1,no,z);
                why="hit";return true;
            }
        }
        // Exactly the first range in this pass is ever inserted.
        if(no<until && !q.pos){
            check(no>=from && no-from<(1ull<<30),"window id");
            if(!table.insert(q,z,I(no-from+1),price))throw runtime_error("planned capacity");
        }
        return false;
    }


from pathlib import Path
src=Path('cycles.cpp').read_text()
i,j=src.index('struct Bucket{'),src.index('struct Exact{')
s=src[:i]+Path('bucket.inc').read_text()+'\n'+src[j:]
s=s.replace('int hlen=rest/2,c=first(s);','''// Let the indexed arm be longer. It is shared by many complements.
        // An even circumference means both arms still end on the same side.
        int maxarm=m<=5?10:(m==6?9:8);
        int hlen=min(rest-1,max(rest/2,min(maxarm,d/2-1))),c=first(s);
        int lookup=rest-hlen;''')
s=s.replace('paths(0,0,hlen,0,b,b+1,0,0,','paths(0,0,lookup,0,b,b+1,0,0,')
s=s.replace('unpack(x,hlen,offset,y);','unpack(x,lookup,offset,y);')
s=s.replace('        if(rest<=10){','        if(rest<=10){')
# A zero hash function is an expensive completeness test on small lifts.
s=s.replace('    U a=U(s),b=U(s>>64);','#ifdef CONSTANT_KEY\n    return 0;\n#endif\n    U a=U(s),b=U(s>>64);')
Path('bridge.cpp').write_text(s)

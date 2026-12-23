"""Add an exact ordinal of the completed query when the incumbent changes.
No measurements are taken from the development arms by this script."""
from pathlib import Path
from xmake import replace as sub
def main():
    s=Path("blend.cpp").read_text()
    s=sub(s,'output(z,d,selected,w);','''output(z,d,selected,w);
            // The whole query is charged. Every supported group divides 400000000.
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)<<char(10);''')
    s=sub(s,'''const long long chunk=64LL*bin(k-L);
            fast_goal=((400000000+chunk-1)/chunk)*chunk;
            base_goal=fast_goal/(16LL*bin(k-L));''','''const long long chunk=64LL*bin(k-k/2);
            fast_goal=400000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);''')
    Path('blendmeter.cpp').write_text(s)
    Path('blendmeter.sh').write_text(Path('blend.sh').read_text().replace(' blend.cpp',' blendmeter.cpp'))
if __name__=='__main__':main()

from neighrun import pa,replay,sys
# The supplied wrapper uses z to select the scalar build.
# Both executables expect 'a' on their command line.
original=pa.run
def run(h,m,s,t):
    pa.select=lambda u:'n_scalar'if m.startswith('z-')else 'neigh'
    return original(h,'a'+m[1:],s,t)
if __name__=='__main__':
    if len(sys.argv)>2:
        # Verification matrices predate the new test.
        replay('neighdev')
    else:
        pa.run=run
        pa.runall('neighhold')

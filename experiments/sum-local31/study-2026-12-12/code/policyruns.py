from pilot import make,names,META
def policies():
    pub=[h for h in names("public") if META[h]['k']>=60 and META[h]['n']<=512 and META[h]['n']-META[h]['k']>=64]
    make("diag",names('val')+pub,range(999991,999994),['diag'],6,775111)
    methods=['blank','vote','joint','mix','tail','branch','rl','rand-0-15-4','perm-0-15-4','mlp-0-15-4','sum-0-15-4','sd-0-14-4-50-1']
    make("policy",names('val')+pub,range(999991,999994),methods,2,775112)
if __name__=="__main__":policies()

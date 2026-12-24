from pathlib import Path
src=Path('pack.cpp').read_text()
s=src.replace('N=1024,M=512','N=2048,M=768').replace('bool found=false','bool linear=true,found=false')
s=s.replace('if(c>=2)throw runtime_error("4-cycle unsupported");','if(c>=2)linear=false;')
s=s.replace('if(slack<=((RULE>=50&&RULE<70)?1:2) && !price<D>(v,P,slack))continue;', 'if(linear && slack<=2 && !price<D>(v,P,slack))continue;')
s=s.replace('root<b&&!found','root<b').replace('            if(found)break;','')
s=s.replace('(found?"WORD":"EXCLUDED")','"COMPLETE"')
a,b=s.index('            case '),s.index('            default:',s.index('            case '))
s=s[:a]+'            case 31:run<D,31>(lo,hi);break;\n'+s[b:]
Path('allwords.cpp').write_text(s)

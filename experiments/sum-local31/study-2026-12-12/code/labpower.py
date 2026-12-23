"""Temporary power guard for explicitly named instances of our measurements."""
from pathlib import Path
import subprocess,os,signal,time,datetime,sys
def current():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()
def power():
    msg=subprocess.check_output(['/usr/bin/pmset','-g','batt'],text=True,timeout=10)
    s=msg.splitlines()[0]
    return ('battery'if 'Battery Power'in s else 'mains' if 'AC Power'in s else 'unknown')
def info(pid,expect):
    out=subprocess.run(['/bin/ps','-ww','-p',str(pid),'-o','lstart=,args='],capture_output=True,timeout=10,text=True)
    s=out.stdout.strip()
    if not s or not s.endswith(' ../.venv/bin/python -u '+expect):return ''
    return s
def main(data):
    ids={int(p):job for p,job in zip(data,['bpqueue.py 0','bpqueue.py 1','pairedmac.py run','gapopen.py run','wakepair.py'])if int(p)>0}
    assert ids and len(ids)<=5
    initial={p:info(p,job)for p,job in ids.items()}
    active={p for p in ids if initial[p]}
    print(current(),'checked project processes',sorted(active),flush=True)
    paused=set()
    def resume():
        for p in sorted(paused.copy()):
            if info(p,ids[p])==initial[p]:
                try:os.kill(p,signal.SIGCONT)
                except ProcessLookupError:pass
                print(current(),'resume',p,ids[p],flush=True)
            paused.remove(p)
    try:
        # A short check here prevents idle work when a laptop is unplugged.
        # Timed pairs that cross a pause are handled by wakepair.py.
        t0=time.time();old=None
        while active and time.time()-t0<16*3600:
            s=power()
            if s!=old:print(current(),'state',s,flush=True)
            if s=='mains' and old==s and paused:resume()
            for p in sorted(active.copy()):
                if info(p,ids[p])!=initial[p]:
                    active.remove(p);paused.discard(p);continue
                if s=='battery' and old==s and p not in paused:
                    try:
                        os.kill(p,signal.SIGSTOP)
                        paused.add(p);print(current(),'pause',p,ids[p],flush=True)
                    except ProcessLookupError:active.remove(p)
            old=s
            time.sleep(24)
    finally:resume()
if __name__=='__main__':main(sys.argv[1:])

"""Time-uniform risk bounds for bounded-weight span and minimum distance.

No distribution is assumed on the input code. Each projection has to be a
fresh uniform subset, conditional on the past. This module does not turn a
seeded generator into an independent source. Driver and replay in certify.py.
"""
from functools import lru_cache
from fractions import Fraction
from math import comb

SCALE=1<<192

@lru_cache(maxsize=16384)
def chance(n,d,m,a):
    """Exact probability that a fixed weight-d word has <=a visible ones."""
    if not(0<=m<=n and 0<=d<=n and a>=0):raise ValueError((n,d,m,a))
    if min(m,d)<=a:return Fraction(1)
    if d>n-m+a:return Fraction(0)
    return Fraction(sum(comb(m,i)*comb(n-m,d-i)for i in range(a+1)),comb(n,d))

def ceildiv(x,y):return -(-x//y)
def advance(risk,p,stake,complete):
    """Outward-rounded multiplier of the inverse betting process.

    None means no further evidence with this stake. A full, deterministic
    round supersedes that case. An incomplete round never gets full credit.
    """
    if not 0<=stake<=1:raise ValueError(stake)
    if risk==0 or (complete and p==1):return 0
    if risk is None or (not complete and stake==1):return None
    q=(1-stake*p) if complete else (1-stake*p)/(1-stake)
    return ceildiv(risk*q.numerator,q.denominator)

def stop(risk,alpha,growth=0):
    return risk is not None and risk*(growth+1)*alpha.denominator<=SCALE*alpha.numerator

class Evidence:
    """A stream for one target. A user reporting several streams must split alpha."""
    def __init__(self,n,r,D,start,sum0,mode='span',alpha=Fraction(1,100),stake=Fraction(99,100),coverage=chance):
        if not(1<=n<=1024 and 0<=start<=r<=n and 1<=D<=n and start<=sum0<=D*start):raise ValueError("state")
        if mode not in ('span','profile','minimum'):raise ValueError("goal")
        if not 0<alpha<1 or not 0<stake<=1:raise ValueError("risk or stake")
        if not isinstance(alpha,Fraction) or not isinstance(stake,Fraction):raise TypeError("use Fraction")
        self.n=n;self.r=r;self.D=D;self.mode=mode;self.alpha=alpha;self.stake=stake
        self.coverage=coverage
        self.rank=start;self.area=(D+1)*start-sum0
        self.begin=self.area if mode=='profile' else start
        # A logical sure condition for a profile is r independent weight-1
        # words. Rank r by itself only certifies the final threshold.
        self.deterministic=(self.area==r*D if mode=='profile' else start==r if mode=='span' else not r)
        self.risk=SCALE;self.growth=0;self.serial=0
        self.first=0 if self.deterministic else None;self.basic=self.first
        self.upper=0 if self.deterministic else SCALE
        self.baseline=D*r-self.begin if mode=='profile' else r-self.begin if mode=='span' else 1
        self.curve={} # inverse processes only for currently relevant d in minimum mode
        self.lower=1;self.sure_lower=1
        self.aborted=0;self.best=n+1
    def initial(self,best):
        self.best=best
        if self.mode=='minimum':
            if (self.rank==0)!=(best==self.n+1):raise ValueError("pilot")
            if best==1:self.deterministic=True;self.first=self.basic=self.upper=0
            self.curve={d:SCALE for d in range(1,min(self.D+1,best))}
        return self
    def update(self,m,a,complete,rank,weight_sum,best,stake=None):
        """Use a stake set before drawing the mask, regardless of completion."""
        st=self.stake if stake is None else stake
        if not isinstance(st,Fraction) or not 0<st<=1:raise ValueError("stake")
        area=(self.D+1)*rank-weight_sum
        if not(self.rank<=rank<=self.r and self.area<=area<=self.D*rank and rank<=weight_sum<=self.D*rank and 1<=best<=self.best):
            raise ValueError("impossible update")
        self.rank=rank;self.area=area;self.serial+=1;self.aborted+=not complete
        self.best=best
        if self.mode=='minimum':
            # Only the true (fixed) minimum is needed in the error proof.
            # If a lower endpoint were to exceed a newly found word, the
            # old claim has been refuted and must be recorded, never hidden.
            if best<self.lower:raise ArithmeticError("previous lower endpoint contradicted")
            for d in range(self.lower,min(best,self.D+1)):
                self.curve[d]=advance(self.curve[d],self.coverage(self.n,d,m,a),st,complete)
                if stop(self.curve[d],self.alpha):self.lower=d+1
            if complete:
                while self.sure_lower<min(best,self.D+1) and self.coverage(self.n,self.sure_lower,m,a)==1:
                    self.sure_lower+=1
            endpoint=min(best,self.D+1)
            self.sure_lower=min(best,self.sure_lower)
            self.deterministic=self.sure_lower==endpoint
            self.risk=0 if endpoint==1 else self.curve[endpoint-1]
            self.upper=min(self.upper,SCALE if self.risk is None else self.risk)
            if self.lower>=endpoint and self.first is None:self.first=self.basic=self.serial
            return self
        self.growth=(area if self.mode=='profile' else rank)-self.begin
        self.risk=advance(self.risk,self.coverage(self.n,self.D,m,a),st,complete)
        self.deterministic|=(self.area==self.D*self.r if self.mode=='profile'else rank==self.r) or self.risk==0
        if self.deterministic:self.upper=0
        elif self.risk is not None:self.upper=min(self.upper,self.risk*(1+self.growth))
        if self.first is None and (self.deterministic or stop(self.risk,self.alpha,self.growth)):
            self.first=self.serial
        if self.basic is None and (self.deterministic or stop(self.risk,self.alpha,self.baseline-1)):
            self.basic=self.serial
        return self
    def report(self):
        # A bound for the crossing threshold, not a posterior probability.
        return dict(goal=self.mode,rounds=self.serial,aborted=self.aborted,
            reached=self.first is not None,first=self.first,fixed_first=self.basic,
            deterministic=self.deterministic,observed_growth=self.growth,
            lower=self.lower if self.mode=='minimum' else None,
            exact_lower=self.sure_lower if self.mode=='minimum' else None,
            upper_rounded_1e18=ceildiv(self.upper*10**18,SCALE),
            bound_num=self.upper,bound_den=SCALE)


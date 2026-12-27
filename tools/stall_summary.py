#!/usr/bin/env python3
"""Condense the output of `examples/stall_fit.rs` (files as arguments): per variant and group
mean and RMS deviation of the maximum lift [%], of the lift and of the drag [%]."""

import collections
import math
import sys

R=collections.OrderedDict()
for f in sys.argv[1:]:
    for l in open(f):
        if l.startswith('variant;'): continue
        v,r=l.rstrip('\n').split(';'); R.setdefault((f,v),[]).append(r.split(','))
def rm(w):  # list of (rms,n)
    n=sum(k for _,k in w); return math.sqrt(sum(a*a*k for a,k in w)/n) if n else float('nan')
def mn(w):
    n=sum(k for _,k in w); return sum(a*k for a,k in w)/n if n else float('nan')
for (f,v),rows in R.items():
    print(f"== {f} {v}")
    groups=[('all',lambda r:True)]
    if rows[0][2]!='':
        groups+=[('Re<=1.5',lambda r:float(r[1])<=1.6),('Re2-4',lambda r:1.6<float(r[1])<5),('Re5-12',lambda r:float(r[1])>=5)]
        groups+=[(n,(lambda n:lambda r:r[0]==n)(n)) for n in sorted({r[0] for r in rows})]
    else:
        groups=[('E387ltpt',lambda r:r[0]=='e387_ltpt'),('E387uiuc',lambda r:r[0]=='e387_uiuc'),('UIUC',lambda r:'uiuc' in r[0]),('UIUCflap',lambda r:'flap5' in r[0] or 'flap10' in r[0]),('0012',lambda r:'0012' in r[0])]
    for n,g in groups:
        S=[r for r in rows if g(r)]
        if not S: continue
        M=[float(r[2]) for r in S if r[2]]; s=''
        if M:
            bad=sum(r[4]=='0' for r in S)
            s=f"CLmax mean {sum(M)/len(M):+6.1f} rms {rm([(m,1) for m in M]):5.1f} max {max(M,key=abs):+6.1f} da {sum(float(r[3]) for r in S if r[3])/len(M):+5.1f} unsure {bad} it {sum(int(r[5]) for r in S if r[5]):6d} |"
        cl=[(float(r[6]),float(r[7]),int(r[8])) for r in S if int(r[8])]; cd=[(float(r[9]),float(r[10]),int(r[11])) for r in S if int(r[11])]
        print(f"{n:26s}{s} dCL {mn([(a,c) for a,_,c in cl]):+.3f}/{rm([(b,c) for _,b,c in cl]):.3f} dCD {mn([(a,c) for a,_,c in cd]):+5.1f}/{rm([(b,c) for _,b,c in cd]):4.1f} n{sum(c[2] for c in cd)}")

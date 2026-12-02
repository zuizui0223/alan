"""Verify the committed five-year pulse trajectories, using original transcriptions."""
import ast
import csv
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/"docs/ALAN_COMPADRE_SEVEN_MATRIX_PILOT_20261202.md"
OUTPUT=ROOT/"results/compadre_pulse_memory_20261202.csv"
def run():
    data=ast.literal_eval("["+SOURCE.read_text().split("DATA=[",1)[1].split("\n]\n",1)[0]+"]")
    rows=[]
    for sp,_,pop,mid,reported,nseed,nflower,aa,fs in data:
        A=np.array(aa,float);F=np.zeros_like(A)
        for i,j,x in fs:F[i,j]=x
        U=A-F
        assert np.all(U>=0)
        v=np.ones(len(A))/len(A)
        for _ in range(2000):
            w=A@v;v=w/w.sum()
        assert abs((A@v).sum()-reported)<2e-5
        ua=U.copy();ua[:,:nseed]=0
        bank=np.zeros_like(U);bank[:nseed,:nseed]=U[:nseed,:nseed]
        exit=np.zeros_like(U);exit[nseed:,:nseed]=U[nseed:,:nseed]
        def project(E,q,start,end):
            B=A-q*E;assert np.min(B)>=0
            a=v.copy();z=v.copy();r=[]
            for t in range(1,41):
                a=A@a;z=(B if start<=t<=end else A)@z
                r.append([z[nseed:].sum()/a[nseed:].sum(),z[-nflower:].sum()/a[-nflower:].sum(),
                    z[:nseed].sum()/a[:nseed].sum() if nseed else None,z.sum()/a.sum()])
            return r
        scenarios=[("F_early_5y",F,.13,1,5),("F_late_5y",F,.13,6,10),("F_chronic_10y",F,.13,1,10)]
        target=project(F,.13,1,5)[4][0]
        if project(ua,1,1,5)[4][0]<=target+1e-10:
            lo,hi=0.,1.
            for _ in range(60):
                q=(lo+hi)/2
                if project(ua,q,1,5)[4][0]>target:lo=q
                else:hi=q
            q=(lo+hi)/2
            assert abs(project(ua,q,1,5)[4][0]-target)<1e-8
            scenarios.append(("U_active_early_5y_matched",ua,q,1,5))
        if nseed:
            scenarios.extend([("U_bank_early_5y",bank,.13,1,5),("U_exit_early_5y",exit,.13,1,5)])
        for k,E,q,start,end in scenarios:
            for t,r in enumerate(project(E,q,start,end),1):
                rows.append([mid,sp,pop,nseed,k,q,start,end,t,*r])
    return rows
if __name__=="__main__":
    rows=run()
    with OUTPUT.open() as f: archived=list(csv.reader(f))[1:]
    assert len(rows)==len(archived)==1440
    for row,old in zip(rows,archived):
        for x,y in zip(row,old):
            if x is None: assert y==""
            elif isinstance(x,str):assert x==y
            else:assert np.isclose(float(x),float(y),rtol=1e-8,atol=1e-9)
    print("1,440 pulse-trajectory rows reproduced")

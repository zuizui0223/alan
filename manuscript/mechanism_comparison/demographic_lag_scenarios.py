"""Illustrative equilibrium two-stage demographic model; not COMPADRE estimates."""
import numpy as np
import csv
from itertools import product
from pathlib import Path

def model(s,b,c,g=.2):
    B=b*(1-g)
    F=(1-s)*(1-c)*(1-B)/g
    C=(1-s)*c
    A=np.array([[B,F],[g,s+C]])
    v=np.array([F/(1-B),1.])
    assert np.allclose(A@v,v)
    return A,v

def trajectory(s,b,c,kind,q=.13):
    A,v=model(s,b,c)
    M=A.copy()
    if kind=="fertility": M[0,1]*=1-q
    elif kind=="adult_survival": M[1,1]-=q*s
    elif kind=="recruitment": M[1,0]*=1-q
    else: raise ValueError(kind)
    assert (M>=0).all()
    return [float((np.linalg.matrix_power(M,t)@v)[1]) for t in (1,3,5,10,20)]

def run():
    rows=[]
    for s,b,c,q,kind in product([0,.5,.9,.98],[0,.5,.8],[0,.5],[.05,.13,.3],["fertility","adult_survival","recruitment"]):
        if s==0 and c>0: continue
        values=trajectory(s,b,c,kind,q)
        rows.append([s,b,c,q,kind,*values])
    path=Path(__file__).with_name("demographic_lag_scenarios.csv")
    with path.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["adult_survival","seed_bank_survival","clonal_replacement_fraction","relative_perturbation","mechanism","year1","year3","year5","year10","year20"]);w.writerows(rows)
    print(len(rows), "illustrative scenarios")
if __name__=="__main__": run()

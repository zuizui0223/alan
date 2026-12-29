"""Landscape patch metrics in closed local square; no site coordinates exported."""
import numpy as np,pandas as pd
from scipy.ndimage import label,distance_transform_edt
from pixels import read,x,R
from pathlib import Path
import sys

from geometry import metrics

def run():
    first,last=read(2000),read(2020); rows=[]
    # Private checkpoint: binary wet cover masks in unreferenced local pixel grid,
    # anonymous IDs and pixel geometry only. No geographic coordinates.
    for c,idx in x.groupby('c').indices.items():
        d=x.iloc[idx]
        packed={}
        for year,im in [(0,first),(1,last)]:
            for key,lo in [('main',112),('wide',100)]:
                packed[key+str(year)]=np.packbits(((im[idx]>=lo)&(im[idx]<=148)).reshape(len(idx),-1),axis=1)
        np.savez_compressed(f'patch_mask_{c}.npz',j=d.j.to_numpy(),dx=111320*.00025*np.cos(np.radians(d.lat.to_numpy())),dy=111320*.00025,side=2*R+1,**packed)

    # identical 30m wet class and square as previous full_context.
    specs=[('main',500,112,148,8,1),('wide',500,100,148,8,1),('near',250,112,148,8,1),
           ('rook',500,112,148,4,1),('no_single',500,112,148,8,2)]
    for r in x.itertuples():
        dx=111320*.00025*np.cos(np.radians(r.lat));dy=111320*.00025
        off=np.arange(-R,R+1)
        for name,rad,lo,hi,adj,minpixels in specs:
            mask=(abs(dx*off[None,:])<=rad)&(abs(dy*off[:,None])<=rad)
            a,b=[(im[r.Index]>=lo)&(im[r.Index]<=hi) for im in (first,last)]
            conn=np.ones((3,3)) if adj==8 else np.array([[0,1,0],[1,1,1],[0,1,0]])
            ha=dx*dy/1e4
            rows.append([r.c,r.j,name,(a&mask).sum()*ha,(a&~b&mask).sum()*ha,(~a&b&mask).sum()*ha,
                         *metrics(a,mask,dx,dy,conn,minpixels),*metrics(b,mask,dx,dy,conn,minpixels)])
    cols='country j variant veg0 vegloss veggain'.split()+[f'{k}{yr}' for yr in [0,1] for k in ['total','largest','eca','relative','n','gap']]
    z=pd.DataFrame(rows,columns=cols)
    assert not z.duplicated(['country','j','variant']).any()
    for c,g in z.groupby('country'):
        prev=pd.read_csv(f'fragment_{c}.csv')
        for name,pre in [('main','veg'),('wide','wide')]:
            v=g[g.variant==name].merge(prev,on=['country','j'],validate='1:1',suffixes=('','_prev'))
            for k in ['0','loss','gain']:
                col='veg'+k; reference=pre+k+('_prev' if pre=='veg' else '')
                assert np.allclose(v[col],v[reference]),(c,name,k)
            print(c,name,len(v),'matches all prior area metrics',flush=True)
        g.to_csv(f'patch_{c}.csv',index=False)
if __name__=='__main__':
    # Small deterministic tests: a square block + single separated pixel.
    a=np.zeros((5,5),bool);a[:2,:2]=1;a[4,4]=1
    z=metrics(a,np.ones_like(a),20,30,np.ones((3,3)),1)
    assert np.isclose(z[1],.24) and np.isclose(z[3],17/25) and z[4]==2 and np.isclose(z[5],np.hypot(60,90))
    run()

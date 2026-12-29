"""Recalculate patch metrics from private unreferenced local mask checkpoint."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from geometry import metrics
SPECS=[('main',500,'main',8,1),('wide',500,'wide',8,1),('near',250,'main',8,1),
       ('rook',500,'main',4,1),('no_single',500,'main',8,2)]
for c in sys.argv[1:] or ['UK','BE']:
    d=np.load(f'patch_mask_{c}.npz',allow_pickle=False)
    side=int(d['side']);R=(side-1)//2;off=np.arange(-R,R+1); dy=float(d['dy'])
    arrays={k:np.unpackbits(d[k],axis=1,count=side*side).reshape(-1,side,side).astype(bool) for k in ['main0','main1','wide0','wide1']}
    rows=[]
    for i,j in enumerate(d['j']):
        dx=d['dx'][i];ha=dx*dy/1e4
        for name,rad,prefix,adj,minpixels in SPECS:
            mask=(abs(dx*off[None,:])<=rad)&(abs(dy*off[:,None])<=rad)
            a,b=[arrays[prefix+str(k)][i] for k in [0,1]]
            conn=np.ones((3,3)) if adj==8 else np.array([[0,1,0],[1,1,1],[0,1,0]])
            rows.append([c,j,name,(a&mask).sum()*ha,(a&~b&mask).sum()*ha,(~a&b&mask).sum()*ha,
              *metrics(a,mask,dx,dy,conn,minpixels),*metrics(b,mask,dx,dy,conn,minpixels)])
    cols='country j variant veg0 vegloss veggain'.split()+[f'{k}{yr}' for yr in [0,1] for k in ['total','largest','eca','relative','n','gap']]
    z=pd.DataFrame(rows,columns=cols).sort_values(['j','variant']).reset_index(drop=True)
    original=pd.read_csv(f'patch_{c}.csv').sort_values(['j','variant']).reset_index(drop=True)
    pd.testing.assert_frame_equal(z,original,rtol=1e-8,atol=1e-9)
    print(c,len(z),'anonymous mask metric records verified')

import numpy as np
from scipy.ndimage import label,distance_transform_edt

def metrics(a,mask,dx,dy,conn,minpixels):
    wet=a&mask
    u,n=label(wet,conn)
    counts=np.bincount(u.ravel(),minlength=n+1); counts[0]=0
    # Dropping noise-sized components only in sensitivity; raw total measured separately.
    keep=counts>=minpixels
    keep[0]=False
    ids=np.flatnonzero(keep)
    areas=counts[ids]*dx*dy/1e4
    total=areas.sum()
    largest=areas.max() if len(ids) else 0.
    effective=np.sqrt(np.square(areas).sum())
    relative=np.square(areas).sum()/total**2 if total else np.nan
    gaps=[]
    if len(ids)>=2:
        retained=keep[u]
        for k in ids:
            comp=u==k
            other=retained&~comp
            # Exact nearest other component pixel-centre distance in metres.
            dist=distance_transform_edt(~other,sampling=(dy,dx))
            gaps.append(dist[comp].min())
    gap=np.average(gaps,weights=areas) if gaps else np.nan
    return [total,largest,effective,relative,len(ids),gap]


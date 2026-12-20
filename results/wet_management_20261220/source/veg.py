from pixels import *
v=np.arange(-40,41)
z=[np.load('raw/pix%d.npz'%y)['z'] for y in range(2000,2021,5)]
out=[]
for i,r in enumerate(x.itertuples()):
 dx=111320*.00025*np.cos(np.deg2rad(r.lat));dy=111320*.00025;ha=dx*dy/1e4
 mask=(abs(v[None,:]*dx)<=500)&(abs(v[:,None]*dy)<=500)
 A=np.array([a[i][mask] for a in z])
 veg=(A>=112)&(A<=148)
 herb=(A>=112)&(A<=124)
 wood=(A>=125)&(A<=148)
 s,e=veg[0],veg[-1]
 rec=dict(c=r.c,j=r.j,area=mask.sum()*ha)
 for k,a in [('wet',veg),('short',herb),('wood',wood),('broad',(A>=100)&(A<=148))]:
    u=a.sum(1)*ha
    rec[k+'0']=u[0];rec[k+'loss']=(a[0]&~a[-1]).sum()*ha;rec[k+'gain']=(~a[0]&a[-1]).sum()*ha
    rec[k+'trend']=u@np.arange(-2,3)/5
 rec['persistloss']=(veg[0]&veg[1]&~veg[3]&~veg[4]).sum()*ha
 rec['woody']=(herb[0]&wood[-1]).sum()*ha
 rec['develop']=(s&np.isin(A[-1],[244,250])).sum()*ha
 out.append(rec)
q=pd.DataFrame(out);q.to_csv('veg.csv',index=False)
print(q.groupby('c').mean().T)

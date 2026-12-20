import xml.etree.ElementTree as ET,json,requests,pandas as pd,numpy as np,os,concurrent.futures as cf
from pyproj import Transformer
from scipy.spatial import cKDTree
g=pd.DataFrame([f['properties'] for f in json.load(open('be2.json'))['features']])
g['station']=g.filterfiche.str.split('/').str[-1]
g['lon'],g['lat']=Transformer.from_crs(31370,4326,always_xy=True).transform(g.X_mL72,g.Y_mL72)
g['duration']=g.peilmetingen_tot.str[:4].astype(int).clip(upper=2024)-g.peilmetingen_van.str[:4].astype(int).clip(lower=1992)
x=pd.read_csv('../BE_private.csv')
a=np.array(Transformer.from_crs(4326,31370,always_xy=True).transform(x.lon,x.lat)).T
g['d']=cKDTree(a).query(g[['X_mL72','Y_mL72']].values)[0]
g=g.query('0<onderkant_filter_m<=10 and duration>=15 and d<=5000').copy()
g['grid']=g.X_mL72//5000*1000+g.Y_mL72//5000
g['score']=g.duration-g.d/400
g=g.sort_values(['score','station'],ascending=[False,True]).drop_duplicates('grid')
def worker(r):
 f='raw/be'+r.station+'.csv'
 if os.path.exists(f):return
 try:
    res=requests.get(r.filterfiche+'.xml',timeout=65);res.raise_for_status()
    root=ET.fromstring(res.content)
    z=[(r.station,e.findtext('datum'),e.findtext('peil_mtaw'),e.findtext('betrouwbaarheid')) for e in root.findall('.//filtermeting/peilmeting')]
    pd.DataFrame(z,columns=['station','date','value','quality']).to_csv(f,index=False)
    print('ok',len(z),flush=True)
 except Exception as e:print('fail',str(e)[:60],flush=True)
if __name__=='__main__':
 print(len(g),flush=True)
 with cf.ThreadPoolExecutor(7) as pool:list(pool.map(worker,g.itertuples()))

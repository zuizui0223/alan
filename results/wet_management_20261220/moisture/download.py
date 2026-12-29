from pathlib import Path
import requests,hashlib, concurrent.futures as cf
P=Path(__file__).resolve().parent
ROOT='https://thredds.northwestknowledge.net/thredds/ncss/grid/TERRACLIMATE_ALL/data/'
years=[*range(1999,2006),*range(2017,2024)]
def task(z):
 var,y=z; p=P/f'{var}_{y}.nc'
 if p.exists() and p.read_bytes()[:8]==b'\x89HDF\r\n\x1a\n':return
 params=dict(var=var,north=61,south=48,west=-11,east=7,time_start=f'{y}-01-01T00:00:00Z',time_end=f'{y}-12-31T23:59:59Z',accept='netcdf4')
 u=ROOT+f'TerraClimate_{var}_{y}.nc'
 for i in range(3):
  try:
   r=requests.get(u,params=params,timeout=60);r.raise_for_status()
   assert r.content[:8]==b'\x89HDF\r\n\x1a\n'
   p.write_bytes(r.content);print(var,y,len(r.content),flush=True);return
  except Exception as e:print(var,y,i,e,flush=True)
 raise RuntimeError(z)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(6) as e:list(e.map(task,[(v,y) for v in ['soil','tmin','tmax'] for y in years]))
 with (P/'sources.tsv').open('w') as f:
  f.write('variable\tyear\tsha256\turl\n')
  for v in ['soil','tmin','tmax']:
   for y in years:
    p=P/f'{v}_{y}.nc';f.write(f'{v}\t{y}\t{hashlib.sha256(p.read_bytes()).hexdigest()}\t{ROOT}TerraClimate_{v}_{y}.nc\n')

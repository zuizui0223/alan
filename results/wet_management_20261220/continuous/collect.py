from pathlib import Path
from lxml import html
import pandas as pd,subprocess,concurrent.futures as cf
from urllib.parse import quote
p=Path(__file__).resolve().parent
(p/'pages').mkdir(exist_ok=True)
g=pd.read_csv(p.parent/"guild/species.csv").query("sample=='grass10'")
def get(sp):
 f=p/'pages'/sp.replace(' ','_')
 for host in ['pladias.cz','www.pladias.cz']:
  url='https://'+host+'/en/taxon/data/'+quote(sp)
  try:
   if not f.exists():f.write_bytes(subprocess.check_output(['curl','-fsSL','--max-time','25',url]))
   a=html.parse(str(f))
   assert sp in [' '.join(x.text_content().split()) for x in a.xpath('//h1')]
   d={'sp':sp}
   for b in a.xpath('//span/../b'):
    k,v=' '.join(b.getparent().text_content().split()).split(': ',1)
    if k in ['Height [m]','Growth form','Type of clonal growth organ','Number of clonal offspring','Lateral spreading distance by clonal growth [m]','Clonal index']:d[k]=v.split(' – ')[0]
   return d
  except Exception as e:
   print(sp,e,flush=True)
   f.unlink(missing_ok=True)
 return {'sp':sp}
with cf.ThreadPoolExecutor(6) as pool:
 df=pd.DataFrame(pool.map(get,sorted(g.species,key=lambda x:x!='Phalaris arundinacea')))
df.merge(g[['species','guild']],left_on='sp',right_on='species').drop(columns='species').to_csv(p/'traits.csv',index=False)

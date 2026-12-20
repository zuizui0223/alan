from pathlib import Path
from lxml import html
import pandas as pd,subprocess,concurrent.futures as cf
from urllib.parse import quote
p=Path(__file__).resolve().parent
(p/'pages').mkdir(exist_ok=True)
g=pd.read_csv(p.parent/'guild/species.csv').query("sample=='grass10' and (guild=='insect' or species in ['Glyceria maxima','Phalaris arundinacea'])")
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
    if k in ['Height [m]','Growth form','Life form','Type of clonal growth organ','Reproduction type','Nutrient indicator value','Flowering period [month]'] or k[0].isdigit():d[k]=v.split(' – ')[0]
   return d
  except Exception as e:
   print(sp,e,flush=True)
   f.unlink(missing_ok=True)
 return {'sp':sp}
with cf.ThreadPoolExecutor(6) as pool:
 df=pd.DataFrame(pool.map(get,sorted(g.species,key=lambda x:x!='Phalaris arundinacea')))
df.to_csv(p/'all.csv',index=False)

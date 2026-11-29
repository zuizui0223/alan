import sys,os,hashlib,json,zipfile,csv,io
from pathlib import Path
from xml.etree import ElementTree as ET
from collections import Counter
import requests
key=sys.argv[1]; out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
urls={'nils':'https://www.gbif.se/ipt/archive.do?r=nils-event&v=1.2','dk':'https://b0401prodmediasto.blob.core.windows.net/gbifoccurrences/dwcarchive.zip','kastikka':'https://gbif.laji.fi/archive/HR.3931'}
url=urls[key]; p=Path('/tmp')/(key+'.zip');h=hashlib.sha256();n=0
with requests.get(url,stream=True,timeout=(20,120)) as r:
    r.raise_for_status()
    print('HEAD='+json.dumps({'url':r.url,'length':r.headers.get('Content-Length'),'type':r.headers.get('Content-Type')}),flush=True)
    for chunk in r.iter_content(2**20):
        n+=len(chunk)
        if n>1500*2**20:raise RuntimeError('size gate >1500MiB')
        h.update(chunk)
        with p.open('ab') as f:f.write(chunk)
def local(e):return e.tag.split('}')[-1]
def term(s):return s.rsplit('/',1)[-1].rsplit('#',1)[-1]
rec={'key':key,'url':url,'bytes':n,'sha256':h.hexdigest(),'tables':[]}
with zipfile.ZipFile(p) as z:
    meta=ET.fromstring(z.read('meta.xml'))
    for core in meta:
        if local(core) not in ('core','extension'):continue
        files=next(e for e in core if local(e)=='files')
        name=next(e.text for e in files if local(e)=='location')
        fields={int(e.attrib['index']):term(e.attrib['term']) for e in core if local(e)=='field' and 'index' in e.attrib}
        ididx=next((int(e.attrib['index']) for e in core if local(e) in ('id','coreid')),None)
        if ididx is not None:fields.setdefault(ididx,'_id' if local(core)=='core' else '_coreid')
        delim=core.attrib.get('fieldsTerminatedBy','\\t').replace('\\t','\t')
        quote=core.attrib.get('fieldsEnclosedBy','')
        wanted={'eventID','parentEventID','locationID','samplingProtocol','samplingEffort','eventDate','year','month','day','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters','basisOfRecord','scientificName','occurrenceStatus','taxonRank','kingdom','phylum','individualCount','organismQuantity','organismQuantityType','eventRemarks','habitat','sampleSizeValue','sampleSizeUnit','_id','_coreid','occurrenceID','measurementType','measurementValue','measurementUnit'}
        counts={k:Counter() for k in ['occurrenceStatus','basisOfRecord','samplingProtocol','taxonRank','kingdom','phylum','sampleSizeUnit','organismQuantityType','measurementType','coordinateUncertaintyInMeters']}
        date=Counter();sample=[];nonempty=Counter(); nr=0
        with z.open(name) as f:
            reader=csv.reader(io.TextIOWrapper(f,encoding=core.attrib.get('encoding','UTF-8'),newline=''),delimiter=delim,quotechar=quote if len(quote)==1 else None,quoting=csv.QUOTE_MINIMAL if len(quote)==1 else csv.QUOTE_NONE)
            for _ in range(int(core.attrib.get('ignoreHeaderLines',0))):next(reader,None)
            for row in reader:
                nr+=1
                d={k:row[i] if i<len(row) else '' for i,k in fields.items() if k in wanted}
                for k,v in d.items():
                    if v:nonempty[k]+=1
                for k,c in counts.items():
                    if k in d:c[d[k]]+=1
                if d.get('year'):date[d['year']]+=1
                elif d.get('eventDate'):date[d['eventDate'][:4]]+=1
                if nr<=8:sample.append({k:v[:200] for k,v in d.items() if k not in ['decimalLatitude','decimalLongitude']})
        tab={'file':name,'rowType':core.attrib.get('rowType'),'fields':fields,'attributes':core.attrib,'rows':nr,'nonempty':dict(nonempty),'counts':{k:v.most_common(15) for k,v in counts.items() if v},'years':sorted(date.items()),'sample':sample}
        rec['tables'].append(tab)
print('SOURCE_GATE='+json.dumps(rec,separators=(',',':')),flush=True)
(out/(key+'.json')).write_text(json.dumps(rec,indent=2))

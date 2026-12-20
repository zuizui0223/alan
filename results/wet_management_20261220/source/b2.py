import requests
u='https://www.dov.vlaanderen.be/geoserver/gw_meetnetten/wfs'
p=dict(service='WFS',version='2.0.0',request='GetFeature',typeNames='gw_meetnetten:meetnetten',outputFormat='application/json',count=30000,propertyName='filterfiche,X_mL72,Y_mL72,onderkant_filter_m,peilmetingen_van,peilmetingen_tot',CQL_FILTER="peilmetingen_van < '2010-01-01' AND peilmetingen_tot > '2015-01-01'")
r=requests.get(u,params=p,timeout=150);print(r.status_code,len(r.content),r.text[:300]);open('be2.json','wb').write(r.content)

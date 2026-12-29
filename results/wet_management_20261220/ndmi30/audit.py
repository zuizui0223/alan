"""Audit native source identity and all anonymous extracted pixel checkpoints."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib
P=Path(__file__).resolve().parent
rows=[]
for f in sorted(P.glob('ndwi.gao_????_??.npz')):
    with np.load(f) as z:
        v=z['values'];actual=hashlib.sha256(v.tobytes()).hexdigest()
        assert actual==str(z['sha256']) and v.shape==(3059,35,35) and int(z['source_scale'])==30
        assert ((v<=250)|(v==255)).all() and int(z['tile_count'])==684
        rows.append([int(z['year']),int(z['month']),str(z['source']),str(z['source_checksum']),str(z['public_boundary_sha256']),int(z['range_bytes']),int(z['tile_count']),actual,int((v<=250).sum())])
pd.DataFrame(rows,columns='year month source source_checksum public_boundary_sha256 range_bytes public_tiles extraction_sha256 valid_pixels'.split()).to_csv(P/'sources.csv',index=False)
print('Audited',len(rows),'native layers; public range bytes',sum(x[5] for x in rows))

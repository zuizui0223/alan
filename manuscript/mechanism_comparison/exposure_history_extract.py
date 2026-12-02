"""Sample every calendar year, including years without plant surveys."""
from pathlib import Path
import sys
import duckdb
import numpy as np
import pandas as pd
import rasterio
import xarray as xr
from compare import OUT


def extract(db_path, raster_dir):
    panel = pd.read_csv(OUT/"unselected_annual_panel.csv.gz")
    locations = panel[["unit_id"]].drop_duplicates()
    with duckdb.connect(db_path, read_only=True) as db:
        coords = db.sql("""select distinct unit_id, longitude, latitude from geo
                           semi join locations using(unit_id) order by unit_id""").df()
    assert coords.unit_id.is_unique and len(coords)==len(locations)
    frames = []
    for year in range(1992,2024):
        files = list(Path(raster_dir).glob(f"Harmonized_DN_NTL_{year}_*.tif"))
        assert len(files)==1
        with rasterio.open(files[0]) as src:
            assert src.crs.to_epsg()==4326
            row,col=rasterio.transform.rowcol(src.transform,coords.longitude,coords.latitude)
            xy=coords.assign(row=row,col=col)
            assert xy.row.between(0,src.height-1).all() and xy.col.between(0,src.width-1).all()
            height,width=src.block_shapes[0]
            vals=np.full(len(xy),np.nan)
            for (r,c),points in xy.groupby([xy.row//height,xy.col//width]):
                window=src.block_window(1,int(r),int(c))
                pixels=src.read(1,window=window,masked=True)
                selected=pixels[points.row.to_numpy()-int(window.row_off),points.col.to_numpy()-int(window.col_off)]
                vals[points.index]=np.ma.asarray(selected,dtype=float).filled(np.nan)
            assert np.isfinite(vals).all() and np.all((0<=vals)&(vals<=63))
        frames.append(pd.DataFrame(dict(unit_id=coords.unit_id,y=year,dn=vals.astype(int))))
    annual=pd.concat(frames,ignore_index=True)
    check=panel.merge(annual,on=["unit_id","y"],validate="m:1",suffixes=("_old","_new"))
    assert len(check)==len(panel) and check.dn_old.eq(check.dn_new).all()
    for name, filename in [("air","air.mon.mean.nc"),("prate","prate.sfc.mon.mean.nc")]:
        with xr.open_dataset(Path(db_path).resolve().parent/"ncep"/filename) as ds:
            a=ds[name].sel(time=slice("1992","2023")).load()
            assert np.all(np.unique(a.time.dt.year,return_counts=True)[1]==12)
            a=a.groupby("time.year").mean("time",skipna=False)
            a=xr.concat([a,a.isel(lon=[0]).assign_coords(lon=[360.])],dim="lon")
            selected=a.sel(lat=xr.DataArray(coords.latitude.to_numpy(),dims="point"),
                           lon=xr.DataArray(coords.longitude.to_numpy()%360,dims="point"),method="nearest")
            values=selected.transpose("year","point").to_numpy()
            assert list(selected.year.values)==list(range(1992,2024))
            annual[name]=values.reshape(-1)*(86400 if name=="prate" else 1)
            assert annual[name].notna().all()
    weather=panel.merge(annual,on=["unit_id","y"],validate="m:1")
    assert all(np.allclose(weather[n+"_x"],weather[n+"_y"]) for n in ["air","prate"])
    annual.to_csv(OUT/"complete_light_history.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    print(len(annual),"coordinate-years;",len(check),"survey rows matched exactly")


if __name__=="__main__":
    extract(sys.argv[1],sys.argv[2])

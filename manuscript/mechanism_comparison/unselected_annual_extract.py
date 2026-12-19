"""Build initial species rosters without selecting on a species' decline label."""
from pathlib import Path
import xarray as xr
import sys
import duckdb
import pandas as pd
import numpy as np
from compare import OUT, table


def extract(db_path):
    traits = table("decline_traits/moisture_evidence.csv.gz")[["sp","indicator"]].dropna()
    vectors = table("wet_reproduction/species.csv")[["sp","Pollination syndrome"]]
    traits = traits.merge(vectors,how="left",on="sp",validate="1:1")
    syndrome = traits["Pollination syndrome"].fillna("")
    wind = syndrome.str.contains("wind-pollination",regex=False)
    insect = syndrome.str.contains("insect-pollination",regex=False)
    traits["wet"] = traits.indicator.gt(7)
    traits["wi"] = traits.wet & insect & ~wind
    traits["ww"] = traits.wet & wind & ~insect
    with duckdb.connect(db_path,read_only=True) as db:
        db.execute("""create temp table surveys as select * from year_surveys where y between 1999 and 2023
          qualify count(*) over(partition by site)>=5 and max(y) over(partition by site)-min(y) over(partition by site)>=20""")
        db.execute("""create temp table roster as select distinct s.site,s.sp,t.wet,t.wi,t.ww
          from year_hits s join (select site,min(y) y from surveys group by site) first using(site,y)
          join traits t using(sp)""")
        counts = db.sql("""select count(distinct site) sites,count(distinct unit_id) coordinates from surveys""").df()
        print("Long survey series:",counts.to_dict("records"))
        panel = db.sql("""
          with sizes as (select site,countif(wet) nw,countif(not wet) no_wet,
                    countif(wi) ni,countif(ww) nv from roster group by site having nw>0 and no_wet>0),
          hits as (select h.site,h.y,sum(hits) filter(where wet) hw,sum(hits) filter(where not wet) hn,
                   sum(hits) filter(where wi) hi,sum(hits) filter(where ww) hv from year_hits h join roster
                   using(site,sp) group by all)
          select s.site,s.unit_id,s.block,s.y,s.visits,s.dn,s.land_class,
                 month_fraction_3+month_fraction_4+month_fraction_5 spring,
                 month_fraction_6+month_fraction_7+month_fraction_8 summer,
                 month_fraction_9+month_fraction_10+month_fraction_11 autumn,
                 nw,no_wet,ni,nv,coalesce(hw,0) hw,coalesce(hn,0) hn,coalesce(hi,0) hi,coalesce(hv,0) hv
          from surveys s join sizes using(site) left join hits h using(site,y)
          order by s.site,s.y""").df()
        assert not panel.duplicated(["site","y"]).any()
        db.register("study_coordinates", panel[["unit_id"]].drop_duplicates())
        geo = db.sql("""select distinct unit_id,latitude,longitude from geo
          semi join study_coordinates using(unit_id)""").df()
    for h,n in [("hw","nw"),("hn","no_wet"),("hi","ni"),("hv","nv")]:
        assert (panel[h] <= panel.visits*panel[n]).all()
    # Annual NOAA/NCEP means for the same coordinates and years; climatology is not substituted.
    cache=Path(db_path).resolve().parent/"ncep"
    for variable, filename in [("air","air.mon.mean.nc"),("prate","prate.sfc.mon.mean.nc")]:
        with xr.open_dataset(cache/filename) as ds:
            a=ds[variable].sel(time=slice("1999","2023")).load()
            assert np.all(np.unique(a.time.dt.year,return_counts=True)[1]==12)
            a=a.groupby("time.year").mean("time",skipna=False)
            a=xr.concat([a,a.isel(lon=[0]).assign_coords(lon=[360.])],dim="lon")
            values=a.sel(lat=xr.DataArray(geo.latitude.to_numpy(),dims="point"),
                         lon=xr.DataArray(geo.longitude.to_numpy()%360,dims="point"),method="nearest")
            lookup=pd.DataFrame(values.transpose("point","year").values,index=geo.unit_id,columns=a.year.values)
            panel[variable]=lookup.to_numpy()[lookup.index.get_indexer(panel.unit_id),lookup.columns.get_indexer(panel.y)]
            if variable=="prate":
                panel[variable]*=86400
            assert panel[variable].notna().all()
    panel.to_csv(OUT/"unselected_annual_panel.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    sys.path.insert(0,str(OUT.parents[1]/"scripts"/"analysis"))
    from alan_wet_shore import map_tile
    geo["west"]=(np.floor(geo.longitude/10)*10).astype(int)
    geo["north"]=((np.floor(geo.latitude/10)+1)*10).astype(int)
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(4) as pool:
        rows=[row for group in pool.map(map_tile,geo.groupby(["west","north"])) for row in group]
    distance=pd.DataFrame(rows,columns=["unit_id","distance_m","valid_fraction","status"])
    assert set(distance.unit_id)==set(panel.unit_id) and distance.unit_id.is_unique
    distance.sort_values("unit_id").to_csv(OUT/"unselected_shore.csv.gz",index=False,
                                            compression={"method":"gzip","mtime":0})
    print("panel",len(panel),panel.site.nunique(),panel.block.nunique(),distance.status.value_counts().to_dict())


if __name__=="__main__":
    extract(sys.argv[1])

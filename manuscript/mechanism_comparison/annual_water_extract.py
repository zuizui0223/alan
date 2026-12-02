"""Build the annual re-detection panel for the initial wet-species roster."""
import sys
import duckdb
import pandas as pd
from compare import OUT, PANEL, table


def extract(db_path):
    roster = pd.read_csv(OUT / "first_year_species.csv.gz")
    both = roster.groupby("unit_id").candidate.nunique().eq(2)
    roster = roster[roster.unit_id.isin(both[both].index)]
    assert roster.unit_id.nunique() == 1109
    water = table("wet_water/satellite_survey_years.csv.gz", PANEL)
    assert not water.duplicated(["unit_id", "y"]).any()
    with duckdb.connect(db_path, read_only=True) as db:
        # A coordinate may carry multiple source-site IDs. Recover a separate first-year
        # species list from each source site; never switch series between the three years.
        panel = db.sql("""
          with initial as (
            select distinct h.site, r.unit_id, r.y as start, r.sp, r.candidate
            from roster r join geo using(unit_id) join year_hits h using(site,sp,y)
          ), sizes as (
            select site, unit_id, start, countif(candidate) nc, countif(not candidate) nr
            from initial group by all having nc>0 and nr>0
          ), hits as (
            select h.site,h.y,sum(hits) filter(where candidate) hc,
                sum(hits) filter(where not candidate) hr
            from year_hits h join initial using(site,sp) group by all
          )
          select s.site,s.unit_id,s.block,s.y,z.start,s.dn,s.visits,s.richness,
                 z.nc,z.nr,coalesce(h.hc,0) hc,coalesce(h.hr,0) hr,
                 w.water_area,w.water_freq,w.valid
          from year_surveys s join sizes z using(site,unit_id)
          left join hits h using(site,y)
          left join water w on s.unit_id=w.unit_id and s.y=w.y and w.status='ok'
          where s.y between z.start and 2023
          order by s.site,s.y
        """).df()
    assert not panel.duplicated(["site","y"]).any()
    assert (panel.hc <= panel.visits*panel.nc).all() and (panel.hr <= panel.visits*panel.nr).all()
    panel.to_csv(OUT / "annual_water_panel.csv.gz", index=False, compression={"method":"gzip","mtime":0})


if __name__ == "__main__":
    extract(sys.argv[1])

"""Export first-survey-year wet-plant detections for the frozen analysis coordinates."""
import sys
import duckdb
from compare import OUT, PANEL, site_data, table


def extract(db_path):
    sites = site_data()[0][["unit_id", "start"]]
    years = table("wet_water/satellite_survey_years.csv.gz", PANEL)
    first = years[years.status.eq("ok")].groupby("unit_id", as_index=False).y.min()
    first = first.merge(sites, validate="1:1")
    assert (first.y == first.start).all()
    wet = table("decline_traits/moisture_evidence.csv.gz").query("indicator > 7")[["sp", "candidate"]]
    with duckdb.connect(db_path, read_only=True) as db:
        result = db.sql("""
            select distinct first.unit_id, first.y, hits.sp, wet.candidate
            from first
            join geo using (unit_id)
            join year_hits hits using (site, y)
            join wet using (sp)
            order by first.unit_id, hits.sp
        """).df()
    result.to_csv(OUT / "first_year_species.csv.gz", index=False,
                  compression={"method":"gzip","mtime":0})


if __name__ == "__main__":
    extract(sys.argv[1])

import hashlib, json
from pathlib import Path
from collections import Counter
from openpyxl import load_workbook
p=Path("escape_sources/wakefield_rsos150291supp2.xlsx")
assert p.is_file()
w=load_workbook(p,read_only=True,data_only=True)
out={"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"sheets":[]}
for s in w.worksheets:
    rows=[list(r) for r in s.iter_rows(values_only=True) if any(v is not None for v in r)]
    cols=max((len(r) for r in rows),default=0)
    out["sheets"].append({"sheet":s.title,"nonempty_rows":len(rows),"columns":cols,"preview":rows[:10],"counts":[{"column":i+1,"values":dict(Counter(str(r[i]) for r in rows if len(r)>i).most_common(30))} for i in range(min(cols,40)) if len({str(r[i]) for r in rows if len(r)>i})<40]})
w.close()
Path("escape_sources/wakefield_schema.json").write_text(json.dumps(out,ensure_ascii=False,indent=2,default=str))
print("WAKEFIELD_SCHEMA "+json.dumps(out,ensure_ascii=False,default=str))

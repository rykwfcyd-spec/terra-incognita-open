from pathlib import Path
import csv

def read(name):
    with Path(__file__).with_name(name+'.csv').open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

pairs = {}
for r in read("calendar-history"):
    if r["site"]=="09419753" and r["advance"]:
        pairs.setdefault((r["year"],r["season"]),{})[r["applied"]] = float(r["advance"])*int(r["season"])
complete = {k:v for k,v in pairs.items() if len(v)==2}
exceptions = [k for k,v in complete.items() if (v["1"]-v["0"]+720)%1440-720<=0]
assert len(complete)==50 and exceptions==[("1998","1")]
print(len(complete)-len(exceptions), "of",len(complete),"exceptions",exceptions)

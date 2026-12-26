"""Run from the repository root with 2017-04 Lichess parquet chunks in data/.
Only process completed downloads. Invoke with early, then cohort, then late."""
import sys, json, hashlib, subprocess, concurrent.futures
from pathlib import Path
import duckdb

D = Path("data")
def scan(job):
    phase, path = job
    target=D/f"{phase}{path.stem[-2:]}.txt"
    db=duckdb.connect(config={"threads":1})
    tags=["Event","White","Black","WhiteElo","BlackElo","UTCDate","UTCTime","TimeControl"]
    fields=[]
    for k in tags:
        col=f'"{k}"'
        if k=="UTCDate": col="strftime(UTCDate,'%Y.%m.%d')"
        fields.append(f"""'[{k} "' || cast({col} as varchar) || '"]'""")
    sql="select "+" || chr(10) || ".join(fields+["movetext"])+f""" from '{path.as_posix()}'
    where year(utcdate)=2017 and month(utcdate)=4 and day(utcdate) {"<=" if phase=="early" else ">"} 14
    and contains(movetext, '[%clk ')"""
    rows=db.execute(sql)
    with target.with_suffix(".tmp").open("wb") as out:
        cmd=[str(D/"roles.exe")]+([str(D/"eligible")] if phase=="late" else [])
        with subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=out,stderr=subprocess.PIPE) as p:
            while chunk:=rows.fetchmany(2048):
                p.stdin.write("".join(x[0]+"\n" for x in chunk if x[0]).encode())
            _,err=p.communicate()
            if p.returncode: raise RuntimeError((p.returncode,err))
    print(target,err.decode().strip(),flush=True)
    target.with_suffix(".log").write_bytes(err)
    target.with_suffix(".tmp").replace(target)

def cohort():
    db=duckdb.connect()
    db.execute("""create table first as select * from read_csv('data/early*.txt',delim=' ',header=false,all_varchar=true)
                  qualify row_number() over(partition by column00,column03 order by column01::int,column02,column25::int)=1""")
    db.execute("""create table active as select column00 from first group by 1
                  having count(distinct (column01::int>7,column04))=4""")
    print(db.execute("select count(*), count(distinct column00),(select count(*) from active) from first").fetchall())
    db.execute("copy active to 'data/eligible' (format csv,header false)")

if __name__=="__main__":
    phase=sys.argv[1]
    if phase=="cohort":cohort()
    else:
        assert phase in ("early","late")
        jobs=[]
        for i,f in enumerate(json.loads((D/"month.json").read_text())):
            if (phase=="early" and i>21) or (phase=="late" and i<21): continue
            path=D/f"month{i:02}.parquet"
            if not path.exists() or path.stat().st_size!=f["size"] or (D/f"{phase}{i:02}.txt").exists():continue
            with path.open("rb") as fp: assert hashlib.file_digest(fp,"sha256").hexdigest()==f["lfs"]["oid"]
            jobs.append((phase,path))
        with concurrent.futures.ThreadPoolExecutor(6) as pool:list(pool.map(scan,jobs))

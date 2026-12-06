"""Audit the 2023 release panel. Python standard library, version 3.8+."""

# For each target month, build the training panel from the ALFRED vintage
# available at the forecast origin. Use the next BLS release to measure realized growth.
import csv
import hashlib
import io
import math
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
STATES = "IL IN IA KS MI MN MO NE ND OH SD WI".split() # Census FIPS order

# Read one state's payroll history as it stood on the requested release date.
# Use the ALFRED CSV when available and download that vintage if the file is missing.
def snapshot(item):
    state, vintage = item
    series = state + "NA"
    url = f"https://alfred.stlouisfed.org/graph/alfredgraph.csv?id={series}&vintage_date={vintage}"
    path = ROOT / "raw" / f"{series}_{vintage}.csv"
    if path.exists():
        raw = path.read_bytes()
    else:
        for attempt in range(3):
            try:
                with urlopen(url, timeout=35) as response:
                    raw = response.read()
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
    rows = csv.reader(io.StringIO(raw.decode("utf-8-sig")))
    expected = series + "_" + vintage.replace("-", "")
    if next(rows) != ["observation_date", expected]:
        raise ValueError(f"Unexpected vintage or series for {url}")
    levels = {}
    for day, value in rows:
        if value in ("", "."):
            continue
        when = date.fromisoformat(day)
        if when.day != 1 or day[:7] in levels:
            raise ValueError(f"Invalid monthly index for {url}")
        level = float(value)
        if not math.isfinite(level) or level <= 0:
            raise ValueError(f"Invalid payroll level at {day} in {url}")
        levels[day[:7]] = level
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
            temp = Path(tmp.name)
        temp.write_bytes(raw)
        temp.replace(path)
    # record the source URL and a checksum of the exact CSV used for this forecast
    return (state, vintage), (levels, hashlib.sha256(raw).hexdigest(), url)


def shift(month, delta):
    y, m = map(int, month.split("-"))
    year, mon = divmod(12 * y + m - 1 + delta, 12)
    return f"{year:04d}-{mon+1:02d}"


def write_table(path, headings, records):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        temp = Path(tmp.name)
    with temp.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(headings)
        writer.writerows(records)
    temp.replace(path)


def prepare(target, out):
    prev = shift(target,-1)
    with (ROOT/'bls_table3.csv').open() as f:
        table = {(r['month'],r['state']):r for r in csv.DictReader(f)}
    if any((m,s) not in table for s in STATES for m in (prev,target)):
        raise ValueError(target)
    # Use 182 monthly employment levels ending in the month before the target.
    # These give 181 growth observations and 180 lagged pairs for the VAR(1).
    dates = [shift(prev,i) for i in range(-181,1)]
    growth, ledger = [], []
    def load(state):
        # "before" is the BLS release for the preceding month. Its publication date
        # is the forecast origin. "after" is the first BLS release for the target month.
        before, after = table[prev,state],table[target,state]
        vintage = before['release']
        _, (levels,sha,url) = snapshot((state,vintage))
        # Check that the vintage contains the full training window, ends in the
        # expected month, and agrees with the BLS payroll level published at the origin.
        if not (max(levels)==prev and all(m in levels for m in dates)
                and vintage < after['release']
                and abs(levels[prev]-float(before['current']))<1e-6):
            raise ValueError(f'{state} {vintage}: origin vintage/calendar or employment level disagrees with BLS')
        # realized growth uses the preliminary target level and revised prior level from the same BLS release
        actual = 100*math.log(float(after['current'])/float(after['previous']))
        # training growth uses only the employment history available at the forecast origin
        train = [100*math.log(levels[b]/levels[a]) for a,b in zip(dates,dates[1:])]
        return train,[target,state,vintage,after['release'],actual,sha,url,before['source'],after['source']]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for train, row in pool.map(load,STATES):
            growth.append(train)
            ledger.append(row)
    out.mkdir(parents=True,exist_ok=True)
    # one row per training month, with a growth column for each state
    write_table(out/'training_growth.csv',['origin','target','ref_month',*STATES],
                [[ledger[0][2], target,m,*v] for m,v in zip(dates[1:],zip(*growth))])
    # one row per state, with the realized growth, release dates, source URLs, and vintage checksum
    write_table(out/'release_checks.csv',['target','state','origin','release','target_100log','sha256','alfred','origin_bls','target_bls'],ledger)
    print(f'{target}: all 12 series validated',flush=True)

if __name__ == '__main__':
    import sys
    months = [sys.argv[1]] if sys.argv[1]!='all' else [f'2023-{i:02}' for i in range(1,13)]
    for month in months:
        prepare(month,Path(sys.argv[2])/month)

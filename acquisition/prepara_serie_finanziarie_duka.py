#!/usr/bin/env python3
"""Python 3.9+. Binance spot + Dukascopy quotes; no account required."""
import argparse
import csv
import io
import json
import math
import os
import shutil
import subprocess
from tempfile import TemporaryDirectory
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode
from urllib.error import HTTPError, URLError
from zoneinfo import ZoneInfo
from contextlib import ExitStack
from collections import Counter

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'archivi_2021_2025'
OUTPUT = ROOT / 'serie_finanziarie_2021_2025_duka'
CRYPTO = ('BTCUSDT', 'ETHUSDT', 'BNBUSDT', 'SOLUSDT')
ETF = {'SPY_CFD':'spyususd', 'QQQ_CFD':'qqqususd', 'XAUUSD':'xauusd', 'USO_CFD':'usoususd', 'VXX_CFD':'vxxususd'}
NY = ZoneInfo('America/New_York')
UTC = timezone.utc


def fetch(url, headers=None):
    for attempt in range(5):
        try:
            with urlopen(Request(url, headers=headers or {'User-Agent':'research-data/2.0'}), timeout=120) as r:
                return r.read()
        except HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or attempt == 4:
                raise RuntimeError(f'HTTP {e.code}: {url}: {e.read().decode(errors="replace")}') from e
        except (URLError, TimeoutError):
            if attempt == 4:
                raise
        time.sleep(2 ** (attempt + 1))


def atomic(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_bytes(content)
    tmp.replace(path)


def timestamp(s):
    dt = datetime.fromisoformat(s.replace('Z', '+00:00'))
    if dt.tzinfo is None or dt.second or dt.microsecond:
        raise ValueError(f'Timestamp non valido: {s}')
    return int(dt.timestamp())


def add(d, t, p):
    p = float(p)
    if not math.isfinite(p) or p <= 0 or t % 60 or t in d:
        raise ValueError(f'Barra non valida o duplicata: {t}, {p}')
    d[t] = p


TEST = False

def months():
    if TEST:
        yield 2022, 7
        return
    for y in range(2021, 2026):
        for m in range(1, 13):
            yield y, m


def bounds(y, m):
    a = datetime(y, m, 1, tzinfo=NY)
    b = datetime(y + (m == 12), m % 12 + 1, 1, tzinfo=NY)
    return a, b


def stock(symbol, instrument):
    d = {}
    for y, m in months():
        a, b = bounds(y, m)
        start = a.astimezone(UTC).date().isoformat()
        end = b.astimezone(UTC).date().isoformat()
        sides = []
        for side in ('bid', 'ask'):
            file = CACHE / f'duka_{instrument}_{side}_{y}-{m:02}.csv'
            if not file.exists():
                with TemporaryDirectory() as tmp:
                    cmd = ['npx', '--yes', os.environ.get('DUKASCOPY_PACKAGE', 'dukascopy-node@1.52.0'), '-i', instrument,
                           '-from', start, '-to', end, '-t', 'm1', '-f', 'csv',
                           '-p', side, '--batch-size', '5', '--batch-pause', '1000', '--retries', '3']
                    print(symbol, y, m, side, flush=True)
                    subprocess.run(cmd, cwd=tmp, check=True)
                    files = list(Path(tmp).rglob('*.csv'))
                    if len(files) != 1:
                        raise RuntimeError(f'CSV inatteso: {files}')
                    atomic(file, files[0].read_bytes())
            prices = {}
            with file.open(newline='') as f:
                for r in csv.DictReader(f):
                    t = int(r['timestamp']) // 1000
                    dt = datetime.fromtimestamp(t, NY)
                    if a <= dt < b and dt.weekday() < 5 and 570 <= dt.hour*60+dt.minute < 960:
                        add(prices, t, r['close'])
            if not prices:
                raise RuntimeError(f'Nessuna barra: {symbol} {side} {y}-{m:02}; verificare {file}')
            sides.append(prices)
        common = sides[0].keys() & sides[1].keys()
        if not common:
            raise RuntimeError(f'Nessuna quotazione comune: {symbol} {y}-{m:02}')
        for t in common:
            add(d, t, (sides[0][t] + sides[1][t])/2)
        print(symbol, y, m, len(common), 'bid/ask comuni', flush=True)
    return d


def crypto(symbol, grid):
    d = {}
    for y, m in months():
        name = f'{symbol}-1m-{y}-{m:02}'
        file = CACHE / (name + '.zip')
        if not file.exists():
            url = f'https://data.binance.vision/data/spot/monthly/klines/{symbol}/1m/{name}.zip'
            raw = fetch(url)
            if not zipfile.is_zipfile(io.BytesIO(raw)):
                raise ValueError(f'ZIP non valido: {name}')
            atomic(file, raw)
        count = 0
        with zipfile.ZipFile(file) as z, z.open(name + '.csv') as f:
            for r in csv.reader(io.TextIOWrapper(f, encoding='utf-8-sig')):
                if not r or r[0].lower() == 'open_time':
                    continue
                raw = int(r[0]); unit = 1000000 if raw >= 10**14 else 1000
                if raw % (60*unit):
                    raise ValueError(f'Timestamp fuori griglia: {raw}')
                t = raw // unit
                if t in grid and int(r[8]) > 0:
                    add(d, t, r[4]); count += 1
        if not count:
            raise RuntimeError(f'Nessuna barra comune: {name}')
        print(symbol, y, m, count, flush=True)
    return d


def export(data, feed, adjustment, vix_source):
    times = sorted(set.intersection(*(set(d) for d in data.values())))
    if len(times) < (1 if TEST else 10000):
        raise ValueError('Meno di 10000 minuti comuni')
    for y,m in months():
        a,b = bounds(y,m)
        if not any(a.timestamp() <= t < b.timestamp() for t in times):
            raise ValueError(f'Mese assente nell intersezione: {y}-{m:02}')
    if OUTPUT.exists():
        raise FileExistsError(f'{OUTPUT} esiste gia: rinominarla prima di rieseguire')
    stage = OUTPUT.with_name(OUTPUT.name + '.tmp')
    stage.mkdir(exist_ok=False)
    (stage/'ch2').mkdir()
    with ExitStack() as stack:
        txt = {s:stack.enter_context((stage/'ch2'/f'{s}_logprezzo.txt').open('w')) for s in data}
        w = csv.writer(stack.enter_context((stage/'prezzi_allineati.csv').open('w', newline='')))
        w.writerow(['inizio_barra_utc','seduta_New_York','minuti_dal_precedente',*data])
        prev = None
        for t in times:
            dt = datetime.fromtimestamp(t, UTC)
            w.writerow([dt.isoformat(),dt.astimezone(NY).date(),'' if prev is None else (t-prev)//60,*(data[s][t] for s in data)])
            for s in data:
                txt[s].write(f'{math.log(data[s][t]):.17g}\n')
            prev = t
    monthly = Counter(datetime.fromtimestamp(t, NY).strftime('%Y-%m') for t in times)
    report = dict(feed_etf=feed, adjustment=adjustment, vix_source=vix_source, counts={s:len(d) for s,d in data.items()}, common=len(times), first=datetime.fromtimestamp(times[0],UTC).isoformat(), last=datetime.fromtimestamp(times[-1],UTC).isoformat(), gaps=sum(b-a>60 for a,b in zip(times,times[1:])), monthly=dict(sorted(monthly.items())))
    (stage/'controlli.txt').write_text(json.dumps(report,indent=2))
    stage.rename(OUTPUT)
    print(json.dumps(report,indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--senza-vxx', action='store_true')
    p.add_argument('--test', action='store_true', help='Solo luglio 2022, per verificare le fonti')
    p.add_argument('--vix-csv', type=Path, help='CSV con colonne timestamp,close; timestamp UTC di inizio minuto')
    args = p.parse_args()
    if not shutil.which('npx'):
        p.error('Installare Node.js e npm (npx necessario)')
    global TEST, OUTPUT
    TEST = args.test
    if TEST:
        OUTPUT = OUTPUT.with_name(OUTPUT.name + '_test')
    data = {s:stock(s,i) for s,i in ETF.items() if not (args.senza_vxx and s == 'VXX_CFD')}
    grid = set.intersection(*(set(d) for d in data.values()))
    for s in CRYPTO:
        data[s] = crypto(s,grid)
    if args.vix_csv:
        d = {}
        with args.vix_csv.open(newline='') as f:
            for r in csv.DictReader(f):
                t = timestamp(r['timestamp'])
                if t in grid:
                    add(d,t,r['close'])
        data['VIX'] = d
    export(data,'Dukascopy bid/ask close midpoint','provider quotes, adjustment not verified',str(args.vix_csv) if args.vix_csv else None)

if __name__ == '__main__':
    main()

from pathlib import Path
import csv,sys
d=Path(sys.argv[1])
lines=Path(sys.argv[2]).read_text().splitlines()
bins={tuple(map(int,l.split()[1:])) for l in lines if l.startswith('bin ')}
assert bins==set(tuple(map(int,v)) for v in list(csv.reader((d/'bins.csv').read_text().splitlines()))[1:])
sizes=[l[7:] for l in lines if l.startswith('bucket ')]
assert len(sizes)==744 and sizes==(d/'matched.log').read_text().splitlines()[:-1]
assert len(lines)==len(bins)+745 and lines[-1]=='replayed 1820181220'
print('All 744 buckets and',len(bins),'histogram rows agree. Total',lines[-1])

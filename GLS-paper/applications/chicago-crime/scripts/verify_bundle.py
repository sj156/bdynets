"""Verify published SHA256 hashes, count panel dimensions and pilot/full alignment.

Uses only the Python standard library. Run after downloading or cloning the folder.
"""
from pathlib import Path
import csv
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]

def read_csv(path):
    with (ROOT / path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def main():
    manifest = json.loads((ROOT / 'manifest_sha256.json').read_text(encoding='utf-8'))
    errors = []
    for path, expected in manifest.items():
        p = ROOT / path
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest() != expected:
            errors.append(path)
    if errors:
        raise SystemExit('SHA256 verification failed: ' + ', '.join(errors))
    full = read_csv('data/full/counts_monthly.csv')
    pilot = read_csv('data/pilot12/counts_monthly.csv')
    selected = read_csv('data/pilot12/selected_regions.csv')
    reference = read_csv('data/panel144/counts_monthly.csv')
    assert len(full) == len(pilot) == len(reference) == 72
    assert len(full[0]) - 2 == 552 and len(pilot[0]) - 2 == 12 and len(reference[0]) - 2 == 144
    assert len(selected) == 12 and len({r['original_index'] for r in selected}) == 12
    assert full[0]['date'] == '2010-01-01' and full[-1]['date'] == '2015-12-01'
    for a,b in zip(full,pilot):
        assert a['date'] == b['date'] and a['period'] == b['period']
        for r in selected:
            assert a[r['region']] == b[r['region']]
    total = {}
    for r in pilot:
        total.setdefault(r['period'], 0)
        for key,v in r.items():
            if key not in ('date','period'):
                value = float(v)
                assert value >= 0 and value.is_integer()
                total[r['period']] += int(value)
    assert total == {'history':133,'train':317,'validation':68,'test_exploratory':50}
    print(json.dumps({'status':'PASS','files_verified':len(manifest),'full_shape':[72,552],
        'pilot_shape':[72,12],'reference_shape':[72,144],'pilot_period_totals':total}, indent=2))

if __name__ == '__main__':
    main()

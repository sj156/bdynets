"""Extract the original quarterly numeric rows with macOS PDFKit."""
import csv
from pathlib import Path
import re
import subprocess
import tempfile

example = Path(__file__).resolve().parents[1]
base = example / 'data'
routes = [
    [('System total','System Total'), ('Seattle–Bremerton','Seattle Bremerton'),
     ('Seattle–Bainbridge Island','Seattle Bainbridge Island'),
     ('Fauntleroy–Vashon','Fauntleroy Vashon'), ('Fauntleroy–Southworth','Fauntleroy Southworth'),
     ('Southworth–Vashon','Southworth Vashon')],
    [('Fa-Va-So subtotal','Fa Va So SubTotal'), ('Tahlequah–Point Defiance','Tahlequah Pt Defiance'),
     ('Edmonds–Kingston','Edmond Kingston'), ('Mukilteo–Clinton','Mukilteo Clinton'),
     ('Port Townsend–Coupeville','Port Townsend Coupeville'), ('Anacortes–Lopez','Anacortes Lopez')],
    [('Anacortes–Shaw','Anacortes Shaw'), ('Anacortes–Orcas','Anacortes Orcas'),
     ('Anacortes–Friday Harbor','Anacortes Friday Harbor'), ('InterIsland','InterIsland'),
     ('Anacortes–San Juan subtotal','Ana Sj SubTotal')],
]
number = re.compile(r'(?<![\w.,%-])(?:[0-9]{1,3}(?:,[0-9]{3})+|[0-9]+)(?![\w.,%])')
rows = []
with tempfile.TemporaryDirectory() as tmp:
    binary = Path(tmp) / 'pdf-text'
    subprocess.run(['swiftc', '-module-cache-path', str(Path(tmp)/'modules'),
                    str(example/'scripts/pdf-text.swift'), '-o', str(binary)], check=True)
    for quarter in (1,2,3):
        pdf = base/'raw'/f'Washington-State-Ferry-Ridership-2026-Q{quarter}.pdf'
        doc = subprocess.check_output([binary,pdf],text=True)
        assert ('Jan 1, 2026 thru Mar 31, 2026','Apr 1, 2026 thru Jun 30, 2026',
                'Jul 1, 2026 thru Sep 30, 2026')[quarter-1] in doc
        pages = re.split(r'^PAGE \d+\s*$',doc,flags=re.M)[1:]
        extracted = []
        for page, (source, expected) in enumerate(zip(pages,routes),1):
            lines = source.splitlines()
            counts = [(i, number.findall(line)) for i,line in enumerate(lines)]
            counts = [(i, numbers) for i,numbers in counts if len(numbers)==16]
            assert len(counts)==len(expected),(quarter,page,len(counts))
            for (i, numbers),(route, label) in zip(counts,expected):
                context = ' '.join(re.findall('[A-Za-z]+',' '.join(lines[max(0,i-4):i+3])))
                assert label.casefold() in context.casefold(), (quarter,page,label,context)
                v = [int(n.replace(',','')) for n in numbers]
                assert v[0]==v[1]+v[9], (quarter,route)
                extracted.append([f'2026 Q{quarter}',route,page,v[0],v[1],v[9]])
        assert sum(row[3] for row in extracted[1:] if not row[1].endswith('subtotal'))==extracted[0][3]
        rows.extend(extracted)
with (base/'wsdot-quarterly-riders.csv').open('w',encoding='utf-8',newline='') as out:
    writer = csv.writer(out)
    writer.writerow(['quarter','segment','source_page','total_riders','vehicles_subtotal','passengers_subtotal'])
    writer.writerows(rows)

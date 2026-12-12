"""Match TOPIS station directions to service links with Shapely and pyproj."""

import argparse
from collections import defaultdict
from pathlib import Path
import csv
import gzip
import itertools
import math
import re

from pyproj import Transformer
from shapely.geometry import LineString, Point
from shapely.strtree import STRtree

PROJECT = Transformer.from_crs(4326, 5186, always_xy=True)
WGS84 = Transformer.from_crs(5186, 4326, always_xy=True)
ENDPOINTS = {
    '북단':(0,1), '북측':(0,1), '남단':(0,-1), '남측':(0,-1),
    '동단':(1,0), '동측':(1,0), '서단':(-1,0), '서측':(-1,0),
}

def read_csv(path):
    with gzip.open(path, "rt", encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def normal(label):
    label=re.sub(r'[^0-9A-Za-z가-힣]','',label or '').lower()
    return re.sub(r'(교차로|사거리)$','',label)

def all_roads(raw):
    table={row['링크ID']:row for row in read_csv(raw / 'seoul-service-links.csv.gz')}
    vertex=defaultdict(lambda:defaultdict(dict))
    with gzip.open(raw / 'seoul-link-vertices.csv.gz', 'rt', encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            ident=r['링크ID']
            if ident not in table:
                continue
            klass=r['Vertex사용구분코드']
            vertex[ident][klass][int(r['Vertex순서'])]=tuple(float(r[k]) for k in ('X좌표','Y좌표'))
    out=[]
    anchors=defaultdict(dict)
    for ident, classes in vertex.items():
        coords=classes.get('02') or classes.get('01')
        if not coords or len(coords)<2:
            continue
        line=LineString([PROJECT.transform(*coords[k]) for k in sorted(coords)])
        if line.length < 1 or line.is_empty:
            continue
        row=table[ident]
        out.append((ident,normal(row['도로명']),line,row))
        for side,geo in [('시작',line.coords[0]),('종료',line.coords[-1])]:
            key=normal(row[side+'노드명'])
            if len(key)>=3:
                anchors[key][row[side+'노드ID']]=Point(geo)
    return out, anchors

def expected_names(row):
    name=row['site_name'].split('(')[0]
    bracket=re.findall(r'\[([^]]+)\]',row['direction_descriptor'] or '')
    return {normal(x) for x in [name,*bracket]}-{''}

def parse_move(row):
    string=re.sub(r'\[[^]]+\]','',row['direction_descriptor'] or '').strip()
    pair=re.split(r'→|->|⇒|➔',string,maxsplit=1)
    if len(pair)==2:
        return [p.strip() for p in pair]
    return ['', '']

def vector(x,y):
    norm=math.hypot(x,y)
    return (x/norm,y/norm) if norm>1e-8 else (0,0)

def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]

def reference_direction(row,station,anchors):
    upstream,downstream=parse_move(row)
    left,right=ENDPOINTS.get(upstream[-2:]),ENDPOINTS.get(downstream[-2:])
    if left is not None and right == (-left[0],-left[1]):
        return right,'official cardinal endpoints'
    ls=[]
    for marker,sign in ((upstream,-1),(downstream,1)):
        named=list(anchors.get(normal(marker),{}).values())
        local=sorted((p.distance(station),p.x,p.y) for p in named if 60 <= p.distance(station) <= 2300)
        if not local:
            continue
        directions=[vector((x-station.x)*sign,(y-station.y)*sign) for dist,x,y in local]
        if all(dot(directions[0],v)>.85 for v in directions):
            ds=local[0][0]
            ls.append((directions[0],ds))
    if len(ls)==2 and dot(ls[0][0],ls[1][0])>.55:
        return vector(ls[0][0][0]+ls[1][0][0],ls[0][0][1]+ls[1][0][1]),'two official node landmarks'
    if len(ls)==1 and ls[0][1]<=1100:
        return ls[0][0],'one nearby official node landmark'
    return None, None

def geom_direction(line,p):
    at=line.project(p)
    first=line.interpolate(max(0,at-22))
    last=line.interpolate(min(line.length,at+22))
    return vector(last.x-first.x,last.y-first.y)

def match(roads, anchors, stations, max_dist, margin=4, min_cos=.78):
    tree=STRtree([r[2] for r in roads])
    choices={}
    coord={}
    reports={}
    by_site=defaultdict(list)
    for row in stations:
        key=row['site'],row['direction']
        p=Point(*PROJECT.transform(float(row['lon']),float(row['lat'])))
        coord[key]=p
        by_site[key[0]].append(key)
        names=expected_names(row)
        bearing,reason=reference_direction(row,p,anchors)
        upstream,downstream=(normal(x) for x in parse_move(row))
        options=[]
        for idx in tree.query(p.buffer(max_dist)):
            road_id,name,line,meta=roads[idx]
            dist=p.distance(line)
            if dist>max_dist or name not in names:
                continue
            if ((upstream and normal(meta['종료노드명'])==upstream) or
                (downstream and normal(meta['시작노드명'])==downstream)):
                continue
            axis=geom_direction(line,p)
            if axis==(0,0):
                continue
            options.append((dist,road_id,axis,meta))
        options.sort(key=lambda r:r[:2])
        choices[key]=options
        if bearing:
            selected=[(dist,rid,axis,m) for dist,rid,axis,m in options if dot(axis,bearing)>=min_cos]
            if selected and (len(selected)==1 or selected[1][0]-selected[0][0]>=margin):
                reports[key]=(selected[0],reason)
    for site,keys in by_site.items():
        if len(keys)!=2:
            continue
        a,b=keys
        if coord[a].distance(coord[b])<3:
            continue
        combinations=[]
        for p,q in itertools.product(choices[a],choices[b]):
            if p[1]==q[1] or dot(p[2],q[2])>-.65:
                continue
            if a in reports and p[1]!=reports[a][0][1]:
                continue
            if b in reports and q[1]!=reports[b][0][1]:
                continue
            combinations.append((p[0]+q[0],p,q))
        combinations.sort(key=lambda x:(x[0],x[1][1],x[2][1]))
        if combinations and (len(combinations)==1 or combinations[1][0]-combinations[0][0]>=2*margin):
            _,p,q=combinations[0]
            # Each proposed road must independently be substantially closer to its own station
            # than to the opposing direction's station when both are near both lines.
            cross_a=next((v[0] for v in choices[a] if v[1]==q[1]),None)
            cross_b=next((v[0] for v in choices[b] if v[1]==p[1]),None)
            if cross_a is not None and cross_a < p[0]+margin:
                continue
            if cross_b is not None and cross_b < q[0]+margin:
                continue
            reports.setdefault(a,(p,'separate official station coordinates'))
            reports.setdefault(b,(q,'separate official station coordinates'))
    # If the two directions at a spot cannot be reconciled, exclude the conflicting pair.
    for keys in by_site.values():
        if len(keys)!=2 or any(k not in reports for k in keys):
            continue
        a,b=keys
        p,q=reports[a][0],reports[b][0]
        if p[1]==q[1] or dot(p[2],q[2])>-.45:
            del reports[a]
            del reports[b]
    records={ (r['site'],r['direction']):r for r in stations}
    unique={}
    for key, (match,method) in sorted(reports.items(), key=lambda r:r[1][0][0]):
        dist,ident,_,m=match
        row=records[key]
        unique.setdefault(ident,dict(link_id=ident,site=key[0],traffic_direction=key[1],
            street=m['도로명'],district=m['권역코드명'],from_node=m['시작노드명'],to_node=m['종료노드명'],
            measured_direction=row['direction_descriptor'],match_method=method,distance_m=round(dist,2),
            flow_0800=row['08:00'],flow_1400=row['14:00'],flow_1800=row['18:00']))
    return unique

def write_matches(raw, output_dir):
    roads, anchors = all_roads(raw)
    stations = sorted(read_csv(output_dir / 'station-day.csv.gz'),
                      key=lambda r: (r['site'], r['direction']))
    close = match(roads, anchors, stations, 15)
    chosen = match(roads, anchors, stations, 25)
    assert len(roads) == 6403 and len(chosen) == 215
    assert set(close).issubset(chosen) and len(close) == 192

    ordered = sorted(chosen.values(), key=lambda r: (r['site'], r['traffic_direction']))
    for record in ordered:
        record['also_within_15m'] = int(record['link_id'] in close)
    with (output_dir / 'road-matches.csv').open('w', newline='', encoding='utf-8') as output:
        writer = csv.DictWriter(output, fieldnames=list(ordered[0]))
        writer.writeheader()
        writer.writerows(ordered)

    shapes = {link: line for link, _, line, _ in roads}
    with gzip.open(output_dir / 'road-vertices.csv.gz', 'wt', newline='', encoding='utf-8') as output:
        writer = csv.writer(output)
        writer.writerow(['link_id', 'vertex', 'longitude', 'latitude'])
        for link in sorted(chosen):
            for i, xy in enumerate(shapes[link].coords, 1):
                writer.writerow([link, i, *WGS84.transform(*xy)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    write_matches(args.raw, args.output_dir)

#!/usr/bin/env python3
"""Analyze reconstructed crop-circle geometry from CSV.

Creates:
- radius_classes.csv
- adjacency.csv (near-tangent/contact graph)
- polar_sequence.csv (angle-ordered sequence)
"""
from __future__ import annotations
import argparse, csv, math
from pathlib import Path
import numpy as np


def read_csv(path):
    rows=[]
    with open(path, newline='') as f:
        for r in csv.DictReader(f):
            rows.append({'id': int(r['id']), 'x': float(r['x']), 'y': float(r['y']), 'radius': float(r['radius'])})
    return rows


def kmeans_1d(vals, k, iters=100):
    vals=np.asarray(vals,float)
    qs=np.linspace(0,1,k+2)[1:-1]
    centers=np.quantile(vals, qs)
    for _ in range(iters):
        lab=np.argmin(np.abs(vals[:,None]-centers[None,:]),axis=1)
        new=np.array([vals[lab==j].mean() if np.any(lab==j) else centers[j] for j in range(k)])
        if np.allclose(new, centers): break
        centers=new
    order=np.argsort(centers)
    remap={old:new for new,old in enumerate(order)}
    labels=np.array([remap[int(x)] for x in lab])
    centers=centers[order]
    return labels, centers


def choose_k(vals, kmax=10):
    vals=np.asarray(vals,float)
    best_k=1; best_score=float('inf')
    n=len(vals)
    for k in range(1, min(kmax,n)+1):
        labels, centers=kmeans_1d(vals,k)
        sse=sum((vals[i]-centers[labels[i]])**2 for i in range(n))
        # simple BIC-like penalty
        score=n*math.log(sse/n + 1e-9) + k*math.log(max(n,2))*2.0
        if score<best_score:
            best_score=score; best_k=k
    return best_k


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('csv')
    ap.add_argument('--out', default='crop_geometry_analysis')
    ap.add_argument('--k', type=int, default=0, help='number of radius classes; 0=auto')
    ap.add_argument('--contact_tol', type=float, default=0.12, help='fractional tolerance for tangent/contact graph')
    args=ap.parse_args()
    rows=read_csv(args.csv); out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    radii=np.array([r['radius'] for r in rows])
    k=args.k or choose_k(radii)
    labels, centers=kmeans_1d(radii,k)
    xs=np.array([r['x'] for r in rows]); ys=np.array([r['y'] for r in rows])
    cx=float(xs.mean()); cy=float(ys.mean())
    for i,r in enumerate(rows):
        r['radius_class']=int(labels[i]+1)
        r['class_radius']=float(centers[labels[i]])
        r['rho']=float(math.hypot(r['x']-cx, r['y']-cy))
        r['theta_deg']=float((math.degrees(math.atan2(r['y']-cy, r['x']-cx))+360)%360)
    with open(out/'radius_classes.csv','w',newline='') as f:
        w=csv.DictWriter(f, fieldnames=['id','x','y','radius','radius_class','class_radius','rho','theta_deg'])
        w.writeheader(); w.writerows(rows)
    edges=[]
    for i,a in enumerate(rows):
        for b in rows[i+1:]:
            d=math.hypot(a['x']-b['x'], a['y']-b['y'])
            tangent=a['radius']+b['radius']
            gap=d-tangent
            tol=args.contact_tol*max(a['radius'], b['radius'])
            if abs(gap)<=tol:
                edges.append({'source':a['id'],'target':b['id'],'distance':d,'gap':gap})
    with open(out/'adjacency.csv','w',newline='') as f:
        w=csv.DictWriter(f, fieldnames=['source','target','distance','gap']); w.writeheader(); w.writerows(edges)
    seq=sorted(rows, key=lambda r: (r['theta_deg'], r['rho']))
    with open(out/'polar_sequence.csv','w',newline='') as f:
        w=csv.DictWriter(f, fieldnames=['id','radius_class','radius','rho','theta_deg']); w.writeheader(); w.writerows([{k:r[k] for k in ['id','radius_class','radius','rho','theta_deg']} for r in seq])
    print(f'Wrote analysis to {out}')
    print(f'Radius classes k={k}: '+', '.join(f'{c:.2f}' for c in centers))
    print(f'Contact edges: {len(edges)}')

if __name__=='__main__':
    main()

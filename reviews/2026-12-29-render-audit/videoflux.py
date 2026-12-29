import json,glob,sys
D=sys.argv[1] if len(sys.argv)>1 else '/home/tobias/neutronstars/output/flyby_iron_dev'
rows=[]
for f in sorted(glob.glob(D+'/*.json')):
    m=json.load(open(f))
    def find(o,k):
        if isinstance(o,dict):
            if k in o: return o[k]
            for v in o.values():
                r=find(v,k)
                if r is not None: return r
    q,i,rad,mode,g=(find(m,k) for k in('star_flux','star_flux_image','star_radius_px','star_mode','disc_grid_residual'))
    if q is None: continue
    n=len(q)//4
    e=max((abs(i[b]/q[b]-1),i[b]/q[b]-1,b) for b in range(n))
    rows.append((f[-10:-5],rad,mode,e[1],e[2],g))
print(len(rows),'frames; bar 1e-6')
bad=[r for r in rows if abs(r[3])>1e-6]
print('frames with |image/quadrature-1| > 1e-6:',len(bad),' modes',{r[2] for r in bad})
for mode in {r[2] for r in rows}:
    s=[r for r in rows if r[2]==mode]; w=max(s,key=lambda r:abs(r[3])); print(mode,len(s),'frames, worst',w)
srt=sorted(rows,key=lambda r:r[1])
for a in srt:
    if 40<a[1]<130: print(a)
print('largest disc_grid_residual',max(rows,key=lambda r:r[5]))

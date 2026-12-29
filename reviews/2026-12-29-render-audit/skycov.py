import numpy as np, json
d='/home/tobias/neutronstars/refs/data/big/sky/catalogue/dev/'
raw=np.fromfile(d+'cells.bin',dtype='<u8'); print('cells.bin u64s',raw.size,raw[:3],raw[-2:])
off=raw if raw.size==196609 else raw
n=np.diff(off.astype(np.int64)); print('level-7 cells',n.size,'stars',n.sum())
for t in (1,5,20,100): print(f'cells with >= {t} stars: {(n>=t).mean():.4f} of the sky')
dense=n>=20; print('stars in dense cells',n[dense].sum(),' outside',n[~dense].sum())
f=np.memmap('/home/tobias/neutronstars/output/hero/hero.fits',dtype='>f4',mode='r',offset=2880,shape=(16,2160,3840))
b=np.asarray(f[5],dtype=np.float64)
yy,xx=np.mgrid[0:2160,0:3840]; r=np.hypot(xx-1919.5,yy-1079.5)
sky=r>490
z=(b==0)&sky
print('hero band 5: sky pixels exactly 0: %.4f of the sky pixels'%(z.sum()/sky.sum()))
print('sky pixels lit',int((sky&~z).sum()),' median lit',np.median(b[sky&~z]) if (sky&~z).any() else None,' star peak',b[~sky].max())
for q in (50,90,99,99.9): print('percentile',q,np.percentile(b[sky],q))

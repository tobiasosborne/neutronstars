import re,sys
import numpy as np
t=open(sys.argv[1]).read()
blocks=re.split(r"\n(?=iron|black)",t)
import collections
G=collections.defaultdict(list)
for b in blocks:
    k=' '.join(b.split()[:2]); f=lambda s:[float(x.strip(" '")) for x in s.split(',')]
    e=f(re.search(r"phase err \[(.*?)\]",b).group(1))
    n=lambda w:[float(x.strip(" '")) for x in re.search(w+r"\s+\[(.*?)\]",b).group(1).split(',')]
    i,tr,fr=n('independent'),n('trace'),n('frame'); m=re.search(r'frame/that-1 (\S+)',b)
    G[k].append((e,i,tr,fr,float(m.group(1)) if m else 0))
for k,v in G.items():
    I=max(x[1][0] for x in v); a=lambda q:np.array([[x[q][c]-x[1][c] for c in range(4)] for x in v])/I
    s=np.array([x[2][3]/x[1][3] if x[1][3] else np.nan for x in v])
    print(k,len(v),'pixels; max err n,k,g,phase',np.abs([x[0] for x in v]).max(0)); print('   trace-indep over I_max, I Q U:',np.abs(a(2)[:,:3]).max(0),' V trace / V independent:',s.min(),s.max()); print('   frame-indep over I_max, I Q U:',np.abs(a(3)[:,:3]).max(0), 'V sign-flipped:',np.abs([x[3][3]+x[1][3] for x in v]).max()/I, ' blackbody direct:',max(abs(x[4]) for x in v))

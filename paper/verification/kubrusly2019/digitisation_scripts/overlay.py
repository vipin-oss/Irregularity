import json, sys
sys.path.insert(0,'.')
from digitise2 import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=json.load(open('digitised2.json'))
fig,ax=plt.subplots(2,2,figsize=(12,8))
for a,name in zip(ax.ravel(),CAL):
    c=CAL[name]; im=Image.open(D+name+'.png'); px2x,px2v,x2px,v2px,sx,sy=cal(c)
    W,H=im.size; a.imshow(im,extent=[px2x(0),px2x(W),px2v(H),px2v(0)],aspect='auto',alpha=0.45)
    for k,col in (('grey','b'),('black','r')):
        p=np.array(R[name]['curves'][k]); a.plot(p[:,0],p[:,1],'.',ms=1.5,color=col)
    for k,col in (('open','g'),('filled','m')):
        for s in R[name]['symbols'][k]: a.plot(s['x_dig'],s['y'],'x',color=col,ms=7)
    a.set_xlim(-0.1,5.1); a.set_title(name)
plt.tight_layout(); plt.savefig('check.png',dpi=90)

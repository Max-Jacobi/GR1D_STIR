# 13-species composition file -> the 30-species network (pynet order). The mass
# the 13 species do not hold (iron core, H envelope) is distributed so that
# the composition reproduces the profile's Ye: p + ni56 if its Ye > 0.5,
# ni56 + fe56 down to 26/56, fe56 + n below.
import numpy as np
sp13="he4 c12 o16 ne20 mg24 si28 s32 ar36 ca40 ti44 cr48 fe52 ni56".split()
sp30="n p he4 c12 n13 n14 o16 f18 ne20 ne21 na22 na23 mg24 al27 si28 p31 s32 ar36 ca40 ti44 cr48 mn51 fe52 fe54 fe56 co55 co56 co57 ni56 ni58".split()
Z30=dict(n=0,p=1,he4=.5,fe56=26/56,ni56=.5)
src='profiles/s13.6_S16.short'; dst='profiles/s13.6_S16_net30.short'
c=np.loadtxt(src+'_compo',skiprows=1); ye=np.loadtxt(src,skiprows=1)[:,6]
X13=c[:,1:]; n=len(X13); X=np.zeros((n,30)); ix=sp30.index
for j,s in enumerate(sp13): X[:,ix(s)]=X13[:,j]
m=np.maximum(1-X13.sum(1),0); yl=np.where(m>1e-12,(ye-0.5*X13.sum(1))/np.maximum(m,1e-12),0.5)
for i in range(n):
    y=yl[i]
    if y>=0.5:   g=min(2*y-1,1); a,b,fa,fb='p','ni56',g,1-g
    elif y>=26/56: f=(0.5-y)/(0.5-26/56); a,b,fa,fb='fe56','ni56',f,1-f
    else:        g=max(1-y*56/26,0); a,b,fa,fb='n','fe56',g,1-g
    X[i,ix(a)]+=fa*m[i]; X[i,ix(b)]+=fb*m[i]
zz=np.full(30,.5); zz[ix('n')]=0; zz[ix('p')]=1; zz[ix('fe56')]=26/56
print('max |sum X - 1| %.1e   max |Ye_comp - Ye| %.2e   max X_n %.3f'%(abs(X.sum(1)-1).max(),abs(X@zz-ye).max(),X[:,0].max()))
open(dst,'w').write(open(src).read())
with open(dst+'_compo','w') as o:
    o.write('%d %d\n'%(n,30))
    for i in range(n): o.write('%d '%(i+1)+' '.join('%.10e'%x for x in X[i])+'\n')

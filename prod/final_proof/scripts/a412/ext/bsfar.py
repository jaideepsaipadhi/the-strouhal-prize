import numpy as np
def W2(x,y): r=np.hypot(x,y); return (1+r)*(1+r-x)
# integrate 1/(4pi^2 |p-q|^2 W(q)^2) over q: x>=100, log-spaced grid
xs=100+np.expm1(np.linspace(0,np.log(1e6),3000)); ys=np.sinh(np.linspace(-np.arcsinh(1e6),np.arcsinh(1e6),6001))
dx=np.gradient(xs); dy=np.gradient(ys); X,Y=np.meshgrid(xs,ys,indexing='ij'); dA=np.outer(dx,dy)
w=dA/W2(X,Y)
for x0 in [0,30,50,60,70]:
  for y0 in [0,5]:
    I=(w/((X-x0)**2+(Y-y0)**2)).sum()/(4*np.pi**2); print('p=(%d,%d): sup|u| per unit ||W om|| <= %.4f'%(x0,y0,np.sqrt(I)))

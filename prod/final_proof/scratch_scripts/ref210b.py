import sys,io,contextlib,numpy as np
sys_path_fix=__import__('sys').path.insert(0,'/root/cyl/prod/final_proof/scripts')
sys.argv=['g3_209.py','0.4355','1','core']
src=open('g3_209.py').read().split('for K in [64')[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
K=np.array([120,150,200,300,480,960]);yS=np.array([4.7926e-02,4.5331e-02,4.2189e-02,3.8126e-02,3.3899e-02,2.8498e-02])
N1c=np.array([1.9538,2.0618,2.2094,2.4342,2.7201,3.1941]);N1e=np.array([7.5447,7.9645,8.5376,9.4093,10.518,12.355])
U,g=1.3895,8.2634
for fy in (1,5.3):
 for kk in range(120,241,10):
  t=bound(kk)['T']/kk; a=np.interp(kk,K,yS)*fy
  y=a+t*(U*np.interp(kk,K,N1c)+g*1.6184); x=t*(U*np.interp(kk,K,N1e)+g*3.3329)
  print(fy,kk,round(t,4),round(y,3),round(x,3),round(x*y,3))

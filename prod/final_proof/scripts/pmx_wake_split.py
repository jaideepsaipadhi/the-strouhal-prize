# split of Theta(300,0) into wake-deficit part and source (F/2pi r) part; INDICATIVE
import sys, numpy as np
sys.argv=[sys.argv[0]]
import importlib.util
spec=importlib.util.spec_from_file_location("pw","pmx_wake.py"); pw=importlib.util.module_from_spec(spec); spec.loader.exec_module(pw)
F=pw.F; nu=pw.nu
def wake(y1,y2): return np.where(y1>0, F/np.sqrt(4*np.pi*nu*np.maximum(y1,1e-9))*np.exp(-y2**2/(4*nu*np.maximum(y1,1e-9))),0.0)
def src(y1,y2): return F/(2*np.pi*np.maximum(np.hypot(y1,y2),1e-9))
mode=sys.argv[1] if len(sys.argv)>1 else 'wake'
for name,f in [('wake',wake),('source',src)]:
    pw.Vmod=f
    for x0 in [100,300]:
        print(name,x0,round(pw.theta(x0,0,100.0),3),flush=True)

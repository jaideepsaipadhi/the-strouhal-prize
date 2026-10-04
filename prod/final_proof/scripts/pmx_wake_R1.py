# R1-scaling of Theta (k=0 wake+source model); INDICATIVE
import sys, importlib.util
sys.argv=[sys.argv[0]]
spec=importlib.util.spec_from_file_location("pw","pmx_wake.py"); pw=importlib.util.module_from_spec(spec); spec.loader.exec_module(pw)
for R1,x0 in [(1000.0,1000),(1000.0,3000),(1e4,3e4)]:
    print(R1,x0,round(pw.theta(x0,0,R1),3),flush=True)

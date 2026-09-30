import sys, time
sys.argv=['arb226.py']; __file__='/root/cyl/prod/final_proof/scripts/arb226.py'
import os; os.environ['NG']='20'
exec(open('arb226.py').read().replace("if __name__ == '__main__':", "if False:"))
t=time.time(); B=bessel_block(arb(120)); print('bb',time.time()-t, flush=True)
t=time.time(); print(B['supY'](2.0)); print('supY',time.time()-t, flush=True)
t=time.time(); print(B['iY'](1,37.0)); print('iY',time.time()-t, flush=True)
t=time.time(); print(B['iS2'](1,1.004)); print('iS2',time.time()-t, flush=True)
t=time.time(); print(gint(30.0)); print('gint',time.time()-t, flush=True)
import faulthandler; faulthandler.dump_traceback_later(20, exit=True)
GD=galerkin_data(20); print('gd',flush=True)
t=time.time(); r=bounds('120',GD,20); print(time.time()-t, r['N0'], r['NU'])

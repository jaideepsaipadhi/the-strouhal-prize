# the closing inequality with the t_j of the proved forms (917) and the weights of 916 ; P: what the tails of the flow for r > 2600 (916, Lemma 9) and the second version of the flow (919, section 8) cost
# usage: T917b.py [P]      env SUP=1: upper bound for all y
# corrected on Dec 30 (920, section 7): the factors 1.0446 ... are (1 + gamma/(1-s))^(1/2) and belong to t_j^(1/2), so t_j gets their square ; kappa_S is divided by 1 + 3P too ; R gets the factor of the weights beta_i
import os,subprocess,sys
os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
near=(1.0446,dict(a1=1.4e6,b1=1e5,d1=500,A2=750,MX=4.8e7*1.0752));ba=(1.0005,dict(end=800,side1=5.3,nuT=2.3));bb=(1.0569,dict(f2=4.9,side2=4.3,yA2=.135,Rt=.053,T12=9.));eta=(1.0004,dict(T11=24700,T11y=273,a=1.1e7,da=22,db=1.43,b=5.1e5));P=float(sys.argv[1]) if len(sys.argv)>1 else .002
def run(**k):
    T=dict(oscT=.0123,oscF=.0037,uz=.135,u2z=.0027,umax=2.31,Xt=2905.5,Ce=22.1,E=12.05,z4=228.2,Dd=7.75e4,D=6.69,j2=32.3,KS=.028,R700=1400*1.0004,H=1.2,p1=.676,lam=.03,ca=1.265,CA=18.7,CB=2.07,NA=1.7,R=.1371,C3=.2,Ta=2.,Tb=1.5,fa=1.26,fb=.06)
    for f,D in (near,ba,bb,eta): T.update({q:f**2*v*(1+3*P) for q,v in D.items()})                         # J and the weights beta_i are divided by 1 - P
    for q in ('Xt','Ce','E','D'): T[q]*=1+P
    for q in ('z4','R'): T[q]*=1+P/2
    T['Dd']*=1+P;T['KS']/=1+3*P;T.update(k);return subprocess.run(['python3','close18.py'],env=dict(os.environ,SUP=os.environ.get('SUP',''),T=','.join('%s:%.8g'%kv for kv in T.items())),capture_output=True,text=True).stdout
if __name__=='__main__':
    for R in (0,.05,.1,.15,.2,.25): print('R=%.2f'%R,run(R=R).split('\n')[0])
    print('final constants (R <= 0.1371):');print(run())

"""917: the data of the form M (mform.py) on every cell: polynomials that are upper bounds of the weights, wt, pf.  From guaranteed bounds of the flow (oscb.py) and of the cut-off functions.
 The weights are  Waa a^2 + Wbb b^2 + Wcc chi^2 + 2 Wac a chi  (per unit of area) for the steady part v = (a, b) = (chi_y, -chi_x).  Every cell is cut into N1 x N2 small rectangles ; there each factor is bounded from both sides,
 a polynomial is fitted, and the largest amount by which the weights can exceed it anywhere is added to its constant term.
 usage: w917.py GROUP OUT flow1.npz flow2.npz ...     GROUP: box (912, section 3), eta (wake tensor, partition at R), near (r < 1.32 r1, |U~|, |X c|), osc (harmonics |k| <= 5), none     env: T = 'name:value,...' (the numbers t_j), PF=1 (factor of the first eps-term for the steady part alone), SPL, MXF = npz with cellwise bounds of max |X c|^2"""
import sys,os;import numpy as np
eta,nu,C0,delta=.3,.04,.002,.2
def s5(t): t=np.clip(t,0,1);return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2,60*t*(1-t)*(1-2*t)
LIP=(1.875,5.7736,60.)                                                                        # Lipschitz constants of S5, S5', S5''
def rng(f,lo,hi,L,n=4):
    """upper bound of |f| on [lo,hi] (arrays of cells) from n+1 samples and the Lipschitz constant L"""
    t=lo[None]+(hi-lo)[None]*np.linspace(0,1,n+1)[:,None];return abs(f(t)).max(0)+L*(hi-lo)/(2*n)
def ranges(c):
    ra,rb,t0,t1=c[:,:4].T;xx=np.stack([ra*np.cos(t0),rb*np.cos(t0),ra*np.cos(t1),rb*np.cos(t1)]);x0,x1=xx.min(0),xx.max(0);ax1=np.maximum(abs(x0),abs(x1));ax0=np.where((x0<=0)&(x1>=0),0.,np.minimum(abs(x0),abs(x1)));s=np.minimum(np.sin(t0),np.sin(t1));y0=ra*np.maximum(s,0);y1=rb*np.where((t0<=np.pi/2)&(t1>=np.pi/2),1.,np.maximum(np.sin(t0),np.sin(t1)));return ax0,ax1,y0,y1
def cutoffs(c,p,q,s,t):
    """upper bounds on the cells of A, |A'|, |A''|, B, |B'|, |B''|, y|B''|, zeta = 1 - A B"""
    ax0,ax1,y0,y1=ranges(c);u0,u1=np.clip((ax0-p)/(q-p),0,1),np.clip((ax1-p)/(q-p),0,1);A=1-s5(u0)[0];Am=1-s5(u1)[0];A1=rng(lambda v:s5(v)[1],u0,u1,LIP[1])/(q-p);A2=rng(lambda v:s5(v)[2],u0,u1,LIP[2])/(q-p)**2;z=u1<=0;A1[z]=0;A2[z]=0;z=u0>=1;A1[z]=0;A2[z]=0
    L=np.log(t/s);v0,v1=[np.clip(np.log(np.maximum(y,1e-9)/s)/L,0,1) for y in (y0,y1)];B=1-s5(v0)[0];Bm=1-s5(v1)[0];yy=np.maximum(y0,s);B1=rng(lambda v:s5(v)[1],v0,v1,LIP[1])/L/yy;B2y=(rng(lambda v:s5(v)[2]/L**2-s5(v)[1]/L,v0,v1,LIP[2]/L**2+LIP[1]/L))/yy;z=(v1<=0)|(v0>=1);B1[z]=0;B2y[z]=0
    return dict(A=A,A1=A1,A2=A2,B=B,B1=B1,B2y=B2y,B2=B2y/yy,Z=1-Am*Bm,y1=y1)
def part(c,R,q=3.):
    """eta(r) = cos(pi/2 S5(ln(r/R)/ln q)): upper bounds of eta and |eta'|"""
    ra,rb=c[:,0],c[:,1];l=np.log(q);u0,u1=np.clip(np.log(ra/R)/l,0,1),np.clip(np.log(rb/R)/l,0,1);e=np.cos(np.pi/2*s5(u0)[0]);d=np.pi/2*rng(lambda v:np.sin(np.pi/2*s5(v)[0])*s5(v)[1],u0,u1,5.7736+np.pi/2*1.875**2)/l/ra;z=(u1<=0)|(u0>=1);d[z]=0;return e*(u0<1),d
def low_(f,lo,hi,L,n=4):
    """lower bound of |f| on [lo,hi]"""
    t=lo[None]+(hi-lo)[None]*np.linspace(0,1,n+1)[:,None];return np.maximum(abs(f(t)).min(0)-L*(hi-lo)/(2*n),0)
from numpy.polynomial.legendre import legvander,legder
def dvander(x,d): return np.stack([np.polynomial.legendre.legval(x,legder(np.eye(d+1)[j])) if j else 0*x for j in range(d+1)],1)
def upper(c,W,N1,N2,d1=2,d2=int(os.environ.get('DEG','15')),nb=200):
    """c: cells (n,4+) ; W(sub, i): bounds hi, lo (4, m) of Waa, Wbb, Wcc r^2, Wac r on the rectangles sub (m,4) of the cells i ; for the first three only hi matters  ->  coefficients (n, 4, d2+1, d2+1) of polynomials with  W <= polynomial form"""
    n=len(c);out=np.zeros((n,4,d2+1,d2+1));xc,yc=(2*np.arange(N1)+1)/N1-1,(2*np.arange(N2)+1)/N2-1;Vx,Vy=legvander(xc,d1),legvander(yc,d2);ten=lambda X,Y:np.einsum('pi,qj->pqij',X,Y).reshape(N1*N2,-1);A,Ax,Ay=ten(Vx,Vy),ten(dvander(xc,d1),Vy)/N1,ten(Vx,dvander(yc,d2))/N2;w=np.outer(1/np.sqrt(1.02-xc**2),1/np.sqrt(1.002-yc**2)).ravel()**.5;Pi=np.linalg.pinv(A*w[:,None])*w;i_,j_=np.arange(d1+1.),np.arange(d2+1.);one=lambda k:k*(k+1)/2;two=lambda k:(k-1)*k*(k+1)*(k+2)/8;G2=.5*two(i_)[:,None]/N1**2+.5*two(j_)[None]/N2**2+one(i_)[:,None]*one(j_)[None]/(N1*N2)
    for k in range(0,n,nb):
        q=c[k:k+nb];m=len(q);x0,h1=np.log(q[:,0]),np.log(q[:,1]/q[:,0]);u=np.linspace(0,1,N1+1);v=np.linspace(0,1,N2+1);sub=np.empty((m,N1,N2,4));sub[...,0]=np.exp(x0[:,None]+h1[:,None]*u[:-1])[:,:,None];sub[...,1]=np.exp(x0[:,None]+h1[:,None]*u[1:])[:,:,None];sub[...,2]=(q[:,2,None]+(q[:,3]-q[:,2])[:,None]*v[:-1])[:,None];sub[...,3]=(q[:,2,None]+(q[:,3]-q[:,2])[:,None]*v[1:])[:,None]
        hi,lo=W(sub.reshape(-1,4),np.repeat(np.arange(k,k+m),N1*N2));lo[:3]=hi[:3];hi,lo=[z.reshape(4,m,-1) for z in (hi,lo)];C=np.einsum('ap,kmp->kma',Pi,.5*(hi+lo));P=np.einsum('pa,kma->kmp',A,C);var=abs(np.einsum('pa,kma->kmp',Ax,C))+abs(np.einsum('pa,kma->kmp',Ay,C))+np.einsum('kma,a->km',abs(C),G2.ravel())[:,:,None]                      # var: variation of the polynomial inside a small rectangle
        e=np.maximum(hi-P+var,0).max(2);e[3]=np.maximum(hi[3]-P[3]+var[3],P[3]-lo[3]+var[3]).max(1);sm=np.sin(.5*(q[:,2]+q[:,3]));C=C.reshape(4,m,d1+1,d2+1);C[0,:,0,0]+=e[0]+e[3]*sm;C[1,:,0,0]+=e[1];C[2,:,0,0]+=e[2]+e[3]/sm;out[k:k+m,:,:d1+1,:d2+1]=C.transpose(1,0,2,3)
    return out
def eps1(r,XS=120.22150469537108): s=np.clip(1-r/XS,0,None);return .25+4*(1-s*s)                 # upper bound of the first multiplier (g(r) .06 + ... <= this)
def pfactor(c,f,s=.9):
    """q/(1+q) , q = s/( delta eps (A2^2/(eta nu) + B2^2/C0) ):  the first eps-term for the steady part alone, after the coupling to the other harmonics has been paid with the part s of their reserve"""
    q=s/(delta*eps1(c[:,1])*(f['A2']**2/(eta*nu)+f['B2']**2/C0)*(1+1e-9)+1e-300);return q/(1+q)
if __name__=='__main__':
    G,OUT=sys.argv[1:3];tt=[np.load(f) for f in sys.argv[3:]];names=max((z['names'].item().split() for z in tt),key=len);c=np.concatenate([np.c_[z['t'],np.repeat(z['t'][:,[names.index('So')]],len(names)-z['t'].shape[1],1)] for z in tt])                  # (tables without the columns S2..S5: So is an upper bound);
    if os.environ.get('SPLITTH'):                                                             # finer cells in theta: the cells are cut at these angles (the bounds of the flow are kept) ; the cells must then be computed with the same angles in TH0
        o=[]
        for q in c:
            g_=[q[2]]+[v for v in (float(a) for a in os.environ['SPLITTH'].split(',')) if q[2]+1e-9<v<q[3]-1e-9]+[q[3]]
            for a,b in zip(g_[:-1],g_[1:]): q2=q.copy();q2[2],q2[3]=a,b;o.append(q2)
        c=np.array(o)
    f={n:c[:,i] for i,n in enumerate(names)};T={k:float(v) for k,v in (p.split(':') for p in os.environ.get('T','').split(',') if p)};n=len(c);pf=pfactor(c,f,float(os.environ.get('SPL','.9'))) if int(os.environ.get('PF','1')) else np.ones(n);BOX=(100.,300.,20.,200.);t=lambda k:T.get(k,np.inf);MX=np.r_[np.load(os.environ['MXF'])['M'],np.zeros(n)][:n] if os.environ.get('MXF') else np.zeros(n)                # (beyond its table the products with the explicit part are estimated by hand: 915, Lemma 3)
    def Wbox(q,i):
        p_,q_,s_,t_=BOX;z=cutoffs(q,*BOX);ax0,ax1,y0,y1=ranges(q);L=np.log(t_/s_);u0,u1=np.clip((ax0-p_)/(q_-p_),0,1),np.clip((ax1-p_)/(q_-p_),0,1);v0,v1=[np.clip(np.log(np.maximum(y,1e-9)/s_)/L,0,1) for y in (y0,y1)];A1l=low_(lambda v:s5(v)[1],u0,u1,LIP[1])/(q_-p_);Bl=1-s5(v1)[0];B1l=low_(lambda v:s5(v)[1],v0,v1,LIP[1])/L/np.maximum(y1,s_);rb,ra=q[:,1],q[:,0]
        KK=1-s5(np.log(q[:,0]/T.get('R2',209999.))/np.log(3.))[0];u2=(f['u1']**2+f['u2']**2)[i];gz=(z['A1']*z['B'])**2+(z['A']*z['B1'])**2;hz=2*z['y1']**2*((z['A2']*z['B'])**2+2*(z['A1']*z['B1'])**2+(z['A']*z['B2'])**2);lz=(z['A2']*z['B']+z['A']*z['B2'])**2
        wa=z['A1']*z['B']**2/t('end')+4*KK*z['Z']**2*f['u2'][i]**2/t('T12')+u2*(gz+hz)/t('Rt')+12*nu**2*(z['A']*z['B1'])**2/t('nuT')
        wb=18*z['A1']**2*z['B']**2/t('f2')+4*z['A']*z['B1']**2/t('side1')+z['A']*z['B2y']**2/t('side2')+(z['y1']*z['A2']*z['B'])**2/t('yA2')+4*KK*z['Z']**2*f['u1'][i]**2/t('T12')+u2*(gz+hz)/t('Rt')+12*nu**2*(z['A1']*z['B'])**2/t('nuT')
        wc=z['A1']*z['B1']**2/t('end')+2*(z['A2']*z['B'])**2/t('f2')+3*nu**2*lz/t('nuT');lo=np.zeros((4,len(q)));lo[3]=-z['A1']*z['B']*z['B1']*rb/t('end');return np.stack([wa,wb,wc*rb**2,-A1l*Bl*B1l*ra/t('end')]),lo
    def Weta(q,i):                                                                            # wake tensor T11 up to 3 R2, partition at R
        z=cutoffs(q,*BOX);e,d=part(q,T.get('R',1400.));k=.05;K=1-s5(np.log(q[:,0]/T.get('R2',209999.))/np.log(3.))[0]
        wa=(4*(1+k)*f['u1'][i]**2*K)*z['Z']**2/t('T11')+4*K*z['Z']**2*f['u1y'][i]**2/t('T11y')+e**2/t('a')+d**2/t('da')
        wb=(4*(1+1/k)*f['u2'][i]**2*K)*z['Z']**2/t('T11')+e**2/t('b')+d**2/t('db');return np.stack([wa,wb,0*wa,0*wa]),np.zeros((4,len(q)))
    def Wnear(q,i):                                                                           # r < 1.32 r1, products with the oscillating flow and with the explicit part
        r1=T.get('r1',250.);e1,d1=part(q,r1,1.32);wa=e1**2/t('a1')+d1**2/t('d1')+f['A2'][i]**2/t('A2')+MX[i]/t('MX');wb=e1**2/t('b1')+d1**2/t('d1')+f['A2'][i]**2/t('A2')+MX[i]/t('MX');return np.stack([wa,wb,0*wa,0*wa]),np.zeros((4,len(q)))
    def Wosc(q,i): w=T['KS']*f['S6'][i];return np.stack([w,w,0*w,0*w]),np.stack([w,w,0*w,0*w])          # harmonics |k| <= 5 together: their coupling to |k| >= 6 through the strain (|S~| = So ; for the steady part only S_l with l >= 6)
    WT=np.zeros((n,5));LK=(10.,10.,5.,3.,1.)                                                     # WT[k-1]: weight of |v_k|^2 , k = 1..5 ;  2 |v_k . S~ v_H| <= LK s_(6-k) |v_k|^2 + s_(6-k)/LK |v_H|^2  for the harmonics |k'| >= 6 (v_H), s_j = Sj , s_1 = So
    if G=='osc': WT=T['KS']*np.stack([f[q]*l for q,l in zip(('S5','S4','S3','S2','So'),LK)],1);pf[:]=1.
    N1,N2=[int(v) for v in os.environ.get('SUB','8,256').split(',')];P=np.zeros((n,4,1,1)) if G=='none' else upper(c,dict(box=Wbox,eta=Weta,near=Wnear,osc=Wosc)[G],N1,N2)
    np.savez(OUT,t=np.c_[c[:,:4],pf,WT],P=P);print('%d cells ; largest constant terms of Waa %.3g Wbb %.3g Wcc r^2 %.3g Wac r %.3g ; wt %.3g ; smallest pf %.3f at r=%.3g'%(n,*abs(P[:,:,0,0]).max(0),WT.max(),pf.min(),c[pf.argmin(),0]))

"""frozen216.py (doc 216: frozen210 + DATA=win window data r<RW, optional TAIL=1 const-psi tail column for m=0 flux)
frozen210.py -- doc 210 (route c, leading term): FROZEN (Ubar = 0) Dirichlet-Stokes ring coupling y_S(k, m), exact per
# mlist tokens: 0F = m=0 free flux (psi(1)=0 gauge, true NS m=0); 0Z or 0 = clamped psi(1)=psi(R)=0 (pipeline ops/thom zero-flux)
azimuthal mode m (the frozen operator is rotation-invariant), 1-D FD in x = log r.
Core D = (1, R), no-slip both walls. Data psi_f in H^1_0(1, rho_b), ||f|| = ||grad psi_f||.  Output: stream-cut vorticity-row
residual s = L(cut psi) - cut L psi, L psi = i Om k A2 psi + nu A2 e^{-2x} A2 psi (weak row, A2 = -d_xx + m^2), cut = 1 - log-
smoothstep(rcp, rc); ||s||_{H^-1} (Dirichlet).  y_S = sup ||s||_{-1}/||f|| via G = T Kd^-1 T^H on the ring rows. FLOAT (IND).
usage: python3 frozen210.py hx mlist k1 k2 ...   (mlist e.g. 0,1,2,3,5,8)   env: R RB RCP RC"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.linalg as la, sys, os
nu=2/65; Om=0.4365431628
R=float(os.environ.get('R',100)); RB=float(os.environ.get('RB',34.7)); RCP=float(os.environ.get('RCP',37)); RC=float(os.environ.get('RC',50))
hx=float(sys.argv[1]); ms=[v for v in sys.argv[2].split(',')] ; ks=[float(v) for v in sys.argv[3:]]
n=int(round(np.log(R)/hx)); h=np.log(R)/n; x=h*np.arange(n+1); r=np.exp(x); E=np.exp(-2*x)
t=np.clip((x-np.log(RCP))/np.log(RC/RCP),0,1); cut=1-((6*t**5-15*t**4+10*t**3) if os.environ.get("CUT")=="5" else (3*t*t-2*t**3))
ni=n-1; I=np.arange(1,n)
def A2(m, ncols):  # rows = interior 1..n-1; columns: full nodes 0..n
    rows=np.r_[I,I,I]-1; cols=np.r_[I-1,I,I+1]
    vals=np.r_[-np.ones(ni),(2+m*m*h*h)*np.ones(ni),-np.ones(ni)]/h**2
    return sp.csr_matrix((vals,(rows,cols)),shape=(ni,n+1))
Pint=sp.eye(n+1,format='csr')[:,1:n]
def Lfull(m,lam):   # interior rows, full-node columns, omega computed with ZERO outside (used only on S rows: cut psi smooth there)
    A=A2(m,n+1); Om_=sp.diags(np.r_[0,E[1:n],0])@Pint@A
    return lam*A+nu*A@Om_
# ring rows (where commutator is nonzero) with margin
rowsS=np.where((r[1:n]>RCP*np.exp(-3*h))&(r[1:n]<RC*np.exp(3*h)))[0]
colsS=np.arange(max(rowsS.min()-2,0)+0, rowsS.max()+3+1)  # full-node indices touched (row i -> nodes i..i+2 in full idx), widened
DATA=os.environ.get('DATA','core')   # core: psi_f in H1_0(1,rho_b), ||grad psi||;  allL2: psi in H1_0(1,R), ||grad psi||;  allHm1: psi in H1_0(1,R), ||psi||_{L2(r dr)}
RA=float(os.environ.get('RA',28.9))
FLUXDATA=(DATA=='allL2F')
RW=float(os.environ.get('RW',1.5)); TAIL=os.environ.get('TAIL','0')=='1'
dm=(r[1:n]<RW) if DATA=='win' else (r[1:n]<RB) if DATA=='core' else ((r[1:n]>RA)&(r[1:n]<R*np.exp(-0.05))) if DATA=='ext' else np.ones(ni,bool); dmi=np.where(dm)[0]
def run(ms_,k):
    free=(ms_=='0F'); m=int(ms_.rstrip('FZ'))
    lam=1j*Om*k; A=A2(m,n+1)
    Ad=(A@Pint).tocsc(); Kd=Ad[dmi][:,dmi].tocsc() if DATA!='allHm1' else sp.diags(np.exp(2*x[1:n])).tocsc()
    L=Lfull(m,lam); Cc=sp.diags(cut)
    Cm=(L@Cc-sp.diags(cut[1:n])@L).tocsr()[rowsS]          # commutator rows on S: (nS x n+1)
    # solution operator Sol: data psi_f (interior dm nodes) -> psi full nodes
    if not free:
        rows=[];cols=[];vals=[]
        for j in range(n+1):
            for (jj,c) in ((j-1,-1/h**2),(j,2/h**2+m*m),(j+1,-1/h**2)):
                if jj==-1: jj=1
                if jj==n+1: jj=n-1
                if 1<=jj<=n-1: rows.append(j);cols.append(jj-1);vals.append(c*E[j])
        W=sp.csr_matrix((vals,(rows,cols)),shape=(n+1,ni))
        M=(lam*(A@Pint)+nu*(A@W)).tocsc(); lu=sla.splu(M)
        B=(A@Pint)[:,dmi]                                          # forcing = A2 psi_f
        if FLUXDATA:                                               # add psi_g(R) (flux) column: psi_g = 0..0,1 at node n -> A2 column n
            B=sp.hstack([B,A[:,[n]]]).tocsr()
            e=np.ones(n); D1=sp.diags([e,-e[1:]],[0,-1],shape=(n,n))/h   # forward diffs of nodes 1..n (psi_0=0)
            Kd=(h*D1.T@D1/h).tocsc()   # = D1^T D1 (h absorbed consistently with Ad = A2 interior (1/h^2 scale))
        # T = Cm Pint lu^{-1} B ;  T^H = B^H lu^{-H} Pint^H Cm^H
        Y=lu.solve((Pint.T@Cm.conj().T).toarray(),trans='H')     # ni x nS
        V=(B.conj().T@Y)                                           # nd x nS  (= T^H)
    else:
        # u_theta: lam u - nu e^{-2x}(u_xx - u) = f_theta, f_theta = psi_r = e^{-x} psi_x ; psi = int_1^r u dr' (gauge psi(1)=0)
        d=lam+nu*E[1:n]*(2/h**2+1); o=-nu*E[1:n]/h**2
        U=sp.diags([o[1:],d,o[:-1]],[-1,0,1],format='csc'); lu=sla.splu(U)
        Dr=sp.diags([-np.ones(ni-1),np.ones(ni-1)],[-1,1],shape=(ni,ni))/(2*h); Dr=sp.diags(np.exp(-x[1:n]))@Dr
        B=Dr.tocsr()[:,dmi]
        # psi_j = sum_{i<j} trapezoid of u*r*h ; Cum: full nodes x interior u
        wmid=np.exp(x[1:n])*h   # u_i r_i h (rectangle-ish, consistent to O(h))
        # Cum^H applied to g (n+1 x c): (Cum^H g)_i = wmid_i * sum_{j>i} g_j
        g=(Cm.conj().T).toarray()                                  # (n+1) x nS
        tail=np.cumsum(g[::-1],axis=0)[::-1]                       # sum_{j>=i}
        CH=wmid[:,None]*tail[2:n+1]                                # j>i  (i interior idx 1..n-1 -> tail from i+1)
        Y=lu.solve(CH,trans='H'); V=B.conj().T@Y
    if TAIL and m==0 and DATA=='win':
        pv=np.zeros(ni); pv[dmi.max()+1:]=1.0
        X=(A@Pint) if not free else Dr
        B=sp.hstack([sp.csr_matrix(B),sp.csr_matrix((X@pv)[:,None])]).tocsc()
        if not free: V=(B.conj().T@Y)
        else: V=B.conj().T@Y
        Q=sp.hstack([sp.eye(ni,format='csr')[:,dmi],sp.csr_matrix(pv[:,None])]).tocsc()
        Aj=(Ad-sp.csc_matrix(([1/h**2],([ni-1],[ni-1])),shape=(ni,ni))).tocsc()
        Kd=(Q.T@Aj@Q).tocsc()
    if DATA=='win' and not (TAIL and m==0):   # Neumann window (psi_f free at r_w): exact dual of ||z||_{L2(W)} for m>=1 (and m=0 via TAIL)
        jw=dmi.max()+1                          # node index of last W node (full-node numbering)
        md=np.zeros(ni); md[:jw]=m*m            # lumped mass on W nodes 1..jw
        e0=np.zeros(ni); e0[:jw-1]=1.0          # cells (j,j+1) with both nodes in 1..jw: interior idx j-1 for j=1..jw-1
        # stiffness: cells (0,1),(1,2),...,(jw-1,jw): node0=wall(0)
        cell=np.zeros(ni+1); cell[:jw]=1.0      # cell c between full nodes c,c+1 (c=0..jw-1)
        dg=(cell[:-1]+cell[1:])/h**2+md; off=-cell[1:-1]/h**2
        Aw=sp.diags([off,dg,off],[-1,0,1],shape=(ni,ni),format='csc')
        if not free:
            B=Aw[:,dmi]; V=B.conj().T@Y
        Kd=Aw[dmi][:,dmi].tocsc()
    KL=sla.splu(Kd); KV=KL.solve(V.real)+1j*KL.solve(V.imag)                                     # Kd^{-1} T^H
    G=(V.conj().T@KV)/1.0                                          # T Kd^{-1} T^H  (nS x nS); data norm h q^H Kd q
    Wf=sla.splu(Ad).solve(np.eye(ni)[:,rowsS])[rowsS]              # (Ad^{-1})_SS ; output norm h s^H Ad^{-1} s
    Ws=la.sqrtm((Wf+Wf.conj().T)/2)
    Hm=Ws@G@Ws; ev=np.linalg.eigvalsh((Hm+Hm.conj().T)/2)[-1]
    return np.sqrt(max(ev,0))   # h factors cancel (h/h)
for k in ks:
    out=[run(m,k) for m in ms]
    print(f"k={k:g} delta={np.sqrt(nu/(Om*k)):.2e} "+" ".join(f"m{m}:{v:.4e}" for m,v in zip(ms,out)),flush=True)

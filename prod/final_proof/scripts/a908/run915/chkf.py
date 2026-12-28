import numpy as np,glob,sys
b=np.maximum(.029-np.load('/tmp/w908/gmodes_f5.npz')['lam'][:35]*1.45,.0145)
for d in sys.argv[1:]:
    F=sorted(glob.glob('/tmp/w916/%s/c_*.npz'%d),key=lambda f:float(f.split('c_')[1][:-4]));o=[]
    for f in F:
        q=np.load(f);c=q['c'];nB=83;n=c.shape[1];D=-np.einsum('nii->ni',c)[:,n-nB:n-nB+35]*b*2;o.append((float(q['ra']),D.max(),int(D.max(1).argmax()),len(c),D.sum(0).max()))
        if float(q['ra'])>1.1e4: break
    o=np.array(o);print(d,'strips',len(o),' r: largest 2 beta_i N_ii of a cell (cell), sum over the cells of the strip');print('  '+' '.join('%.4g:%.1e(%d),%.1e'%(a,b_,c_,e) for a,b_,c_,_,e in o[::max(1,len(o)//30)]));w=o[o[:,1].argsort()[::-1][:6]];print('   worst:',' '.join('%.4g:%.1e(%d)'%(a,b_,c_) for a,b_,c_,_,_ in w),' total of the strips %.2e'%o[:,4].sum())

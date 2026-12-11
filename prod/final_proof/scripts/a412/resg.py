import os; os.environ['RESG']='1'
exec(open('kelchk.py').read().split("D=np.array(F.DIAG)")[0].replace("F.DIAG.clear();","F.DIAG.clear(); F.RESGL.clear();"))
R=np.array(F.RESGL); dt,vis,frc,uR=R.T; res=dt-(vis-frc)
rm=lambda a: np.sqrt((a**2).mean())
print('rms du/dt %.3e  visc %.3e  forc %.3e  resid %.3e  rel %.3f'%(rm(dt),rm(vis),rm(frc),rm(res),rm(res)/rm(dt)))
# same flux residual using the exact datum uT in place of the model edge value is not available (interior u is model); report correlation of resid with (uK-uT)
e=(uK-uT)[1:len(res)+1] if len(uK)>len(res) else (uK-uT)[:len(res)]
de=np.diff(np.r_[0,e])/F.M.H if False else None
np.save('/tmp/resg.npy',R); np.savez('/tmp/resg_e.npz',uK=uK,uT=uT)

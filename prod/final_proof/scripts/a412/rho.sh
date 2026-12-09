E="ORTHO=0 CELL=0.816 WEMG=6.57 WQ=0.153 BETA=0.1 S=0.132 SGK=0.229 WSMOOTH=0"
python -c "
import numpy as np; v=np.load('/tmp/v1raw.npy'); import sys
n=None
" 
for k in 3 4 5 6; do
  env $E IN=/tmp/rho_x.npy OUT=/tmp/rho_l.npy python psiap.py > /dev/null 2>&1
  env $E INLINE=1 IN=/tmp/rho_x.npy OUT=/tmp/rho_i.npy python psiap.py > /dev/null 2>&1
  python -c "import numpy as np; np.save('/tmp/rho_d.npy',np.load('/tmp/rho_i.npy')-np.load('/tmp/rho_l.npy'))"
  env $E IN=/tmp/rho_d.npy OUT=/tmp/rho_y.npy python ayap.py > /dev/null 2>&1
  python -c "
import numpy as np; x=np.load('/tmp/rho_x.npy'); y=np.load('/tmp/rho_y.npy'); r=np.linalg.norm(y)/np.linalg.norm(x)
print('iter $k ratio |A d x|/|x| (raw) %.4e  rayleigh %.4e'%(r,(x@y)/(x@x)),flush=True); np.save('/tmp/rho_x.npy',y/np.linalg.norm(y)*np.linalg.norm(x))" >> /tmp/rho.log
done

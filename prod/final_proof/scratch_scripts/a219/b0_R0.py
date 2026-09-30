# 219 (c): r8c C3 chain (lam0 0.95, R 6 FINAL config) at R0 in argv; module = agrp_r8c (orig) or r8c_trace (lever b)
import sys, importlib; sys.path.insert(0,'.'); sys.path.insert(0,'/root/cyl/prod/re65')
M=importlib.import_module(sys.argv[1]); from flint import arb
for R0 in [int(a) for a in sys.argv[2:]]:
    M.R0=arb(R0); M.qx=M.nu/(2*M.R0); M.e0=M.Acoef/M.R0.sqrt(); e0=M.e0
    o=M.config('0.95',6); g=o['g']
    Tq,Cq,Zq,CLq,lkq=o['TbW'],o['CTW'],o['ZbW'],o['CLW'],M.leakc*M.lT1*o['lfac']
    Gm_,Gg,a_g=M.gammas(g,Tq,Cq,Zq,CLq,lkq)
    s1g=(1/g+1/g**2).sqrt(); ch=(1+a_g)+s1g+1/g; d2=2*(M.nu/M.R0)*ch**2/g
    Gw,n0,n1,m2,b0=M.b0A(g,a_g+d2,Tq,Cq)
    CM=2*o['cf'] if 2*o['cf']>arb(2).sqrt()*o['cT5'] else arb(2).sqrt()*o['cT5']
    u=M.up
    print('%s R0 %d eps0 %.5f g %.5f C_T %.4f e0C %.4f Gamma %.4f Gamma_g %.4f a_g %.4f b0_A %.3f Z2_00 %.3f'%(sys.argv[1],R0,u(e0),u(g),u(Cq),u(e0*Cq),u(Gm_),u(Gg),u(a_g+d2),u(b0),u(b0*CM/M.R0.sqrt())),flush=True)

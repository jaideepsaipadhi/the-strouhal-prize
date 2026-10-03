from galerkin import *
for L,N1,N2 in [(60,40,80),(80,50,100)]:
    Y,T,Q,Qh,M=build(L,N1,N2)
    print('L',L,'sup T/Y',sl.eigh(T,Y,eigvals_only=True)[-1], 'ghat',sl.eigh(Qh,M,eigvals_only=True)[0])
    for th in [0.1,0.2,0.3,0.4,0.5,0.6]:
        print('  theta',th,'c(theta)=sup (T-thY)/Qh',round(sl.eigh(T-th*Y,Qh,eigvals_only=True)[-1],4))

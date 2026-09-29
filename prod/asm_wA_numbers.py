# asm_wA_: closed-form arithmetic only (<1 s). Z-margin vs ||A|| under the capped weight.
R=100.0
for h in (0.5,1.0):
    Wmax=((1+R)*(1+h))**1.5; t=(1+h)**1.5
    for A in (150.0, 150*t):
        for Z0 in (0.0,0.5):
            Fl1=(1-Z0)**2/(2*A*A)          # Z2=||A|| (Lip<=1, adopted Y)
            Fl4=(1-Z0)**2/(20*A*A)         # Z2=2(C_BS+1)||A||, C_BS=4 (NIGHT_LOG convention)
            print(f"h={h} ||A||={A:7.1f} Z0={Z0}: F_Y<{Fl1:.2e} (Lip1) {Fl4:.2e} (CBS4); unweighted {Fl1/Wmax:.2e} / {Fl4/Wmax:.2e}")
print("kappa^3 = ((1+2R)/(1+h))^1.5, h=1:", ((1+2*R)/2)**1.5)

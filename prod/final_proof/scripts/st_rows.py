# 42 §4 -- Lemma ST rows from orbit local sups (named inputs) + the x-bar-free kernel bounds of st_arb.py.
# Everything is an UPPER bound given (a) the st_arb.py JSON (rigorous kernel constants) and (b) the orbit inputs.
# Default mode is plain float (INDICATIVE arithmetic); --arb evaluates every formula in arb (the two cell-table
# sums zK, zKV are float sums of upward-rounded terms, padded by 1e-12 relative).  Use --arb for the ledger.
#
# Usage:  python3 st_rows.py inputs.json [--kern st_arb_out.json] [--arb]
# inputs.json (all local sups are over B(x, rho_loc) around the worst x of the region; "glob" = over D):
#  {"nu": 0.0307692, "Omega": 0.437, "Lambda": 50, "k": 1, "rho_loc": 1.0, "diam": 202.0,
#   "G_loc": 1.0, "C0_loc": 1.4, "Cosc_loc": 0.4, "C0_glob": 1.6, "Cosc_glob": 0.5,
#   "alpha": 0.5, "theta_H": 1.0, "C_BS": null, "h_alpha": null}
import sys, json, math

def load(path):
    return json.load(open(path))

def rows(inp, kern, A=None):
    num = (lambda x: A(repr(x))) if A else (lambda x: x)
    B = kern["bounds"]; D = kern["bounds"]["tail"]; T = kern["args"]["T"]; t0 = kern["args"]["t0"]
    nu, Om, Lam, k = (num(inp[x]) for x in ("nu", "Omega", "Lambda", "k"))
    rho, diam = num(inp["rho_loc"]), num(inp["diam"])
    G, C0l, Col, C0g, Cog = (num(inp[x]) for x in ("G_loc", "C0_loc", "Cosc_loc", "C0_glob", "Cosc_glob"))
    al, th = num(inp["alpha"]), num(inp["theta_H"])
    p = C0l/(nu*Lam)                       # Peclet at scale 1/Lambda (sup over the ball)
    s = Om*k/(nu*Lam*Lam)
    f0, f1 = num(B["F0"]), num(B["F1"])
    f2 = num(B["F2a"]) + p*num(B["F2b"])
    bV = num(B["F2b"])                     # ||F^-1[i eta phi/Q^2]||_1
    wl = 1 + num(1.5)*rho                  # weight w(z) = 1 + 1.5|z| on |z| <= rho_loc
    wd = 1 + num(1.5)*diam
    out = dict(p=p, s=s, f0=f0, f1=f1, f2=f2, bV=bV, w_loc=wl)
    # ---- sup-W row (d1/2 and e0-sup), localised (42 §3.1): PROVED formula
    F1w = f1 + num(1.5)*f2/Lam
    outer = (2*C0g + Cog)*(1/rho + num(1.5))*f2/(nu*Lam*Lam)
    q_mean = G*wl*f2/(nu*Lam*Lam)
    q_osc = Col*F1w/(nu*Lam)
    out.update(q_sup_mean=q_mean, q_sup_osc=q_osc, q_sup_outer=outer, q_sup=q_mean + q_osc + outer)
    # ---- b-row (sup W^2 |grad omega_k|, k != 0), 42 §3.2
    #   inner (|z| <= rho): w^2 <= wl^2
    b_in = wl*wl*(G*(f2 + f0)/(nu*Lam*Lam) + 2*G*C0l*bV/(nu*nu*Lam**3)
                  + Col*f1/(nu*Lam) + G*Col*bV/(nu*nu*Lam**3))
    #   outer (rho < |z| <= diam): w^2 <= wd * w,  int_{|z|>rho} |X| w <= (1/rho + 1.5) || |z| X ||  (|z| <= diam)
    Ls = Lam*diam                          # truncation radius in scaled units
    one = num(1)
    S0 = kern["s"]; nS, gS, xgS = S0["normS"], S0["gradS"], S0["xgradS"]
    pf, Lf = float(p), float(Ls)
    # || |z| K~ 1_{|z|<=Ls} || <= F0a + int min(pt, Ls) N0(t) dt      (|z| <= |z - pt e1| + min(pt, Ls) on |z| <= Ls)
    zK = B["F0a"] + sum(min(pf*c["tb"], Lf)*c["I0"] for c in kern["cells"]) + Lf*D["k24D4"]/T + pf*t0*t0*(1 + nS)/2
    # || |z| F^-1[i eta phi/Q^2] 1_{|z|<=Ls} || <= int t [ min(M1, Ls N1) + min(pt, Ls) N1 ] dt
    zKV = sum(min(c["I3"], Lf*c["I2b"]) + min(pf*c["tb"], Lf)*c["I2b"] for c in kern["cells"])
    zKV += 4*Lf*D["k24D5"]*T**-0.5                                                   # t > T
    zKV += t0*t0*(2 + xgS) + 2*Lf*(math.sqrt(math.pi)*t0**1.5/3 + gS*t0*t0/2)        # t < t0
    zK, zKV = num(zK*(1 + 1e-12)), num(zKV*(1 + 1e-12))     # float sums of <= 1e4 upward-rounded terms: pad
    b_out = wd*(1/rho + num(1.5))*((2*C0g + Cog)*f2/(nu*Lam*Lam)       # grad K part:   |z| grad K  = f2/(nu L^2)
                                   + G*zK/(nu*Lam**3)                   # K part:        |z| K       = zK/(nu L^3)
                                   + G*(2*C0g + Cog)*zKV/(nu*nu*Lam**4))  # d_V K part: |z| d_V K = zKV/(nu^2 L^4)
    out.update(b_row_inner=b_in, b_row_outer=b_out, q_b=b_in + b_out, zK=zK, zKV=zKV)
    # ---- Hoelder parts for k != 0 (interpolation; 42 §3.3): [W g]_alpha <= (2 sup W|g|)^{1-a} (1.71 sup W|g| + sup W^2|grad g|)^a
    qs, qb = out["q_sup"], out["q_b"]
    hol = (2*qs)**(1 - al)*(num(1.71)*qs + qb)**al
    out.update(q_hol_k=hol, q_sup_plus_hol=qs + th*hol)
    # ---- data rows T_Lambda: Y -> X (sup-W slot), 42 §3.4
    out["data_pointwise"] = (f0 + num(1.5)*zK/Lam)/(nu*Lam*Lam)
    out["data_flux"] = F1w/(nu*Lam)
    out["data_Omega_class_per_|k|"] = F1w/(nu*Lam)
    # ---- OPEN rows (need extra A-side / kernel constants): printed only if supplied
    if inp.get("h_alpha") is not None:
        out["e0_hol_k0"] = "needs Schauder-type constant; see 42 §3.3 (not formed)"
    if inp.get("C_BS") is not None:
        out["e_row"] = num(inp["C_BS"])*k*(qs + th*hol)   # e_k <= |k| C_BS |R omega_k|_{C^a_W}; weight mismatch, 42 §3.5
    return out

if __name__ == "__main__":
    inp = load(sys.argv[1])
    kpath = "st_arb_out.json"
    if "--kern" in sys.argv: kpath = sys.argv[sys.argv.index("--kern") + 1]
    kern = load(kpath)
    A = None
    if "--arb" in sys.argv:
        from flint import arb, ctx
        ctx.prec = 128
        A = lambda x: arb(x)
    o = rows(inp, kern, A)
    for key, v in o.items():
        if A is not None and hasattr(v, "upper"):
            print("%-26s <= %s" % (key, v.upper().str(6)))
        elif isinstance(v, float):
            print("%-26s %.5g" % (key, v))
        else:
            print("%-26s %s" % (key, v))

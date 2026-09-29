"""m603_cost.py -- memory/time model for certinv2 + Newton/pc at global M = 603 on the doc-80 layout (86_COST_M603).

All counts follow certinv2.model() term by term (read-only import), with three structural changes:
  (1) complex arithmetic option (a complex GEMM = 4 real GEMMs of the same shape = 1/2 the realified cost),
  (2) the element partition of the doc-80 layout with optional equal-Lambda element splitting (p_cap),
  (3) C^2 vertex interfaces: one node per interface block, s = 3 vertex dofs x (#m after Fix(S)).
Also: geometric nested-dissection fill model for the per-k pc LU (validated against SuperLU in m603_kernel.py).

  python3 m603_cost.py table            # everything, printed
  python3 m603_cost.py nd <nj_scale> <M> <bm>   # ND fill model at a small size (compare m603_kernel lu ... ND)
"""
import sys, os, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'gal'))

M = 603
NM = 2*M + 1                  # 1207 m per k
NMF = M + 1                   # 604 m per k after Fix(S) (complex-linear within k)
DOC80 = [  # (a, b, p) from 80 sec.3.4
    (1.0, 1.1447, 44), (1.1447, 1.3104, 44), (1.3104, 1.5, 44), (1.5, 1.8251, 64), (1.8251, 2.2206, 64),
    (2.2206, 2.7019, 64), (2.7019, 3.2875, 64), (3.2875, 4.0, 64), (4.0, 4.8593, 64), (4.8593, 5.9031, 64),
    (5.9031, 7.1712, 64), (7.1712, 8.7116, 64), (8.7116, 10.583, 64), (10.583, 12.856, 64), (12.856, 15.618, 64),
    (15.618, 18.973, 64), (18.973, 23.049, 64), (23.049, 28.0, 64), (28.0, 34.117, 64), (34.117, 41.571, 64),
    (41.571, 49.571, 57), (49.571, 57.571, 48), (57.571, 65.571, 42), (65.571, 73.571, 37), (73.571, 81.571, 33),
    (81.571, 89.571, 30), (89.571, 94.786, 19), (94.786, 100.0, 18)]
CP = {8: 1.3991, 12: 1.1475, 16: 1.0686, 24: 1.0114, 32: 0.9906, 48: 0.9759, 64: 0.9716}   # 61 P1 table


def cp(p):
    ks = sorted(CP); best = CP[ks[0]]
    for k in ks:
        if k <= p: best = CP[k]
    return best


def split_layout(pcap):
    """Equal-Lambda split: an element (h, p) with p > pcap becomes q = ceil(p/pcap) pieces of width h/q and degree
    p_q = the least p' with p'/(C_P(p') h/q) >= p/(C_P(p) h)  (61: Lambda >= p/(C_P h)).  Returns [(a,b,p)]."""
    out = []
    for a, b, p in DOC80:
        if pcap is None or p <= pcap:
            out.append((a, b, p)); continue
        q = math.ceil(p/pcap); need = p/cp(p)/q
        pq = next(x for x in range(6, 200) if x/cp(x) >= need*(1 - 1e-12))
        for i in range(q):
            out.append((a + (b - a)*i/q, a + (b - a)*(i + 1)/q, pq))
    return out


def layout_dims(lay, nmf=NMF, lift=True):
    """per k after Fix(S): complex dof counts. C^2: 3 vertex dofs per node (minus psi, psi_r at r=1), bubbles p-5."""
    nb = [p - 5 for (_, _, p) in lay]
    nodes = len(lay) + 1 + (1 if lift else 0)
    nvert = 3*nodes - 2
    nj = sum(nb) + nvert
    return dict(E=len(lay) + (1 if lift else 0), nodes=nodes, nj=nj, sum_p=sum(p for *_, p in lay),
                ne=[b*nmf for b in nb], s=3*nmf, n=nj*nmf)


def cert_model(lay, rho=0.34, cplx=True, near=1, rate=1e12, f32=False, nmf=NMF):
    """certinv2 flop/RAM (certinv2.model terms, v2 split residuals on). Units: complex dofs if cplx (x4 flops of the
    real count per complex multiply-add, 16 B/entry), else realified (x2 dofs, 8 B)."""
    d = layout_dims(lay, nmf)
    fac = 2 if not cplx else 1                       # realified doubles every dimension
    ne = [x*fac for x in d['ne']]; s = d['s']*fac; n = d['n']*fac
    E = len(ne); m = d['nodes']; b = s; g = 2*b; nG = m*b
    mul = 4 if cplx else 1                           # real flops per 'real-model' flop
    B = 16 if cplx else 8
    f_el = sum(2*(6.7*x**3 + 20*x**2*g + 6*x*g**2) for x in ne)
    f_if = 12*m*b**3 + 12*m**2*b**3 + 18*m**2*b**3
    f_z = 2*m*b*g*n
    f_rows = sum(2*x*g*nG + (2*near + 1)*2*x**2*g + 2*x*g*(2*near + 2)*b for x in ne)
    f_ref = rho*2*g*n*n + 2*g*g*n
    flop = mul*(f_el + f_if + f_z + f_rows + f_ref)
    nemax = max(ne)
    Bz = 12 if f32 and cplx else (8 if f32 else B)   # f32: Z, W~, Q~ in single (D, residuals stay double)
    ram_worker = (10*nemax**2*B - (4*nemax**2*(B - Bz) if f32 else 0) + 2*nemax*(2*near + 2)*b*B + 2*nemax*4096*B)/1e9
    ram_iface = (8*m*b**2 + 9*b*nG)*B/1e9
    disk = 16*g*n*B/8/1e9
    return dict(E=E, nodes=m, sum_p=d['sum_p'], nj=d['nj'], n=n, ne_max=nemax, b=b, nG=nG,
                flop=flop, h=flop/rate/3600, ram_elem=ram_worker, ram_iface=ram_iface, ram=ram_worker + ram_iface,
                disk=disk, share=dict(elem=mul*f_el/flop, iface=mul*f_if/flop, z=mul*f_z/flop, rows=mul*f_rows/flop,
                                      refine=mul*f_ref/flop))


def border_model(lay, nmf=NMF, rate=1e12):
    """72-pairing pi rows: rank 2 per m (86 sec.1.2) -> border width 2*nmf complex; Theorem B needs L'^{-1} U_B
    (2 nmf structured solves) and an enclosure of it.  Solve cost ~ 8 (sum ne^2 + n g) complex -> real x4."""
    d = layout_dims(lay, nmf); bw = 2*nmf
    per = 8*(sum(x*x for x in d['ne']) + d['n']*6*d['s'])
    return dict(width=bw, flop=4*bw*per*3, h=4*bw*per*3/rate/3600, ram=bw*d['n']*16*2/1e9)


# ---------------------------------------------------------------- ND fill model (pc LU per k)
def nd_fill(cells, nm, bm=1, leaf=256):
    """cells: list of radial cell sizes (alternating node, element-bubbles, node, ..., node). Geometric ND on the
    (m, cell) grid as in m603_kernel.nd_perm; each separator/leaf of size s with boundary B contributes
    s^2 + 2 s B entries to L+U (dense-frontal count).  Returns nnz(L+U)."""
    csum = np.concatenate([[0], np.cumsum(cells)])
    def csize(c0, c1): return csum[c1 + 1] - csum[c0]
    tot = 0.0
    stack = [(0, nm, 0, len(cells) - 1, 0.0)]
    while stack:
        m0, m1, c0, c1, Bnd = stack.pop()
        dm = m1 - m0; sz = dm*csize(c0, c1)
        if sz <= leaf or (dm <= 1 and c1 - c0 <= 2):
            tot += sz*sz + 2*sz*Bnd; continue
        nodes = [c for c in range(c0 + 1, c1) if c % 2 == 0]
        sr = sm = None
        if nodes:
            cm = min(nodes, key=lambda c: abs(c - (c0 + c1)/2)); sr = dm*cells[cm]
        if dm >= 3: sm = bm*csize(c0, c1)
        if sr is not None and (sm is None or sr <= sm):
            tot += sr*sr + 2*sr*Bnd
            stack.append((m0, m1, c0, cm - 1, Bnd + sr)); stack.append((m0, m1, cm + 1, c1, Bnd + sr))
        elif sm is not None:
            mm = (m0 + m1)//2
            tot += sm*sm + 2*sm*Bnd
            stack.append((m0, mm, c0, c1, Bnd + sm)); stack.append((mm + bm, m1, c0, c1, Bnd + sm))
        else:
            tot += sz*sz + 2*sz*Bnd
    return tot


def cells_of(lay, lift=True):
    c = [1]                                   # node 0: only psi_rr (psi = psi_r = 0 at r = 1)
    for (_, _, p) in lay:
        c += [p - 5, 3]
    if lift: c += [0, 3]
    return c


def table():
    out = {}
    print("=== layouts (per k, after Fix(S): %d m; complex dofs) ===" % NMF)
    lays = {'doc80': split_layout(None)}
    for pc_ in (48, 32, 24, 16, 12):
        lays['cap%d' % pc_] = split_layout(pc_)
    for k, lay in lays.items():
        d = layout_dims(lay)
        print("%-6s E=%3d  sum_p=%5d (+%4.1f%%)  nj=%5d  n_c=%.3e (realified %.3e)  ne_max=%6d  s=%d" % (
            k, d['E'], d['sum_p'], 100*(d['sum_p']/1504 - 1), d['nj'], d['n'], 2*d['n'], max(d['ne']), d['s']))
    print("\n=== certinv2 per harmonic (rho = refined-row fraction; hours at 1.0 TF, x7.7 at 0.13 TF) ===")
    for k, lay in lays.items():
        for cplx in (False, True):
            for f32 in ((False, True) if cplx else (False,)):
                rr = [cert_model(lay, rho, cplx=cplx, f32=f32) for rho in (0.0, 0.34, 1.0)]
                r = rr[1]
                print("%-6s %-4s%-4s flop %.2e/%.2e/%.2e  h@1TF %6.1f/%6.1f/%6.1f  RAM elem %6.1f + iface %5.1f = %6.1f GB  disk %5.0f GB  "
                      "share el %.2f if %.2f z %.2f rows %.2f ref %.2f" % (
                          k, 'cplx' if cplx else 'real', 'f32' if f32 else '', rr[0]['flop'], rr[1]['flop'], rr[2]['flop'],
                          rr[0]['h'], rr[1]['h'], rr[2]['h'], r['ram_elem'], r['ram_iface'], r['ram'], r['disk'],
                          *[r['share'][x] for x in ('elem', 'iface', 'z', 'rows', 'refine')]))
                out[(k, cplx, f32)] = rr
    print("\n=== border (pi rows, rank 2/m) ===")
    for k in ('doc80', 'cap24'):
        bm_ = border_model(lays[k]); print(k, {a: (round(v, 3) if isinstance(v, float) else v) for a, v in bm_.items()})
    print("\n=== pc: ND fill of the per-k time-mean block, bm = 1/2 (nnz L+U; complex64 8 B, complex128 16 B + 4 B idx) ===")
    for k in ('doc80', 'cap32', 'cap24'):
        cells = cells_of(lays[k])
        for nm, lab in ((NM, 'full m (current gal_pc)'), (NMF, 'Fix(S)')):
            for bm in (1, 2):
                f = nd_fill(cells, nm, bm)
                print("%-6s %-24s bm=%d  nnz(L+U) %.3e  = %.0f/row  -> %.1f GB/k (c128)  %.1f GB/k (c64);  x26 k: %.0f / %.0f GB" % (
                    k, lab, bm, f, f/(nm*sum(cells)), f*20/1e9, f*12/1e9, 26*f*20/1e9, 26*f*12/1e9))
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'table':
        table()
    elif sys.argv[1] == 'nd':
        from gal_basis import RadialBasis
        b = RadialBasis.from_layout('doc80', scale=float(sys.argv[2])); Mm = int(sys.argv[3]); bm = int(sys.argv[4])
        el = np.array([b.elem_of(j) for j in range(b.n)]); isv = np.zeros(b.n, bool)
        for (_, _), j in b.vertex_idx.items(): isv[j] = True
        isv[np.asarray(b.trace_idx)] = True
        nE = len(b.nodes) - 1
        cells = []
        vn = {}
        for (i, q), j in b.vertex_idx.items(): vn.setdefault(i, 0); vn[i] += 1
        vn[nE] = vn.get(nE, 0) + len(b.trace_idx)
        for e in range(nE):
            cells += [vn.get(e, 0), int(((~isv) & (el == e)).sum())]
        cells += [vn.get(nE, 0)]
        nm = 2*Mm + 1
        f = nd_fill(cells, nm, bm)
        print(json.dumps(dict(nj=b.n, M=Mm, bm=bm, cells_sum=sum(cells), nnz_model=f, per_row=f/(nm*b.n))))


# ---------------------------------------------------------------- Newton / pc / builder (86 sec.3-4)
def d_e(a, b, tol=1e-12, nu=2/65):
    """Oseen mean-wake angular bandwidth at the element's outer radius (m603_kernel band): sqrt(2 ln 1/tol)/sig."""
    return int(math.ceil(math.sqrt(2*math.log(1/tol))/math.sqrt(2*nu/b)))


def newton_model(lay, K=25, wS=16, bm_pc=1, restart=30, rate=1e12, tol=1e-12):
    d = layout_dims(lay); nj = d['nj']
    fixs = M + 2*sum(1 for k in range(1, K + 1) if (-1)*(-1)**k == 1) + 2*K*M       # gal_fourier.fixS_dim, parity -1
    nvec = fixs*nj
    nq = sum(2*p + 6 for *_, p in lay) + 16
    Nt, Nth = 3*K + 1, 3*M + 1                                                    # dealias_sizes(K,M,K,M,K,M)
    grid = Nt*Nth*nq
    fft = 5*grid*math.log2(Nt*Nth)
    eval_loc = 4*(2*K + 1)*NM*sum((p + 1)*(2*p + 6) for *_, p in lay)*2*2         # 4 derivs, complex x real, fwd + test proj
    eval_dense = 4*(2*K + 1)*NM*nj*nq*2*2
    Japp_loc = eval_loc*3 + 12*fft
    Japp_dense = eval_dense*3 + 12*fft
    # stored per-k block at the true mean-field band (what gal_jac.block would hold)
    blk = sum(NM*(2*min(d_e(a, b, tol), 2*M) + 1)*(p + 1)**2 for a, b, p in lay)
    # condensed pc per k (Fix(S)): element bubbles banded in m (bw (p-5)(bm+1)) + interface Schur truncated to |m-m'|<=wS
    el = sum((p - 5)*NMF*3*(p - 5)*(bm_pc + 1) for *_, p in lay)
    iface = d['nodes']*3*NMF*(3*3*(2*wS + 1))*2                                    # block-tridiag in node, band in m, LU ~x2
    return dict(nvec=nvec, vec_GB=nvec*8/1e9, gmres_GB=(restart + 3)*nvec*8/1e9, grid=grid,
                Japp_flop_local=Japp_loc, Japp_s_local=Japp_loc/rate*3, Japp_flop_dense=Japp_dense, Japp_s_dense=Japp_dense/rate,
                chunk_GB_per_radial_pt=Nt*Nth*16*12/1e9,
                block_true_band_GB=blk*16/1e9, pc_el_GB_c64=el*8/1e9, pc_if_GB_c64=iface*8/1e9,
                pc_total_26k_c64=26*(el + iface)*8/1e9)


if __name__ == '__main__' and sys.argv[1] == 'newton':
    for k in ('doc80', 'cap32', 'cap24'):
        lay = split_layout(None if k == 'doc80' else int(k[3:]))
        for wS in (8, 16, 32):
            r = newton_model(lay, wS=wS)
            print(k, 'wS', wS, json.dumps({a: (float('%.3g' % v) if isinstance(v, float) else v) for a, v in r.items()}))

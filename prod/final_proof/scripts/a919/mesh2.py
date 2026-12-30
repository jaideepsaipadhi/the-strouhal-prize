"""919, part 3: the test space.  Quintic splines in rho = ln r and in theta; the number of time harmonics decreases with r.
   strips.py computes the matrices of one radial interval after the other (form2.strip) and stores them."""
import numpy as np

XS = 120.22150469537108
RF = 719.8719526953669                                    # here the harmonics 3-5 of the functionals end: must be a knot (form2.strip checks it)
FINE = float(__import__('os').environ.get('FINE', '1'))   # all mesh widths are divided by this number


def segment(ra, rb, ha, hb):
    """points of [ln ra, ln rb] with widths that go from ha to hb"""
    a, b = np.log(ra), np.log(rb)
    n = int(np.ceil((b - a) * np.log(hb / ha) / (hb - ha) * FINE if hb != ha else (b - a) / ha * FINE))
    s = np.linspace(0, 1, n + 1)
    q = hb / ha
    x = s if q == 1 else (q ** s - 1) / (q - 1)
    return a + (b - a) * x


#        r_a    r_b    width of the intervals in ln r    harmonics <=
PARTS = [(1., 1.3, .033, .036, 21), (1.3, 1.5, .036, .04, 16), (1.5, 1.9, .04, .045, 14), (1.9, 2.3, .045, .05, 12), (2.3, 3., .05, .06, 11),
         (3., 5., .06, .055, 9), (5., 14., .055, .045, 8), (14., 48., .045, .025, 6), (48., XS, .025, .012, 5), (XS, 250., .012, .008, 5),
         (250., 400., .008, .0065, 4), (400., RF, .011, .0073, 3), (RF, 1050., .0073, .0055, 3), (1050., 1e4, .03, .1, 0), (1e4, 1e7, .1, .25, 0)]


def radial():
    """knots in rho, number of harmonics of each interval"""
    t, K = [0.], []
    for ra, rb, ha, hb, k in PARTS:
        s = segment(ra, rb, ha, hb)
        t += list(s[1:])
        K += [k] * (len(s) - 1)
    return np.array(t), np.array(K)


def refine(t):
    n = int(FINE)
    return np.unique(np.concatenate([t[:-1] + (t[1:] - t[:-1]) * j / n for j in range(n)] + [t[-1:]])) if n > 1 else t


pi = np.pi
T1 = np.r_[0, .02, .04, .063, .092, .13, .18, .245, .325, .42, .52, .625, np.arange(.73, 2.65, .11), 2.7, 2.79, 2.87, 2.94, 3., 3.05, 3.1, pi]
T2 = np.sort(np.r_[T1, .005, .01, .015, .03, .051, pi - .02, pi - .01, pi - .066])
T3 = np.sort(np.r_[T2, .0003, .0006, .001, .0016, .0024, .0035, .0075, pi - .0005, pi - .001, pi - .002, pi - .0035, pi - .006, pi - .015])
ANG = [refine(T1), refine(T2), refine(T3)]


def angular(rho):
    """number of the angular mesh of the interval that starts at rho"""
    return 0 if rho < np.log(XS) - 1e-9 else 1 if rho < np.log(1050.) - 1e-9 else 2


if __name__ == '__main__':
    t, K = radial()
    print(len(K), 'radial intervals; angular intervals', [len(a) - 1 for a in ANG])
    for ra, rb, ha, hb, k in PARTS:
        i = (t[:-1] >= np.log(ra) - 1e-9) & (t[:-1] < np.log(rb) - 1e-9)
        print('%9.6g .. %9.6g : %3d intervals, harmonics <= %d, angular mesh %d' % (ra, rb, i.sum(), k, angular(np.log(ra))))

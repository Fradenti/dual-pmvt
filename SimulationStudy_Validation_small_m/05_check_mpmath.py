# 25-digit evaluation of some of the reference probabilities (check (e) of 04_check_reference.R).
# Usage, from a terminal in this folder:   python3 -m pip install mpmath   and then   python3 05_check_mpmath.py
# (from R: system("python3 -m pip install mpmath"); system("python3 05_check_mpmath.py")). Reads Reference/check_cases.csv, writes Reference/check_mpmath.csv.
# m = 2 with any correlation r: T = int_0^inf p_w(w) Phi_2(w u1, w u2; r) dw, with Phi_2 as a one-dimensional integral;
# type A (equicorrelated, any m): T = int_0^inf p_w(w) int phi(z) prod_i Phi((u_i w - sqrt(rho) z) / sqrt(1 - rho)) dz dw.
# About 10 seconds per case for m = 2 and one minute for m = 4.
import csv, sys
try:
    import mpmath as mp
except ModuleNotFoundError:
    sys.exit("The Python module mpmath is not installed. Install it with   python3 -m pip install mpmath   (or, from R, reticulate::py_install(\"mpmath\")) and run this script again.")
mp.mp.dps = 25
def pw(w, nu):
    nu = mp.mpf(nu); return 2 * (nu / 2) ** (nu / 2) / mp.gamma(nu / 2) * w ** (nu - 1) * mp.e ** (-nu * w ** 2 / 2)
Phi = mp.ncdf
def t2(u1, u2, r, nu):
    r = mp.mpf(r); s = mp.sqrt(1 - r * r)
    inner = lambda w: mp.quad(lambda x: mp.npdf(x) * Phi((w * u2 - r * x) / s), [-mp.inf, min(w * u1, 0), w * u1])
    return mp.quad(lambda w: pw(w, nu) * inner(w), [0, 1, 2, mp.inf])
def tequi(u, rho, nu):
    rho = mp.mpf(rho); sr, s1 = mp.sqrt(rho), mp.sqrt(1 - rho)
    inner = lambda w: mp.quad(lambda z: mp.npdf(z) * mp.fprod([Phi((ui * w - sr * z) / s1) for ui in u]), [-mp.inf, -2, 0, 2, mp.inf])
    return mp.quad(lambda w: pw(w, nu) * inner(w), [0, 1, 2, mp.inf])
rows = list(csv.DictReader(open("Reference/check_cases.csv")))
out = []
for r in rows:
    m = int(r["m"]); nu = int(float(r["df"])); u = [mp.mpf(r[k]) for k in ["u1", "u2", "u3", "u4"][:m]]
    v = t2(u[0], u[1], r["par"], nu) if r["kind"] == "general2" else tequi(u, r["par"], nu)
    print(r["matrix"], r["thr_key"], nu, mp.nstr(v, 20), flush=True)
    out.append({"matrix": r["matrix"], "df": int(float(r["df"])), "thr_key": r["thr_key"], "p_mp": mp.nstr(v, 22)})
with open("Reference/check_mpmath.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["matrix", "df", "thr_key", "p_mp"]); w.writeheader(); w.writerows(out)

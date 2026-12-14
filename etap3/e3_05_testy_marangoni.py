"""
Etap 3b, skrypt 2: testy modelu z Marangonim (marangoni.py).

T1  Film czysty: model całkowy vs Watson (etap 2) – ile różni się sam kształt profilu.
T2  Słaby surfaktant (γ_eq = 71,5 mN/m): Marangoni prawie znika → 3b ≈ „bez Marangoniego",
    a prędkość ū z rozwiązania brzegowego = wzór dokładny dla czystego filmu.
T3  Da → ∞: R_j → R_eq (oba warunki na końcu).
T4  Zbieżność: tolerancja solve_bvp i liczba węzłów startowych.
T5  Bilans surfaktantu: J(R) − J(r_bl) = ∫ r(θ_eq − θ)/τ dr (całka liczona niezależnie).
"""
import warnings
import numpy as np
from scipy.integrate import quad

from watson import Ciecz, FilmWatsona, KRYTERIA
from marangoni import FilmMarangoni, L_REF

warnings.filterwarnings("ignore", category=RuntimeWarning)
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
Q, d0 = 1.0e-3 / 60, 2.0e-3


def do_Da(M, Da_cel, Da_start=100.0, n=12):
    """Kontynuacja od Da_start do Da_cel; zwraca (R, s)."""
    s, R = None, None
    for D in np.geomspace(Da_start, Da_cel, n):
        R, s = M.promien_skoku(D, R_start=R, zgadniecie=s)
    return R, s


# --- T1 ---
M = FilmMarangoni(Q, d0, woda, 0.038, 0.5)
Rw0 = FilmWatsona(Q, d0, woda).promien_skoku(KRYTERIA["K1: We(ū) = 1"])
Rweq = FilmWatsona(Q, d0, Ciecz("eq", 1000, 1.002e-6, 0.038)).promien_skoku(KRYTERIA["K1: We(ū) = 1"])
print(f"T1: R_0  całkowy {M.R0*1e3:.2f} mm, Watson {Rw0*1e3:.2f} mm ({M.R0/Rw0-1:+.1%})")
print(f"    R_eq całkowy {M.Req*1e3:.2f} mm, Watson {Rweq*1e3:.2f} mm ({M.Req/Rweq-1:+.1%})")
print(f"    stosunek R_0/R_eq: całkowy {M.R0/M.Req:.4f}, Watson {Rw0/Rweq:.4f}")

# --- T2 ---
print("\nT2: słaby surfaktant (γ_eq = 71,5 mN/m, θ_eq = 0,5)")
Ms = FilmMarangoni(Q, d0, woda, 0.0715, 0.5)
for Da in (10.0, 1.0):
    R, s = do_Da(Ms, Da)
    Rb = Ms.bez_marangoniego(Da)
    r = np.linspace(Ms.r_bl, R, 50)
    Y = s.sol(r / L_REF)
    us, ub, h = Ms.pola(r, Y[0] * Ms.q * Ms.U0, Y[1], Y[2] * L_REF * Ms.U0)
    print(f"    Da={Da:4g}: R z Marangonim {R*1e3:.4f} mm, bez {Rb*1e3:.4f} mm "
          f"(różnica {R/Rb-1:+.1e}); max|ū/ū_czysta − 1| = {np.max(abs(ub/Ms.ub_czysta(r)-1)):.1e}")

# --- T3 ---
print("\nT3: Da → ∞ (θ_eq = 0,5)")
for war in ("swobodny", "rownowaga"):
    M = FilmMarangoni(Q, d0, woda, 0.038, 0.5, warunek_konca=war)
    s, R = None, None
    for Da in (1e2, 1e3, 1e4):
        R, s = M.promien_skoku(Da, R_start=R, zgadniecie=s)
        print(f"    {war:9s} Da={Da:7.0e}: R_j/R_eq − 1 = {R/M.Req-1:+.2e}")

# --- T4 ---
print("\nT4: zbieżność (θ_eq = 0,5, Da = 3,16, warunek swobodny)")
M = FilmMarangoni(Q, d0, woda, 0.038, 0.5)
R, s = do_Da(M, 3.16)
for tol in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
    R2, s2 = M.promien_skoku(3.16, tol=tol, R_start=R, zgadniecie=s)
    print(f"    tol={tol:.0e}: R_j = {R2*1e3:.6f} mm  (węzłów {len(s2.x)})")
for n in (100, 400, 1600):
    M.tau = M.S3a.tau_film() / 3.16
    s3 = M.rozwiaz(3.16, R, zgadniecie=None, n_wezlow=n)
    print(f"    start od zera, {n:5d} węzłów: sukces={s3.success}, We(R)−1 = {M.We(s3, np.array([R]))[0]-1:+.1e}")

# --- T5 ---
print("\nT5: bilans surfaktantu (θ_eq = 0,5, Da = 3,16)")
th = lambda r: -np.expm1(-s.sol(r / L_REF)[1])
J = lambda r: s.sol(r / L_REF)[2] * L_REF * M.U0
calka, _ = quad(lambda r: r * (M.th_eq - th(r)) / M.tau, M.r_bl, R, limit=400, epsrel=1e-11)
print(f"    J(R) − J(r_bl) = {J(R)-J(M.r_bl):.6e},  ∫ r(θ_eq−θ)/τ dr = {calka:.6e}, "
      f"różnica wzgl. {abs(J(R)-J(M.r_bl)-calka)/abs(calka):.1e}")

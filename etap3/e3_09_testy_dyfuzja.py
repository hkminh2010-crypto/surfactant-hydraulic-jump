"""
Etap 3, skrypt 9: testy modelu dyfuzyjnego (dyfuzja.py), ZANIM spojrzymy na wyniki.

T1  Ward–Tordai (klasyka): powierzchnia nieruchoma (S = 0), izoterma liniowa (K c ≪ 1):
        Γ(t)/(H c_b) = 1 − exp(τ) erfc(√τ),   τ = D t/H²,  H = Γ∞ K
    (wynik dokładny dla dyfuzji do płaskiej powierzchni z półprzestrzeni).
T2  D → ∞: powierzchnia zawsze w równowadze → R_j → R_eq.
T3  D → 0 i θ_in = θ_eq: surfaktant nierozpuszczalny → R_j = wynik 3a przy Da = 0.
T4  D → 0 i θ_in = 0: czysta powierzchnia → R_j = R_0 (czysta woda).
T5  Zbieżność: liczba węzłów N i głębokość obszaru.
Parametry SDS: Γ∞ = 3,9 µmol/m², K = 0,644 m³/mol, n = 2 (dopasowanie e3_08), D = 5e-10 m²/s.
"""
import warnings
import numpy as np
from scipy.special import erfcx

from watson import Ciecz
from dyfuzja import FilmDyfuzja
from surfaktant import FilmZSurfaktantem

warnings.filterwarnings("ignore", category=RuntimeWarning)
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
Q, d0 = 1.0e-3 / 60, 2.0e-3
GI, K, N_J, D = 3.9e-6, 0.644, 2.0, 5e-10

# --- T1 ---
cb = 1e-4
M = FilmDyfuzja(Q, d0, woda, cb, GI, K, D, n=N_J, theta_in="eq", statyczna=True)
M.c0_start = 0.0                                   # czysta powierzchnia w t = 0
H = GI * K
t_kon = 10 * H**2 / D
s = M.rozwiaz(t_kon=t_kon)
ts = np.linspace(0, t_kon, 41)[1:]
num = M.Gamma(s.sol(ts)[1] * cb) / (H * cb)
tau = D * ts / H**2
dokl = 1 - erfcx(np.sqrt(tau))
print(f"T1 Ward–Tordai: max |Γ_num − Γ_dokł|/(H c_b) = {np.max(abs(num - dokl)):.1e} "
      f"(Γ/Γ_eq przy τ = 10: num {num[-1]:.4f}, dokł {dokl[-1]:.4f})")

# --- T2 ---
for Dd in (1e-7, 1e-6):
    M = FilmDyfuzja(Q, d0, woda, 1.0, GI, K, Dd, n=N_J, theta_in=0)
    R = M.promien_skoku()
    print(f"T2 D = {Dd:.0e}: R_j/R_eq − 1 = {R/M.R_eq-1:+.2e}")

# --- T3, T4 ---
for th_in in ("eq", 0):
    M = FilmDyfuzja(Q, d0, woda, 1.0, GI, K, 1e-16, n=N_J, theta_in=th_in)
    R = M.promien_skoku()
    if th_in == "eq":
        S3a = FilmZSurfaktantem(Q, d0, woda, M.g_eq, M.th_eq, theta_in=M.th_eq)
        Rref = S3a.promien_skoku(0)
        print(f"T3 nierozpuszczalny: dyfuzja {R*1e3:.4f} mm, 3a (Da = 0) {Rref*1e3:.4f} mm, "
              f"różnica {R/Rref-1:+.1e}")
    else:
        print(f"T4 czysta powierzchnia: dyfuzja {R*1e3:.4f} mm, R_0 = {M.R_0*1e3:.4f} mm, "
              f"różnica {R/M.R_0-1:+.1e}")

# --- T5 ---
print("T5 zbieżność (SDS 1 mM, θ_in = 0):")
for N, gl in ((40, 12), (80, 12), (160, 12), (80, 8), (80, 16)):
    M = FilmDyfuzja(Q, d0, woda, 1.0, GI, K, D, n=N_J, theta_in=0, N=N, glebokosc=gl)
    print(f"   N = {N:3d}, głębokość = {gl:2d}·√(Dτ): R_j = {M.promien_skoku()*1e3:.5f} mm")

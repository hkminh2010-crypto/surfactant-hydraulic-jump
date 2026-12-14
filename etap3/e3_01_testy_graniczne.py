"""
Etap 3a, skrypt 1: testy modelu surfaktantu ZANIM spojrzymy na wyniki.

T1  Przypadek graniczny 1 (plan): Da → ∞  ⇒  θ → θ_eq, γ → γ_eq, R_j → R_eq,
    a R_eq musi być równe wynikowi etapu 2 (watson.FilmWatsona z γ_eq).
T2  Przypadek graniczny 2 (plan): nierozpuszczalny (Da = 0)
    ⇒ r·U_s·θ = const  (wzór dokładny).
T3  Dowolne Da: kod ODE vs rozwiązanie dokładne (czynnik całkujący).
T4  Zbieżność: R_j przy różnych tolerancjach rtol.
T5  Czysta woda (θ_in = 0, Da = 0) ⇒ R_j = R z γ0 (etap 2).
"""
import numpy as np

from watson import FilmWatsona, Ciecz, KRYTERIA
from surfaktant import FilmZSurfaktantem

woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
Q, d0 = 1.0e-3 / 60, 2.0e-3
GAMMA_EQ = 0.038                     # SDBS wg Bhagata 2018 (tab. 1), jak w etapie 2

print("=" * 70)
for th_eq in (0.5, 0.9, 0.99):
    M = FilmZSurfaktantem(Q, d0, woda, GAMMA_EQ, th_eq, theta_in=0.0)
    print(f"\nθ_eq = {th_eq}:  a = {M.a*1e3:.2f} mm, r_bl = {M.F.r_bl*1e3:.2f} mm, "
          f"R_eq(K1) = {M.R_eq['K1']*1e3:.3f} mm, τ_film = {M.tau_film()*1e3:.2f} ms")

    # --- T1 ---
    R_et2 = FilmWatsona(Q, d0, Ciecz("SDBS-eq", 1000.0, 1.002e-6, GAMMA_EQ)) \
        .promien_skoku(KRYTERIA["K1: We(ū) = 1"])
    print(f"  T1: R_eq z etapu 2 = {R_et2*1e3:.4f} mm (różnica {abs(R_et2-M.R_eq['K1'])*1e3:.1e} mm)")
    for Da in (1e2, 1e3, 1e4):
        R = M.promien_skoku(Da)
        uw = "  ← θ ≥ 1 przed skokiem: model Langmuira poza zakresem" if M.theta_ponad_1 else ""
        print(f"      Da = {Da:7.0e}: R_j/R_eq − 1 = {R/M.R_eq['K1']-1:+.2e}  "
              f"(pierwiastków: {M.ostatnia_liczba_pierwiastkow}){uw}")

    # --- T2 ---
    M2 = FilmZSurfaktantem(Q, d0, woda, GAMMA_EQ, th_eq, theta_in=0.5 * th_eq)
    th = M2.rozwiaz_theta(np.inf)
    r = np.linspace(M2.a, 0.05, 400)
    dokl = M2.th_in * M2.a * M2.U_jet / (r * M2.U_s(r))
    print(f"  T2: max |θ_num − θ_dokł| (nierozp.) = {np.max(np.abs(th(r)-dokl)):.1e}")

    # --- T3 ---
    for Da in (0.1, 1.0, 10.0):
        tau = M2.tau_film() / Da
        th = M2.rozwiaz_theta(tau)
        rr = np.linspace(M2.a * 1.01, 0.04, 25)
        err = max(abs(float(th(x)) - M2.theta_dokladne(x, tau)) for x in rr)
        print(f"  T3: Da = {Da:5.1f}: max |θ_num − θ_dokł| = {err:.1e}")

# --- T4 zbieżność ---
print("\nT4: zbieżność R_j (θ_eq = 0.9, θ_in = 0, Da = 1)")
M = FilmZSurfaktantem(Q, d0, woda, GAMMA_EQ, 0.9)
for rtol in (1e-6, 1e-8, 1e-10, 1e-12):
    print(f"   rtol = {rtol:.0e}: R_j = {M.promien_skoku(1.0, rtol=rtol)*1e3:.6f} mm")

# --- T5 ---
M = FilmZSurfaktantem(Q, d0, woda, GAMMA_EQ, 0.9, theta_in=0.0)
R0 = FilmWatsona(Q, d0, woda).promien_skoku(KRYTERIA["K1: We(ū) = 1"])
print(f"\nT5: czysta woda, etap 2: {R0*1e3:.4f} mm;  model 3a, Da = 0, θ_in = 0: "
      f"{M.promien_skoku(0)*1e3:.4f} mm")

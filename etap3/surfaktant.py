"""
Moduł etapu 3a: surfaktant z kinetyką Langmuira na filmie Watsona,
BEZ naprężenia Marangoniego (gradient γ nie zmienia przepływu).

Model (wyprowadzenie: etap3/01_surfaktant_kinetyka.md):

  1) Przepływ: film Watsona z etapu 2 (watson.py), niezmieniony.
     Prędkość powierzchni U_s(r):
        a ≤ r < r_bl :  U_s = U_jet       (strefa nielepka, Bhagat 2018)
        r ≥ r_bl     :  U_s = U(r) Watsona
     a = d₀/2 – promień strumienia; tu zaczynamy śledzić powierzchnię.

  2) Bilans surfaktantu NA POWIERZCHNI (stan ustalony, osiowa symetria,
     bez dyfuzji powierzchniowej):
        (1/r) d(r U_s Γ)/dr = k_a c (1 − Γ/Γ∞) − k_d Γ
     Po podzieleniu przez Γ∞ (θ = Γ/Γ∞) – tak samo jak w e1_01:
        d(r U_s θ)/dr = r (θ_eq − θ) / τ_ads
     Lewa strona: zmiana strumienia surfaktantu niesionego przez powierzchnię;
     prawa: dopływ z objętości (adsorpcja − desorpcja).

  3) Równanie stanu Szyszkowskiego/Langmuira (jak w e1_01):
        γ(θ) = γ0 + nRTΓ∞ · ln(1 − θ),
     a nRTΓ∞ wyznaczamy tak, by γ(θ_eq) = γ_eq (to, co mierzy tensjometr).

  4) Liczba Damköhlera:  Da = τ_film / τ_ads,
     τ_film = czas przelotu powierzchni od r = a do R_eq,
     R_eq   = promień skoku przy γ = γ_eq wszędzie (wynik etapu 2).
     Definicja a priori (bez wyniku, który liczymy) → brak błędnego koła.

  5) Skok: kryterium lokalne z etapu 2, ale z γ(r) zamiast stałego γ:
        K1: ρ (C1 U)² h / γ(r) = 1      (główne)
        K2: C2 ρ U² h / γ(r) = 1        (wariant)
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

from watson import FilmWatsona, Ciecz, C1, C2

R_MAX = 0.3   # m, górna granica szukania skoku


class FilmZSurfaktantem:
    def __init__(self, Q, d0, ciecz_czysta: Ciecz, gamma_eq, theta_eq, theta_in=0.0):
        """ciecz_czysta.gamma = γ0 (czysta woda), gamma_eq – napięcie w równowadze,
        theta_eq – pokrycie w równowadze (parametr modelu, 0 < θ_eq < 1),
        theta_in – pokrycie powierzchni strumienia w r = a."""
        self.Q, self.d0 = Q, d0
        self.p = ciecz_czysta
        self.g0, self.g_eq = ciecz_czysta.gamma, gamma_eq
        self.th_eq, self.th_in = theta_eq, theta_in
        self.F = FilmWatsona(Q, d0, ciecz_czysta)   # przepływ NIE zależy od γ
        self.a = d0 / 2
        self.U_jet = Q / (np.pi * d0**2 / 4)
        self.nRTG = (self.g0 - gamma_eq) / (-np.log(1 - theta_eq))
        # promień skoku w równowadze (przypadek graniczny 1) – skala odniesienia
        self.R_eq = {k: self._R_stale_gamma(gamma_eq, k) for k in ("K1", "K2")}

    # ---------------- przepływ ----------------
    def U_s(self, r):
        r = np.asarray(r, float)
        return np.where(r < self.F.r_bl, self.U_jet, self.F.U(np.maximum(r, self.F.r_bl)))

    def czas_przelotu(self, r):
        """t(r) = ∫_a^r dr'/U_s (dokładnie, bo 1/U jest wielomianem w r)."""
        F, a = self.F, self.a
        r = np.asarray(r, float)
        t1 = (np.minimum(r, F.r_bl) - a) / self.U_jet
        rr = np.maximum(r, F.r_bl)
        t2 = ((rr**4 - F.r_bl**4) / 4 + F.l3 * (rr - F.r_bl)) / F.A
        return t1 + t2

    # ---------------- równanie stanu ----------------
    def gamma(self, theta):
        return self.g0 + self.nRTG * np.log(1 - theta)

    # ---------------- bilans surfaktantu ----------------
    def _rhs(self, r, y, tau):
        th = y[0]
        U = float(self.U_s(r))
        if r < self.F.r_bl:
            dM = self.U_jet                                   # d(rU)/dr, U = const
        else:
            F = self.F
            dM = F.A * (F.l3 - 2 * r**3) / (r**3 + F.l3) ** 2  # d(rU)/dr Watsona
        M = r * U
        return [(r * (self.th_eq - th) / tau - th * dM) / M]

    def rozwiaz_theta(self, tau, r_kon=R_MAX, rtol=1e-10, atol=1e-13):
        """Całkujemy w dwóch kawałkach (U_s' jest nieciągłe w r_bl).
        tau = np.inf → surfaktant nierozpuszczalny (brak wymiany)."""
        th0 = self.th_in
        kaw = []
        for (r0, r1) in [(self.a, self.F.r_bl), (self.F.r_bl, r_kon)]:
            if np.isinf(tau):
                f = lambda r, y: self._rhs_inf(r, y)
            else:
                f = lambda r, y: self._rhs(r, y, tau)
            s = solve_ivp(f, (r0, r1), [th0], method="Radau", rtol=rtol, atol=atol,
                          dense_output=True)
            if not s.success:
                raise RuntimeError(s.message)
            kaw.append(s)
            th0 = s.y[0, -1]
        r_bl = self.F.r_bl

        def theta(r):
            r = np.asarray(r, float)
            return np.where(r < r_bl, kaw[0].sol(np.minimum(r, r_bl))[0],
                            kaw[1].sol(np.maximum(r, r_bl))[0])
        return theta

    def _rhs_inf(self, r, y):
        th = y[0]
        if r < self.F.r_bl:
            dM = self.U_jet
        else:
            F = self.F
            dM = F.A * (F.l3 - 2 * r**3) / (r**3 + F.l3) ** 2
        return [-th * dM / (r * float(self.U_s(r)))]

    def theta_dokladne(self, r, tau):
        """Rozwiązanie dokładne (czynnik całkujący). φ = rU_sθ:
            φ(r) = e^{−t(r)/τ} [φ(a) + (θ_eq/τ) ∫_a^r r' e^{t(r')/τ} dr']
        Liczone jako ∫ r' e^{(t(r')−t(r))/τ} dr', żeby uniknąć przepełnienia."""
        t = self.czas_przelotu(r)
        cal, _ = quad(lambda x: x * np.exp((self.czas_przelotu(x) - t) / tau),
                      self.a, r, epsabs=0, epsrel=1e-12, limit=500,
                      points=[self.F.r_bl] if r > self.F.r_bl else None)
        phi = self.a * self.U_jet * self.th_in * np.exp(-t / tau) + self.th_eq / tau * cal
        return phi / (r * float(self.U_s(r)))

    # ---------------- skok ----------------
    def _We(self, r, gam, kryt):
        F = self.F
        if kryt == "K1":
            return self.p.rho * (C1 * F.U(r)) ** 2 * F.h(r) / gam
        return C2 * self.p.rho * F.U(r) ** 2 * F.h(r) / gam

    def _R_stale_gamma(self, gam, kryt):
        return brentq(lambda r: self._We(r, gam, kryt) - 1, self.F.r_bl, R_MAX, xtol=1e-9)

    def tau_film(self, kryt="K1"):
        return float(self.czas_przelotu(self.R_eq[kryt]))

    def promien_skoku(self, Da, kryt="K1", zwroc_theta=False, rtol=1e-10):
        """Da = τ_film/τ_ads. Da = 0 → nierozpuszczalny (τ_ads = ∞)."""
        tau = np.inf if Da == 0 else self.tau_film(kryt) / Da
        theta = self.rozwiaz_theta(tau, rtol=rtol, atol=rtol * 1e-3)
        f = lambda r: self._We(r, float(self.gamma(theta(r))), kryt) - 1
        # γ(r) może być niemonotoniczne → szukamy PIERWSZEJ zmiany znaku na siatce,
        # dopiero potem brentq; liczbę zmian znaku zapisujemy (test jednoznaczności)
        rs = np.linspace(self.F.r_bl, R_MAX, 3000)
        ths = theta(rs)
        # Dwie granice stosowalności (patrz raport, p. 5):
        #  (a) Langmuir nie ogranicza θ ≤ 1 przy ŚCISKANIU powierzchni,
        #  (b) Szyszkowski daje γ ≤ 0 dla θ bliskich 1 (γ = 0 przy θ = 1 − e^{−γ0/nRTΓ∞}).
        # Jeśli (a) lub (b) zachodzi PRZED skokiem → wynik niefizyczny: NaN.
        with np.errstate(invalid="ignore", divide="ignore"):
            gs = self.gamma(np.minimum(ths, 1.0))
        zle = np.where((ths >= 1.0) | ~(gs > 0))[0]
        n_ok = zle[0] if len(zle) else len(rs)
        fs = np.array([f(r) for r in rs[:n_ok]])
        zm = np.where(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]
        self.ostatnia_liczba_pierwiastkow = len(zm)
        self.theta_ponad_1 = bool(len(zle)) and not len(zm)
        R = brentq(f, rs[zm[0]], rs[zm[0] + 1], xtol=1e-10) if len(zm) else np.nan
        # najniższe napięcie na drodze do skoku (czy powierzchnia „prześciśnięta”?)
        self.gamma_min = float(np.min(gs[rs <= R])) if np.isfinite(R) else np.nan
        return (R, theta) if zwroc_theta else R

"""
Moduł etapu 3b: film z naprężeniem Marangoniego (metoda całkowa Kármána–Pohlhausena).

Wyprowadzenie: etap3/02_marangoni.md. Skrót:

Profil prędkości w filmie, η = z/h:  u = A η + B η²   (jedna rodzina od „swobodnej"
do „sztywnej" powierzchni). Dwa warunki wyznaczają A, B:
   ∫₀¹ u dη = ū             (średnia prędkość)
   u(1)      = u_s           (prędkość powierzchni – parametr profilu)
 ⇒ A = 6ū − 2u_s,  B = 3u_s − 6ū.
   u_s = 1,5 ū  → powierzchnia swobodna (∂u/∂z = 0 w z = h), parabola
   u_s = 0      → powierzchnia sztywna (jak druga ścianka)

Naprężenia:  τ_w = μ A/h (dno),   τ_s = μ (A + 2B)/h = μ(4u_s − 6ū)/h (powierzchnia).

Równania (stan ustalony, cienki film, bez grawitacji i ciśnienia – jak Watson):
  masa:          r h ū = q = Q/2π
  pęd:           d/dr [ r h ∫u²dz ] = r (τ_s − τ_w)/ρ
                 r h ∫u²dz = q·(1,2 ū − 0,2 u_s + (2/15) u_s²/ū) ≡ P
  MARANGONI:     τ_s = dγ/dr = γ'(θ) dθ/dr        ← nowe w 3b
  surfaktant:    dJ/dr = r (θ_eq − θ)/τ_ads,   J = r u_s θ   (jak w 3a)

Zmienne stanu: P, φ, J, gdzie φ = −ln(1 − θ) („ciśnienie powierzchniowe"
w jednostkach nRTΓ∞; γ = γ0 − nRTΓ∞·φ). Dzięki temu θ = 1 − e^{−φ} < 1 ZAWSZE,
także w trakcie iteracji solvera, a naprężenie Marangoniego to τ_s = −nRTΓ∞·φ'. Z nich: u_s = J/(rθ), ū z równania kwadratowego dla P.
Problem jest BRZEGOWY (patrz raport, p. 2): Marangoni działa jak dyfuzja,
więc potrzebny jest warunek także na końcu, przy skoku.
"""
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

from watson import Ciecz
from surfaktant import FilmZSurfaktantem

L_REF = 0.03   # m, skala długości do bezwymiarowania (tylko numeryka)


class FilmMarangoni:
    def __init__(self, Q, d0, ciecz: Ciecz, gamma_eq, theta_eq, theta_in=0.0,
                 warunek_konca="swobodny"):
        """warunek_konca: 'rownowaga' → θ(R) = θ_eq (wolna powierzchnia za skokiem
        zdążyła dojść do równowagi);  'swobodny' → τ_s(R) = 0 (brak naprężenia)."""
        self.Q, self.p, self.q = Q, ciecz, Q / (2 * np.pi)
        self.mu = ciecz.rho * ciecz.nu
        self.g0, self.g_eq, self.th_eq = ciecz.gamma, gamma_eq, theta_eq
        self.war = warunek_konca
        # strefa a..r_bl: bez zmian względem 3a (adwekcja z U_s = U_jet)
        self.S3a = FilmZSurfaktantem(Q, d0, ciecz, gamma_eq, theta_eq, theta_in)
        self.r_bl, self.U0 = self.S3a.F.r_bl, self.S3a.U_jet
        self.nRTG = self.S3a.nRTG
        # dopasowanie w r_bl jak u Bhagata: prędkość powierzchni = U_jet (dla czystej)
        self.ub0 = self.U0 / 1.5
        self.R0 = self.R_czysta(self.g0)          # czysta woda, ten sam model całkowy
        self.Req = self.R_czysta(gamma_eq)        # γ_eq wszędzie, ten sam model

    # ------------------------------------------------ równanie stanu
    def gamma(self, th):
        return self.g0 + self.nRTG * np.log(1 - th)

    def dgamma(self, th):
        return -self.nRTG / (1 - th)

    # ------------------------------------------------ czysty film (test)
    def ub_czysta(self, r):
        """Dokładnie: 1/ū = 1/ū0 + 2,5 ν (r³ − r_bl³)/(3 q²)."""
        return 1 / (1 / self.ub0 + 2.5 * self.p.nu * (r**3 - self.r_bl**3) / (3 * self.q**2))

    def R_czysta(self, gam):
        f = lambda r: self.p.rho * self.ub_czysta(r) ** 2 * self.q / (r * self.ub_czysta(r)) / gam - 1
        return brentq(f, self.r_bl, 0.3, xtol=1e-10)

    # ------------------------------------------------ zmienne pomocnicze
    def _ub(self, P, us):
        """ū z P/q = 1,2ū − 0,2u_s + (2/15)u_s²/ū (większy pierwiastek → ciągłość
        z przypadkiem czystym)."""
        b = 0.2 * us + P / self.q
        disc = np.maximum(b**2 - 4 * 1.2 * (2 / 15) * us**2, 0.0)
        return (b + np.sqrt(disc)) / 2.4

    @staticmethod
    def theta_z_phi(phi):
        return -np.expm1(-phi)

    def pola(self, r, P, phi, J):
        th = self.theta_z_phi(phi)
        us = J / (r * th)
        ub = self._ub(P, us)
        h = self.q / (r * ub)
        return us, ub, h

    # ------------------------------------------------ układ ODE (bezwymiarowo)
    def _rhs(self, x, Y, tau):
        r = x * L_REF
        P, phi, J = Y[0] * self.q * self.U0, Y[1], Y[2] * L_REF * self.U0
        us, ub, h = self.pola(r, P, phi, J)
        th = self.theta_z_phi(phi)
        dP = r * self.p.nu * (6 * us - 12 * ub) / h
        tau_s = self.mu * (4 * us - 6 * ub) / h        # = dγ/dr = −nRTΓ∞ φ'
        dphi = -tau_s / self.nRTG
        dJ = r * (self.th_eq - th) / tau
        return np.vstack([dP * L_REF / (self.q * self.U0), dphi * L_REF, dJ / self.U0])

    def _bc(self, Ya, Yb, th_bl):
        ra, rb = self.r_bl, self.R_end
        usa, uba, _ = self.pola(ra, Ya[0] * self.q * self.U0, Ya[1], Ya[2] * L_REF * self.U0)
        usb, ubb, _ = self.pola(rb, Yb[0] * self.q * self.U0, Yb[1], Yb[2] * L_REF * self.U0)
        phi_eq = -np.log1p(-self.th_eq)
        koniec = (Yb[1] - phi_eq) if self.war == "rownowaga" else (4 * usb - 6 * ubb) / self.U0
        return np.array([uba / self.ub0 - 1, Ya[1] + np.log1p(-th_bl), koniec])

    # ------------------------------------------------ rozwiązanie dla danego Da
    def rozwiaz(self, Da, R_end, zgadniecie=None, tol=1e-6, n_wezlow=400):
        self.tau = self.S3a.tau_film() / Da
        self.R_end = R_end
        th_bl = float(self.S3a.rozwiaz_theta(self.tau, r_kon=self.r_bl * 1.0001)(self.r_bl))
        self.th_bl = th_bl
        x = np.linspace(self.r_bl, R_end, n_wezlow) / L_REF
        if zgadniecie is None:
            # start: przepływ czysty + θ z modelu 3a (przycięte, tylko jako punkt startu)
            r = x * L_REF
            ub = self.ub_czysta(r)
            th3a = np.clip(self.S3a.rozwiaz_theta(self.tau)(r), 1e-9, 0.97)
            Y = np.vstack([1.2 * ub / self.U0, -np.log1p(-th3a),
                           r * th3a * 1.5 * ub / (L_REF * self.U0)])
        else:
            # poprzednie rozwiązanie „rozciągnięte" liniowo na nowy przedział
            # i próbkowane na RÓWNEJ siatce (zagęszczona stara siatka psuła start)
            xo0, xo1 = zgadniecie.x[0], zgadniecie.x[-1]
            xi = (x - x[0]) / (x[-1] - x[0])
            Y = zgadniecie.sol(xo0 + xi * (xo1 - xo0))
        s = solve_bvp(lambda xx, YY: self._rhs(xx, YY, self.tau),
                      lambda a, b: self._bc(a, b, th_bl), x, Y, tol=tol, max_nodes=200000)
        return s

    def We(self, s, r):
        Y = s.sol(r / L_REF)
        us, ub, h = self.pola(r, Y[0] * self.q * self.U0, Y[1], Y[2] * L_REF * self.U0)
        return self.p.rho * ub**2 * h / (self.g0 - self.nRTG * Y[1])

    def _G(self, Da, R_end, tol):
        """G(R_end) = We(R_end) − 1 dla rozwiązania na [r_bl, R_end].
        Kontynuacja: start z ostatniego udanego rozwiązania."""
        s = self.rozwiaz(Da, R_end, zgadniecie=self._ostatnie, tol=tol)
        if not s.success:
            raise RuntimeError("solve_bvp: " + s.message)
        self._ostatnie = s
        return float(self.We(s, np.array([R_end]))[0]) - 1, s

    def promien_skoku(self, Da, tol=1e-6, R_start=None, zgadniecie=None, krok=1.03):
        """Skok = koniec filmu R, w którym We(R) = 1 (K1 z lokalnym γ).
        Problem brzegowy jest rozwiązywany na [r_bl, R], więc R szukamy brentq-iem
        po długości obszaru; potem sprawdzamy, że wcześniej We nie spada do 1.
        (Wersja z iteracją punktu stałego nie zbiegała się dla Da ≈ 3: raport p. 3.)"""
        self._ostatnie = zgadniecie
        # start lekko obok poprzedniego R: gdy G(R_start) ≈ 0, szum numeryczny
        # (zależność od punktu startowego solvera) mógłby zmienić znak G
        R_a = 0.98 * R_start if R_start else self.Req
        try:
            G_a, s = self._G(Da, R_a, tol)
            # szukamy przedziału ze zmianą znaku, idąc w stronę, którą wskazuje G
            kier = krok if G_a > 0 else 1 / krok
            for _ in range(80):
                R_b = R_a * kier
                G_b, s = self._G(Da, R_b, tol)
                if np.sign(G_b) != np.sign(G_a):
                    break
                R_a, G_a = R_b, G_b
            else:
                self.status = "nie znaleziono przedziału dla R"
                return np.nan, s
            R = brentq(lambda RR: self._G(Da, RR, tol)[0], min(R_a, R_b), max(R_a, R_b),
                       xtol=1e-9)
            G, s = self._G(Da, R, tol)
        except (RuntimeError, ValueError) as e:
            self.status = str(e) if isinstance(e, RuntimeError) else "nie znaleziono przedziału dla R"
            return np.nan, self._ostatnie
        r = np.linspace(self.r_bl, R, 4000)
        gam = self.g0 - self.nRTG * s.sol(r / L_REF)[1]
        self.gamma_min = float(gam.min())
        if self.gamma_min <= 0:
            self.status = "γ ≤ 0: równanie stanu poza zakresem"
            return np.nan, s
        f = self.We(s, r[:-1]) - 1
        self.wczesniejszy_skok = bool(np.any(f < 0))   # We < 1 przed końcem? (niejednoznaczność)
        self.status = "ok" if not self.wczesniejszy_skok else "ok (uwaga: We<1 przed R)"
        return R, s

    # ------------------------------------------------ porównanie: ten sam film, BEZ Marangoniego
    def bez_marangoniego(self, Da, zwroc=False):
        """Model 3a, ale na filmie całkowym (parabola, u_s = 1,5 ū): uczciwe porównanie
        z 3b (ta sama geometria filmu, różnica TYLKO w naprężeniu Marangoniego)."""
        from scipy.integrate import solve_ivp
        tau = self.S3a.tau_film() / Da
        th_bl = float(self.S3a.rozwiaz_theta(tau, r_kon=self.r_bl * 1.0001)(self.r_bl))
        M = lambda r: r * 1.5 * self.ub_czysta(r)
        dM = lambda r: (M(r * (1 + 1e-6)) - M(r * (1 - 1e-6))) / (2e-6 * r)

        def rhs(r, y):
            return [(r * (self.th_eq - y[0]) / tau - y[0] * dM(r)) / M(r)]
        sol = solve_ivp(rhs, (self.r_bl, 0.08), [th_bl], method="Radau", rtol=1e-10,
                        atol=1e-13, dense_output=True)
        rs = np.linspace(self.r_bl, 0.08, 6000)
        th = sol.sol(rs)[0]
        with np.errstate(invalid="ignore", divide="ignore"):
            gam = np.where(th < 1, self.gamma(np.minimum(th, 1 - 1e-15)), np.nan)
        ub = self.ub_czysta(rs)
        We = self.p.rho * ub**2 * (self.q / (rs * ub)) / gam
        zle = np.where(~(gam > 0))[0]
        n_ok = zle[0] if len(zle) else len(rs)
        f = We[:n_ok] - 1
        zm = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]
        if not len(zm):
            return (np.nan, sol) if zwroc else np.nan
        i = zm[0]
        g = lambda r: self.p.rho * self.ub_czysta(r) * self.q / r / self.gamma(sol.sol(r)[0]) - 1
        R = brentq(g, rs[i], rs[i + 1], xtol=1e-11)
        return (R, sol) if zwroc else R

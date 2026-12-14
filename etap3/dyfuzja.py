"""
Moduł: dopływ surfaktantu przez DYFUZJĘ z wnętrza filmu (Ward–Tordai na ruchomej,
rozciąganej/ściskanej powierzchni). Wariant główny od 2026-12-11.

Wyprowadzenie i objaśnienie: etap3/04_dyfuzja.md. Skrót:

Śledzimy JEDEN kawałek powierzchni od uderzenia strumienia (r = a) do skoku.
Czas t liczymy wzdłuż jego drogi: dr/dt = U_s(r) (Watson jak w 3a; bez Marangoniego).

1) Powierzchnia (bilans na jednostkę pola, pole rośnie/maleje w tempie S):
       dΓ/dt + S·Γ = D ∂c/∂z |_{z=0},        S = (1/r) d(r U_s)/dr
   S > 0: powierzchnia się rozciąga (świeże pole), S < 0: jest ściskana.
2) Warstwa pod powierzchnią (z = głębokość, cienka w porównaniu z h):
       ∂c/∂t = D ∂²c/∂z² + S·z·∂c/∂z,      c(z → głęboko) = c_b
   Drugi człon: gdy powierzchnia się rozciąga, ciecz napływa z dołu do góry
   (z ciągłości ∂w/∂z = −S), i odwrotnie.
3) Szybka kinetyka (granica dyfuzyjna, jak u Rubio i in. 2026): powierzchnia jest
   w równowadze z cieczą TUŻ pod nią (stężenie c_s = c(z=0)):
       Γ = Γ∞ K c_s / (1 + K c_s)        (izoterma Langmuira)
   Nie potrzeba więc k_a (którego nie znamy).
4) γ = γ0 − n R T Γ∞ ln(1 + K c_s)  →  skok K1: ρ(C1 U)² h / γ = 1  (jak w etapie 2/3a).

Numeryka: metoda linii – siatka w z (zagęszczona przy powierzchni, objętości skończone),
solve_ivp (BDF) w czasie t; r jest dodatkową zmienną stanu.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import lil_matrix

from watson import FilmWatsona, Ciecz, C1

RT = 8.314 * 298.15


class FilmDyfuzja:
    def __init__(self, Q, d0, ciecz: Ciecz, c_b, Gamma_inf, K, D, n=1.0,
                 theta_in=0.0, N=80, glebokosc=12.0, statyczna=False):
        """c_b [mol/m³], Γ∞ [mol/m²], K [m³/mol], D [m²/s].
        theta_in: 0 → świeża powierzchnia strumienia; 'eq' → strumień w równowadze.
        glebokosc: głębokość obszaru w jednostkach sqrt(D·τ_film).
        statyczna=True → S = 0, r nie zmienia się (test Ward–Tordai)."""
        self.F = FilmWatsona(Q, d0, ciecz)
        self.p, self.Q = ciecz, Q
        self.c_b, self.Gi, self.K, self.D, self.n = c_b, Gamma_inf, K, D, n
        self.a = d0 / 2
        self.U_jet = Q / (np.pi * d0**2 / 4)
        self.statyczna = statyczna
        self.th_eq = K * c_b / (1 + K * c_b)
        self.g_eq = self.gamma_cs(c_b)
        # skale
        self.R_eq = self._R_stale(self.g_eq)
        self.R_0 = self._R_stale(ciecz.gamma)
        self.tau_film = self.czas_przelotu(self.R_eq)
        L = glebokosc * np.sqrt(D * self.tau_film)
        self.N = N
        self.z = L * (np.arange(N + 1) / N) ** 2          # z_0 = 0 (powierzchnia), z_N = dno
        self.h0 = self.z[1] / 2
        self.c0_start = 0.0 if theta_in == 0 or theta_in == 0.0 else c_b
        if theta_in not in (0, 0.0, "eq"):
            raise ValueError("theta_in: 0 albo 'eq'")

    # ---------------- przepływ (jak w 3a) ----------------
    def U_s(self, r):
        return self.U_jet if r < self.F.r_bl else self.F.U(r)

    def S(self, r):
        if self.statyczna:
            return 0.0
        if r < self.F.r_bl:
            return self.U_jet / r
        F = self.F
        return F.A * (F.l3 - 2 * r**3) / (r**3 + F.l3) ** 2 / r

    def czas_przelotu(self, r):
        F = self.F
        t1 = (min(r, F.r_bl) - self.a) / self.U_jet
        rr = max(r, F.r_bl)
        return t1 + ((rr**4 - F.r_bl**4) / 4 + F.l3 * (rr - F.r_bl)) / F.A

    # ---------------- termodynamika ----------------
    def Gamma(self, cs):
        return self.Gi * self.K * cs / (1 + self.K * cs)

    def dGamma(self, cs):
        return self.Gi * self.K / (1 + self.K * cs) ** 2

    def gamma_cs(self, cs):
        return self.p.gamma - self.n * RT * self.Gi * np.log1p(self.K * cs)

    def _R_stale(self, gam):
        F = self.F
        f = lambda r: self.p.rho * (C1 * F.U(r)) ** 2 * F.h(r) / gam - 1
        return brentq(f, F.r_bl, 0.3, xtol=1e-10)

    # ---------------- równania ----------------
    def _rhs(self, t, y):
        r, c = y[0], y[1:] * self.c_b               # c_0..c_{N-1}; c_N = c_b
        cc = np.append(c, self.c_b)
        z, D = self.z, self.D
        S = self.S(r)
        dc = np.empty(self.N)
        # węzeł 0: powierzchnia + pół komórki pod nią
        dc[0] = (D * (cc[1] - cc[0]) / z[1] - S * self.Gamma(cc[0])) / (self.dGamma(cc[0]) + self.h0)
        # węzły wewnętrzne
        j = np.arange(1, self.N)
        dyf = D * ((cc[j + 1] - cc[j]) / (z[j + 1] - z[j]) - (cc[j] - cc[j - 1]) / (z[j] - z[j - 1])) \
            / ((z[j + 1] - z[j - 1]) / 2)
        if S >= 0:      # napływ z dołu → różnica „pod prąd" z dołu
            grad = (cc[j + 1] - cc[j]) / (z[j + 1] - z[j])
        else:
            grad = (cc[j] - cc[j - 1]) / (z[j] - z[j - 1])
        dc[1:] = dyf + S * z[j] * grad
        dr = 0.0 if self.statyczna else self.U_s(r)
        return np.concatenate([[dr], dc / self.c_b])

    def _wzor_jakobianu(self):
        J = lil_matrix((self.N + 1, self.N + 1))
        for i in range(self.N + 1):
            J[i, 0] = 1
        for k in range(self.N):
            for m in (k - 1, k, k + 1):
                if 0 <= m < self.N:
                    J[k + 1, m + 1] = 1
        return J.tocsr()

    def rozwiaz(self, t_kon=None, r_kon=0.08, rtol=1e-8, atol=1e-10):
        y0 = np.concatenate([[self.a], np.ones(self.N)])
        y0[1] = self.c0_start / self.c_b
        ev = lambda t, y: y[0] - r_kon
        ev.terminal = True
        t_kon = t_kon or 50 * self.tau_film
        s = solve_ivp(self._rhs, (0, t_kon), y0, method="BDF", rtol=rtol, atol=atol,
                      jac_sparsity=self._wzor_jakobianu(), dense_output=True,
                      events=None if self.statyczna else ev)
        if not s.success:
            raise RuntimeError(s.message)
        self.sol = s
        return s

    # ---------------- skok ----------------
    def promien_skoku(self, **kw):
        s = self.rozwiaz(**kw)
        F = self.F
        t_bl = self.czas_przelotu(F.r_bl)
        ts = np.linspace(t_bl, s.t[-1], 6000)
        Y = s.sol(ts)
        r, cs = Y[0], Y[1] * self.c_b

        def We(rr, c0):
            return self.p.rho * (C1 * F.U(rr)) ** 2 * F.h(rr) / self.gamma_cs(c0)
        f = We(r, cs) - 1
        zm = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]
        if not len(zm):
            return np.nan
        i = zm[0]
        tj = brentq(lambda t: (lambda Y: We(Y[0], Y[1] * self.c_b) - 1)(s.sol(t)), ts[i], ts[i + 1],
                    xtol=1e-12)
        Yj = s.sol(tj)
        self.t_skok, self.cs_skok = tj, Yj[1] * self.c_b
        self.theta_skok = self.Gamma(self.cs_skok) / self.Gi
        # głębokość zubożenia przy skoku (gdzie c < 0,99 c_b) vs grubość filmu
        prof = Yj[1:] * self.c_b
        zub = self.z[:-1][prof < 0.99 * self.c_b]
        self.glebokosc_zubozenia = float(zub.max()) if len(zub) else 0.0
        self.h_skok = float(F.h(Yj[0]))
        self.L_dna = float(self.z[-1])
        return float(Yj[0])

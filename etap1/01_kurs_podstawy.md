# Etap 1, część 1: minimum matematyki i mechaniki płynów

Ten tekst nie zastępuje podręcznika. Zbiera tylko to, czego potrzebujesz, żeby zrozumieć artykuły z planu (Watson 1964, Bush i Aristoff 2003, Bhagat i in. 2018). Każdy rozdział kończy się zdaniem „co z tego wynika dla projektu”.

---

## A. Matematyka

### A1. Pochodna = tempo zmian

Pochodna df/dx mówi, jak szybko zmienia się f, gdy trochę zmienimy x. Przykłady z projektu:
- dh/dr: jak szybko zmienia się grubość warstwy wody h, gdy oddalamy się od środka strumienia o dr;
- dΓ/dt: ile surfaktantu przybywa na powierzchni w jednostce czasu.

**Pochodna cząstkowa** ∂u/∂z: gdy funkcja zależy od kilku zmiennych (prędkość u(r, z) zależy od odległości od środka r i od wysokości nad płytą z), liczymy zmianę tylko względem jednej z nich, a pozostałe trzymamy stałe. ∂u/∂z to „jak szybko rośnie prędkość, gdy idziemy w górę warstwy”.

### A2. Całka = sumowanie

∫₀ʰ u dz to „suma prędkości po całej grubości warstwy”. Pomnożona przez obwód okręgu 2πr daje **strumień objętości** Q, czyli ile m³ wody przepływa na sekundę przez walec o promieniu r:

  Q = 2π r ∫₀ʰ u(r, z) dz.

Podejście Kármána–Pohlhausena z planu (punkt 4.1) polega na tym, żeby nie rozwiązywać równań w każdym punkcie (r, z), tylko scałkować je po z. Zostają wtedy równania tylko w r.

### A3. Równania różniczkowe zwyczajne (ODE)

To równanie, w którym niewiadomą jest **funkcja**, a nie liczba, i występuje w nim jej pochodna. Przykład z naszego pierwszego programu:

  dθ/dt = θ_eq − θ,  θ(0) = 0.

Żeby rozwiązanie było jednoznaczne, potrzebny jest **warunek początkowy** θ(0). Rozwiązanie dokładne: θ(t) = θ_eq(1 − e^(−t)). Sprawdź: wstaw je do równania.

**Jak komputer rozwiązuje ODE?** Najprostsza metoda (Eulera): skoro znamy pochodną, robimy mały krok Δt:

  θ(t + Δt) ≈ θ(t) + Δt · (θ_eq − θ(t)).

`solve_ivp` z SciPy robi to samo, tylko sprytniej: używa metod wyższego rzędu (domyślnie Runge–Kutta 4/5) i sam dobiera długość kroku, żeby błąd był mniejszy niż zadane `rtol` / `atol`.

**Układ ODE:** kilka niewiadomych funkcji naraz, np. h(r), Γ(r) i prędkość powierzchni u_s(r). Model z etapów 2–3 to właśnie taki układ.

**Problem brzegowy** (`solve_bvp`): warunki znamy na dwóch końcach przedziału, a nie tylko na początku. Może się to pojawić przy skoku: coś wiemy przy strumieniu, coś daleko za skokiem.

### A4. Równania cząstkowe (PDE), tylko idea

Gdy niewiadoma zależy od kilku zmiennych (u(r, z)), równanie zawiera pochodne cząstkowe. Równania Naviera–Stokesa są takie. Nie będziemy ich rozwiązywać w pełni. Całkowanie po z (A2) zamienia je w ODE.

### A5. Analiza wymiarowa i bezwymiarowanie

Każde poprawne równanie fizyczne ma te same jednostki po obu stronach. Z tego wynika bardzo silne narzędzie: jeśli R_j zależy tylko od Q [m³/s], ρ [kg/m³], ν [m²/s] i γ [N/m = kg/s²], to jedyna kombinacja o wymiarze długości (przy ustalonej potędze γ^(−1/4)) to

  R_j ∝ (ρ Q³ / (ν γ))^(1/4).

**Sprawdź jednostki sam**: kg/m³ · m⁹/s³ / (m²/s · kg/s²) = m⁴, więc pierwiastek 4. stopnia daje metry. To jest dokładnie skalowanie Bhagata i in. (2018). Analiza wymiarowa nie daje stałej liczbowej z przodu (wg cytatu w Bhagat, Wilson, Linden 2021, arXiv:2010.04107, wynosi ona 0,2705; sprawdzimy w oryginale w etapie 2).

Bezwymiarowanie (dzielenie zmiennych przez typowe skale, np. s = t/τ_ads) zmniejsza liczbę parametrów. W naszym pierwszym programie dzięki temu wszystko zależało tylko od θ_eq.

**Co z tego wynika dla projektu:** cały model sprowadzimy do układu ODE w r, rozwiązywanego `solve_ivp`, a wyniki pokażemy w zmiennych bezwymiarowych (Re, We, Fr, Da, Ma).

---

## B. Mechanika płynów

### B1. Ciecz jako ośrodek ciągły

Nie śledzimy cząsteczek, tylko pola: gęstość ρ, prędkość **u**(r, z), ciśnienie p. Dla wody w 20 °C (wartości podręcznikowe, np. CRC Handbook of Chemistry and Physics): ρ ≈ 998 kg/m³, lepkość kinematyczna ν ≈ 1,0·10⁻⁶ m²/s, napięcie powierzchniowe γ ≈ 0,0728 N/m.

### B2. Zasada zachowania masy (równanie ciągłości)

Woda nie znika ani nie powstaje. W cienkiej warstwie rozpływającej się promieniowo cała objętość Q przechodzi przez każdy okrąg o promieniu r:

  2π r · h(r) · ū(r) = Q,  gdzie ū to prędkość średnia po grubości.

Wniosek: im dalej od środka, tym obwód 2πr większy, więc iloczyn h·ū musi maleć jak 1/r.

### B3. Lepkość i tarcie

Lepkość to „tarcie wewnętrzne”. Warstwa cieczy szybsza od sąsiedniej ciągnie ją z naprężeniem stycznym

  τ = μ ∂u/∂z  (μ = ρν, lepkość dynamiczna).

Przy płycie ciecz stoi (**warunek braku poślizgu**, u = 0 przy z = 0). Na swobodnej powierzchni czystej wody nic jej nie hamuje: τ = 0. **Z surfaktantem to się zmienia** (zob. B6).

### B4. Równania Naviera–Stokesa w słowach

To druga zasada dynamiki Newtona dla każdego kawałka cieczy:

  masa × przyspieszenie = siła od różnicy ciśnień + siła lepkości + grawitacja.

W cienkiej warstwie (h ≪ r) wiele wyrazów jest małych i odpada. Zostaje mniej więcej:

  u ∂u/∂r + w ∂u/∂z = −(1/ρ) ∂p/∂r + ν ∂²u/∂z².

Lewa strona to bezwładność (ciecz chce dalej płynąć), prawa to ciśnienie i tarcie.

### B5. Warstwa przyścienna

Tarcie przy płycie „rozchodzi się” w głąb cieczy. Po przebyciu drogi r strefa spowolniona ma grubość mniej więcej δ ~ √(ν r / U). Watson (1964) opisał, jak ta warstwa rośnie, aż obejmie całą grubość filmu. Dalej cały film jest lepki i ciecz szybko zwalnia. To zwalnianie w końcu prowadzi do skoku.

### B6. Napięcie powierzchniowe, ciśnienie Laplace'a, Marangoni

- **γ** to energia potrzebna do utworzenia 1 m² powierzchni (albo siła na 1 m krawędzi). Surfaktant (detergent) obniża γ.
- **Ciśnienie Laplace'a:** zakrzywiona powierzchnia ściska ciecz, Δp = γ · κ (κ to krzywizna). Przy skoku powierzchnia jest mocno zakrzywiona, więc ten wyraz może mieć znaczenie. Dokładnie o to spierają się Bhagat i in. z jednej strony, a Duchesne, Andersen i Bohr (2019) z drugiej.
- **Efekt Marangoniego:** jeśli γ zmienia się wzdłuż powierzchni, to powierzchnia jest ciągnięta w stronę większego γ. Warunek na powierzchni:

  μ ∂u/∂z |_(z=h) = dγ/dr.

  W naszym projekcie surfaktant gromadzi się przy skoku, więc tam γ jest niższe niż bliżej środka. Powierzchnia jest ciągnięta do środka, czyli **hamowana**. Przy dużym gradiencie powierzchnia może prawie stanąć (stać się „sztywna”). To zmienia profil prędkości, a więc i położenie skoku.

  Doświadczenie domowe: posyp wodę w misce pieprzem i dotknij środka palcem z płynem do naczyń.

### B7. Liczby bezwymiarowe

| Liczba | Wzór | Co porównuje |
|---|---|---|
| Reynolds | Re = U h / ν | bezwładność / lepkość |
| Froude | Fr = U / √(g h) | prędkość cieczy / prędkość fal grawitacyjnych |
| Weber | We = ρ U² h / γ | bezwładność / napięcie powierzchniowe |
| Damköhler (nasz) | Da = τ_film / τ_ads | czas przepływu / czas adsorpcji |
| Marangoni (nasz) | Ma, def. ustalimy w etapie 3 | siła gradientów γ / lepkość |

Uwaga: dokładne definicje We i Fr różnią się w różnych artykułach o stałe wynikające z profilu prędkości (np. Bhagat, Wilson, Linden 2021 mnożą przez całkę ∫f² dη). W etapie 2 musimy trzymać się jednej definicji, zawsze ze źródłem.

### B8. Skok hydrauliczny w jednym akapicie

Przy strumieniu film jest cienki i szybki: fale nie nadążają płynąć pod prąd (Fr > 1, reżim „nadkrytyczny”; analogia: samolot szybszy od dźwięku). Film zwalnia przez tarcie (B5) i rozpływanie się (B2). W pewnym promieniu R_j przechodzi gwałtownie w grubą, wolną warstwę: to jest skok. Spór dotyczy tego, **co decyduje o R_j**:
- klasycznie: grawitacja (warunek z Fr, Watson 1964);
- Bhagat i in. (2018): w zlewie głównie napięcie powierzchniowe, z warunkiem 1/We + 1/Fr² = 1;
- Duchesne, Andersen, Bohr (2019) i Duchesne, Limat (2022): wpływ γ jest mniejszy i zależy od reżimu.

**Co z tego wynika dla projektu:** jeśli γ wpływa na R_j, to **dynamiczne** γ (zależne od czasu adsorpcji) też może wpływać. To jest nasza hipoteza.

---

## C. Szacunek rzędów wielkości (to nie są dane, tylko przykład liczbowy)

Przyjmijmy strumień z kranu Q = 10 ml/s = 1·10⁻⁵ m³/s i wodę z B1. Wtedy wzór Bhagata (ze stałą 0,2705, do sprawdzenia w oryginale) daje

  R_j ≈ 0,2705 · (998 · 10⁻¹⁵ / (10⁻⁶ · 0,0728))^(1/4) ≈ 1,6 cm.

Jeśli prędkość filmu jest rzędu prędkości strumienia, czyli ok. 1 m/s, to czas przepływu do skoku wynosi τ_film ~ R_j / U ~ 0,02 s, czyli kilkadziesiąt milisekund. Wniosek: dla hipotezy ważne są surfaktanty, które adsorbują się w czasie **milisekund do sekund**. W tym przedziale znane surfaktanty mogą się różnić. To trzeba będzie potwierdzić danymi o dynamicznym napięciu powierzchniowym (pomiary tensjometrem pęcherzykowym) z literatury.

---

## D. Pytania sprawdzające

1. Dlaczego w cienkiej warstwie iloczyn h·ū maleje jak 1/r? Z jakiej zasady to wynika?
2. Sprawdź jednostki we wzorze R_j ∝ (ρQ³/(νγ))^(1/4). Co by się zmieniło, gdyby R_j zależało też od g?
3. Na czystej wodzie naprężenie na powierzchni wynosi zero. Co się dzieje, gdy na powierzchni jest gradient stężenia surfaktantu? W którą stronę ciągnie powierzchnię?
4. W programie e1_01 błąd numeryczny malał razem z rtol. Dlaczego taki test jest potrzebny, zanim uwierzymy wynikom modelu skoku?
5. Co oznacza Da ≪ 1 fizycznie? Dlaczego wtedy spodziewamy się R_j bliskiego wartości dla czystej wody?

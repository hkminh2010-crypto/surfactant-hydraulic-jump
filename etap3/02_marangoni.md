# Etap 3b: naprężenie Marangoniego

Data: 2026-12-11. Kod: `marangoni.py` (moduł), `e3_04_mapa_marangoni.py` (mapa), `e3_05_testy_marangoni.py` (testy), `e3_06_wykresy_marangoni.py` (wykresy). Wyniki: `wykresy/e3_04_wynik.txt`, `wykresy/e3_05_wynik.txt`, dane `dane/e3_04_mapa.npz`.

**Wszystkie liczby to wyniki modelu, nie pomiary.** Przypadek przykładowy jest ten sam co w 3a: woda, γ0 = 72 mN/m, γ_eq = 38 mN/m, Q = 1 L/min, d₀ = 2 mm, θ_in = 0. Da zdefiniowane identycznie jak w 3a (τ_film = 14,2 ms), żeby mapy były porównywalne.

---

## 1. Co nowego względem 3a

W 3a gradient γ nie działał na przepływ. Teraz na powierzchni obowiązuje **warunek Marangoniego**:

  μ ∂u/∂z |_{z=h} = dγ/dr.

Gdy γ maleje na zewnątrz (surfaktant gęstnieje przed skokiem), dγ/dr < 0. Powierzchnia jest wtedy ciągnięta do środka, czyli hamowana.

Żeby powierzchnia mogła zwolnić, profil prędkości musi mieć „pokrętło”. Używamy rodziny parabol (metoda całkowa Kármána–Pohlhausena), η = z/h:

  u = A η + B η²,  A = 6ū − 2u_s,  B = 3u_s − 6ū.

- u_s = 1,5ū: powierzchnia swobodna (to klasyczna parabola);
- u_s = 0: powierzchnia sztywna;
- naprężenie przy dnie τ_w = μ(6ū − 2u_s)/h, na powierzchni τ_s = μ(4u_s − 6ū)/h.

Bilans pędu filmu (cienki film, bez grawitacji i ciśnienia, jak u Watsona):

  d/dr [q·(1,2ū − 0,2u_s + (2/15)u_s²/ū)] = r(τ_s − τ_w)/ρ,  q = Q/2π.

Bilans surfaktantu jest ten sam co w 3a: d(r u_s θ)/dr = r(θ_eq − θ)/τ_ads. Do tego dochodzi warunek Marangoniego τ_s = dγ/dr.

**Ważny wybór techniczny:** zamiast θ liczę φ = −ln(1 − θ), czyli ciśnienie powierzchniowe w jednostkach nRTΓ∞. Wtedy γ = γ0 − nRTΓ∞·φ, a θ = 1 − e^(−φ) jest zawsze < 1, nawet w trakcie iteracji solvera.

## 2. Dlaczego to zagadnienie brzegowe (i co z tego wynika fizycznie)

Pierwsza próba, liczenie „krok po kroku od środka” (solve_ivp), jest skazana na porażkę. Z warunku Marangoniego wynika:

  u_s = 1,5ū − (h·E/(4μθ))·dθ/dr,  E = −θ·dγ/dθ (sprężystość Gibbsa).

Strumień surfaktantu r·u_s·θ zawiera więc człon −D_M·dθ/dr z „dyfuzyjnością Marangoniego” **D_M = h·E/(4μ)**. Oszacowanie dla naszego filmu daje ~10⁻⁴ m²/s, czyli ok. 10⁵ razy więcej niż zwykła dyfuzja cząsteczek.

Równanie dyfuzji nie da się całkować „w przód” jak zagadnienia początkowego, bo błędy rosną wykładniczo (długość wzrostu ~0,4 mm). Potrzebny jest **warunek także na końcu filmu, przy skoku**. Fizycznie: surfaktant zgromadzony przy skoku „naciska” wstecz na powierzchnię przed nim.

Nie znamy tego warunku, bo nie modelujemy samego skoku ani przepływu za nim. Liczę więc dwa skrajne warianty:
- **swobodny** (główny): w R nie ma naprężenia Marangoniego (u_s = 1,5ū);
- **równowaga**: θ(R) = θ_eq, czyli wolna powierzchnia za skokiem zdążyła dojść do równowagi.

Skok: koniec obszaru R spełnia K1 z lokalnym γ, ρū²h/γ(R) = 1. R szukam brentq po długości obszaru, a solve_bvp rozwiązuje film na [r_bl, R]. Pierwsza wersja (iteracja punktu stałego) nie zbiegała się przy Da ≈ 3. Mapa G(R) pokazała, że rozwiązanie istnieje, tylko iteracja oscylowała.

**Poza zakresem 3b:** strefa a…r_bl jest liczona jak w 3a (adwekcja przy U_jet). Równanie (9) Bhagata z członem dγ/dr nadal czeka. Wymaga ponownego wyprowadzenia bilansu energii Bhagata przy zmiennym γ, a tego nie chcę robić na skróty.

## 3. Testy (`e3_05`)

| Test | Wynik |
|---|---|
| T1. Film całkowy (parabola) vs Watson, czysta woda / γ_eq | R_0: 22,75 vs 24,39 mm (−6,7%); R_eq: 27,08 vs 29,15 mm (−7,1%). **Stosunek R_0/R_eq: 0,840 vs 0,837.** Sam kształt profilu przesuwa R o ~7%, ale prawie się skraca w stosunkach. Dlatego wyniki 3b podaję jako R_j/R_eq tego samego modelu. |
| T2. Słaby surfaktant (Δγ = 0,5 mN/m): Marangoni powinien prawie zniknąć | R z Marangonim vs bez: różnica 6·10⁻⁶ (Da = 10) i 8·10⁻⁴ (Da = 1); ū odbiega od wzoru dokładnego dla czystego filmu o ≤ 3·10⁻³ ✅ |
| T3. Da → ∞ daje R → R_eq | swobodny: +3·10⁻³, +3·10⁻⁴, +9·10⁻⁶ ✅; równowaga: \|R/R_eq − 1\| ≤ 7·10⁻⁴ ✅ (zbiega mniej porządnie, patrz p. 5c) |
| T4. Zbieżność (tol 10⁻⁴…10⁻⁸; start od 100/400/1600 węzłów) | R_j = 27,948917 mm we wszystkich przypadkach ✅ |
| T5. Bilans surfaktantu: J(R) − J(r_bl) vs niezależnie policzona całka | zgodność 7·10⁻¹¹ ✅ |
| T6. Histereza (θ_eq = 0,9): Da w dół vs Da w górę | to samo rozwiązanie poza wąskim oknem Da ≈ 1,2–1,3, gdzie wynik przeskakuje (p. 4) |

Przypadki graniczne (Da → 0 daje czystą wodę, Da → ∞ daje równowagę) działają, więc **M3 w wersji roboczej jest spełnione** (termin z planu: 30.11.2027).

## 4. Wyniki (`wykresy/e3_06_mapa_marangoni.png`, `e3_06_profile_marangoni.png`)

R_j/R_eq (model całkowy; R_0/R_eq = 0,840). Pełna tabela w `e3_04_wynik.txt`.

| θ_eq | wariant | Da = 100 | 10 | 3,16 | 1 | 0,316 | 0,01 |
|---|---|---|---|---|---|---|---|
| 0,5 | bez Marangoniego | 1,002 | 1,022 | 1,085 | 0,961 | 0,865 | 0,841 |
| 0,5 | Marangoni, swobodny | 1,003 | 1,029 | 1,032 | **0,900** | 0,852 | 0,841 |
| 0,5 | Marangoni, równowaga | 1,000 | 1,014 | 0,993 | **0,920** | 0,878 | – |
| 0,9 | bez Marangoniego | 1,005 | NaN | NaN | 0,905 | 0,853 | 0,841 |
| 0,9 | Marangoni, swobodny | 1,010 | 1,112 | 1,278* | 0,868 | 0,846 | 0,840 |
| 0,9 | Marangoni, równowaga | 1,005 | 1,049 | 1,007 | 0,909 | 0,874 | – |

\* przy γ_min ≈ 12 mN/m, czyli daleko poniżej γ_eq (patrz p. 5a).

1. **Marangoni działa jak dodatkowe tarcie.** Gdzie γ spada najszybciej, powierzchnia zwalnia: u_s spada do 0,80 wartości „swobodnej” (θ_eq = 0,5, Da ≈ 1). Film traci prędkość szybciej i skok wypada **bliżej** środka. Przy Da = 1 to −6% (swobodny) i −4% (równowaga) względem modelu bez Marangoniego, a ok. −8 do −10% względem R_eq. Ten wynik zgadza się co do znaku w obu wariantach warunku końcowego, więc uważam go za **najbardziej odporny wynik 3b**. Kierunek jest zgodny z obserwacją „usztywnionej powierzchni” u Stanleya i Du (2012), choć oni widzieli przesunięcie w innych warunkach; porównanie ilościowe jeszcze nie jest możliwe.
2. **Problem z 3a (θ > 1) znika:** Marangoni rozpycha zagęszczony surfaktant. Dla θ_eq = 0,9 θ_max wynosi ok. 0,98 i model ma rozwiązania tam, gdzie 3a zwracał NaN.
3. **Przestrzelenie (R > R_eq) przy Da ≈ 3–30** jest dla θ_eq = 0,5 mniejsze niż w 3a: 3–4% zamiast 8–11%. W wariancie „równowaga” to tylko ≤ 1,4%, czyli mniej niż rozrzut pomiarów Bhagata (~3%). **Na dziś nie twierdzimy, że przestrzelenie da się zmierzyć.**
4. Dla θ_eq = 0,9 (swobodny) przy Da ≈ 1,25 wynik **przeskakuje** z 0,89 do 1,29. Powyżej tego progu powierzchnia przed skokiem zapełnia się niemal do końca i γ spada do ~11 mN/m. To jest efekt równania stanu, a nie odkrycie (p. 5a).

## 5. Krytycznie: czego nadal nie wiemy

**(a) Równanie stanu poza równowagą.** Szyszkowski z jednym parametrem jest ustawiony tak, że γ(θ_eq) = 38 mN/m. Gdy powierzchnię ściskamy ponad θ_eq, model przewiduje γ = 10–30 mN/m, a dla θ_eq = 0,99 nawet γ → 0. Nie mamy danych, czy prawdziwy SDBS na to pozwala: zapadanie warstwy, micele, desorpcja. Na wykresie R_j nie rysuję punktów z γ_min < 10 mN/m. Ten próg to **nasza umowa**, nie wartość z literatury. **Zadanie literaturowe:** równanie stanu (np. Frumkin) i granica ściskania dla SDBS/SDS z prawdziwych pomiarów.

**(b) Warunek przy skoku.** Wynik w zakresie Da ≈ 1–30 zmienia się z wariantem: przy θ_eq = 0,9, Da = 3,16 mamy 1,278 vs 1,007. Rozstrzygnie to dopiero model obszaru za skokiem albo pomiar, np. obserwacja „pierścienia” zgromadzonego surfaktantu przy skoku.

**(c) Wariant „równowaga” jest numerycznie słabszy:** wymusza cienką warstwę przy końcu. Dla Da < 0,05–0,15 solver nie daje rady, w tabeli „–”.

**(d) Dalej bez zmian z 3a:** dopływ z objętości bez ograniczenia dyfuzją (Ward–Tordai), nieznane θ_in, prosta strefa uderzenia, parametry hipotetycznego surfaktantu.

## 6. Co to znaczy dla hipotezy projektu

- **Potwierdzone (w modelu):** R_j zależy od Da, a nie tylko od γ_eq. Przejście od „czystej wody” do „równowagi” zachodzi przy Da ~ 0,3–10.
- **Nowe i odporne (w modelu):** przy Da ~ 1 Marangoni przesuwa skok do środka o kilka procent ponad efekt samej kinetyki.
- **Niepewne:** wszystko, co zależy od γ poniżej γ_eq (przestrzelenie, przeskok przy θ_eq = 0,9).
- **Warunek konieczny dalszej pracy:** prawdziwe parametry k_a, k_d, Γ∞ i równanie stanu dla jednego surfaktantu. Bez tego nie wiemy, przy jakim Da pracował Bhagat i czy jego SDBS był w zakresie Da ≫ 1. Dla Da ≫ 1 etap 2 miałby rację, traktując go równowagowo.

## 7. Status etapu 3b (plan.md)

- [x] Profil z parametrem prędkości powierzchni (u_s od swobodnej do sztywnej) ✅
- [x] Warunek Marangoniego ✅ (zagadnienie brzegowe, dwa warianty warunku przy skoku)
- [x] Testy zbieżności ✅
- [x] M3 (wersja robocza): oba przypadki graniczne ✅
- [ ] Lepsze równanie stanu / granica ściskania: **zadanie literaturowe** (razem z parametrami kinetycznymi z 3a)
- [ ] B9 (r. 9 Bhagata) z dγ/dr: wymaga wyprowadzenia; przeniesione do etapu 4

## 8. Pytania kontrolne

1. Wyprowadź z warunku μ∂u/∂z = dγ/dr i wzoru u_s = 1,5ū + τ_s h/(4μ), że strumień surfaktantu ma człon „dyfuzyjny” z D_M = hE/(4μ). Dlaczego to zmienia rodzaj zadania z początkowego na brzegowe?
2. Dlaczego porównuję R_j/R_eq tego samego modelu, a nie R_j z modelu całkowego z R_j z Watsona? Odpowiedz, używając wyniku T1.
3. Narysuj kierunek siły Marangoniego na powierzchni przed skokiem, gdy γ maleje na zewnątrz. Dlaczego skok przesuwa się wtedy do środka?
4. Jury pyta: „Wasz model przewiduje, że R_j wzrasta o 28% przy Da = 3”. Wskaż dwa powody, dla których to zdanie jest nieuczciwe bez zastrzeżeń.
5. Jakiego jednego pomiaru albo jakiej jednej liczby z literatury potrzebujesz najbardziej, żeby z mapy R_j(Da) zrobić przewidywanie dla prawdziwego roztworu SDBS? Uzasadnij.

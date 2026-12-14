# Etap 1, część 2: profil prędkości Watsona i skąd biorą się różne stałe C

## 1. Po co nam profil prędkości?

W filmie prędkość zmienia się z wysokością: na płycie u = 0, na powierzchni jest największa. Żeby z równań w (r, z) zrobić równania tylko w r (metoda Kármána–Pohlhausena, plan 4.1), musimy założyć **kształt** tego profilu. Watson (1964) znalazł kształt dokładny dla daleko od strumienia. Nie musimy wierzyć mu na słowo: wyprowadzimy go sami i sprawdzimy liczby z literatury.

## 2. Wyprowadzenie (do obrony przed jury, krok po kroku)

**Założenia:** przepływ ustalony, osiowo symetryczny, film cienki (h ≪ r), bez grawitacji i bez gradientu ciśnienia w filmie.

**Równania** (Stanley i Du 2012, s. 8; Bhagat i in. 2018, r. 1–2):
- ciągłość: ∂(ru)/∂r + ∂(rw)/∂z = 0
- pęd (warstwa przyścienna): u ∂u/∂r + w ∂u/∂z = ν ∂²u/∂z²
- warunki: u = w = 0 na płycie (z = 0); ∂u/∂z = 0 na powierzchni (z = h), czyli brak naprężenia.

**Krok 1, zgadujemy postać rozwiązania (podobieństwo):** u = U(r)·f(η), η = z/h(r). Wtedy f(0) = 0, f′(1) = 0, a umowa f(1) = 1 oznacza, że U to prędkość powierzchni.

**Krok 2, masa:** Q = 2πr ∫₀ʰ u dz = 2π r h U C₁, gdzie C₁ = ∫₀¹ f dη. Stąd r·h·U = const.

**Krok 3, podstawiamy do równania pędu.** Prędkość pionową w wyznaczamy z ciągłości (całkując po z). Po rachunku (warto go powtórzyć na kartce, zajmuje ok. strony) wszystkie wyrazy z f′ znikają **dokładnie dzięki temu, że r·h·U = const**, i zostaje:

  U·U′·f² = ν·U·f″ / h²  ⟹  f″ = (h² U′ / ν) · f².

Lewa strona zależy tylko od η, a czynnik h²U′/ν tylko od r. Żeby to działało dla każdego r, ten czynnik musi być stałą. Nazywamy go −K:

  **f″ = −K f²**,  oraz  **h² dU/dr = −K ν**.

**Krok 4, całka pierwsza.** Mnożymy f″ = −K f² przez f′ i całkujemy: (f′)² = (2K/3)(1 − f³). Pozwala to policzyć wszystko dokładnie:
- c ≡ f′(0) = ∫₀¹ dF/√(1 − F³) = B(1/3, 1/2)/3 = **1,40218** (B to funkcja Beta),
- K = (3/2)c², czyli h² dU/dr = −(3/2)c² ν (zgodne z Mallikiem i in. 2026, r. 4.3, gdzie U to prędkość średnia, stąd u nich dodatkowe C₁),
- C₂ = ∫₀¹ f² dη = 2/(3c) = **0,4754**.

**Krok 5, U(r) i h(r).** Z h²U′ = −(3/2)c²ν oraz rhU = Q/(2πC₁):

  U(r) = Q² / (2π² C₁² c² ν (r³ + l³)),  h(r) = π C₁ c² ν (r³ + l³) / (Q r).

To dokładnie wzory Watsona w zapisie Stanleya i Du (2012, r. 2). Program `e1_03` sprawdza zgodność współczynników: 0,06812 = 0,06812 oraz 3,7988 = 3,7988. Stała l wynika z dopasowania do obszaru blisko strumienia (zob. punkt 4).

## 3. Wyniki programu e1_02 (profil)

| Wielkość | Nasz wynik | Literatura | Zgodność |
|---|---|---|---|
| f′(0) | 1,40218 (num. = dokł. do 10⁻¹⁴) | 1,402 (Bhagat i in. 2021; Mallik i in. 2026) | ✅ |
| C₁ = ∫f | 0,6150 (dokładnie: 0,6150) | 0,615 (Mallik); **0,6137** (Bhagat i in. 2021) | ✅ / różnica 0,2% u Bhagata |
| C₂ = ∫f² | 0,4754 | 0,4755 (Bhagat i in. 2021) | ✅ |

Ciekawostka z pracy: pierwsza próba (zwykła metoda strzałów celująca w f(1) = 1) **nie zadziałała**, bo f(1) ≤ 1 dla każdego strzału. Funkcja błędu tylko dotyka zera, a nie zmienia znaku. Rozwiązanie: potraktować K jako nieznany parametr i użyć `solve_bvp` z trzema warunkami. To dobry przykład na pytanie jury „jakie problemy napotkałeś?”.

## 4. Wyniki programu e1_03 (film i stała C)

Warunki jak u Bhagata i in. (2018): woda, dysza 2 mm, Q = 1 L/min. Stałą l wyznaczono z ich warunku: w r_bl = 0,1833 d₀ Re^(1/3) = 8,05 mm prędkość powierzchni równa się prędkości strumienia (5,31 m/s). Wychodzi l = 14,5 mm. Grubość filmu wynosi ok. 0,1 mm przy r ≈ 10 mm, zgodnie z rzędem „~100 μm” u Stanleya i Du (s. 9).

**Skąd różne stałe C?** Kryterium „We = 1” zależy od tego, jaką prędkość wstawimy do We:

| Definicja We | C (r ≫ l) | Literatura |
|---|---|---|
| (a) prędkość średnia ū = C₁U | **0,2858** | Mallik i in. 2026: 0,286 ✅ |
| (b) strumień pędu, C₂ρU²h/γ | 0,3026 | — |
| (c) wzory (3.2)–(3.5) Bhagata i in. 2021 | **0,2769** (z ich stałymi 0,2773) | w pracy podano **0,2705** ❗ |

Wariantu (c) z wartością 0,277 nie umiem doprowadzić do podanego 0,2705. Mallik i in. przypisują Bhagatowi i in. (2018) właśnie 0,277. Możliwe, że 0,2705 to wartość z innej wersji obliczeń. **To nie jest zarzut, tylko pytanie**, które warto zadać autorom w e-mailu.

**Skok przy skończonym l** (Q = 1 L/min, woda), w porównaniu z symulacją Mallika i in. (2026), która daje 25,3 mm:
- wariant (a): 24,4 mm (−3,6%);
- wariant (b): 26,0 mm (+2,8%).

Oba mieszczą się w 4% od symulacji. To nie jest jeszcze M2, bo porównujemy z symulacją, a nie z pomiarem, i pomijamy grawitację. Ale to dobry znak przed etapem 2.

## 5. Zadanie dla ciebie (programy z planu)

Plan przewiduje 5 prostych ODE. Dwa napisz **sam**. Ja mogę tylko przejrzeć kod.
1. **Rzut z oporem powietrza:** m·dv/dt = m·g − k·|v|·v (2D). Sprawdź: przy k = 0 zasięg musi się zgadzać ze wzorem szkolnym v₀² sin(2α)/g.
2. **Oscylator tłumiony:** x″ + 2βx′ + ω²x = 0. Porównaj z rozwiązaniem dokładnym jak w e1_01.

Kluczowe w obu jest **sprawdzenie na przypadku, który znasz dokładnie**. To ta sama zasada, której używamy przez cały projekt.

## 6. Pytania sprawdzające

1. Dlaczego w kroku 3 musieliśmy uznać h²U′/ν za stałą? Co by się stało, gdyby nią nie była?
2. Profil Watsona ma f′(0) = 1,40, a paraboliczny 2. Co to oznacza fizycznie dla tarcia o płytę?
3. Dlaczego wybór definicji liczby Webera zmienia przewidywany promień skoku? Która definicja jest „prawdziwa”?
4. Co w tym wyprowadzeniu zmieni się, gdy na powierzchni pojawi się naprężenie Marangoniego (warunek ∂u/∂z = 0 przestanie obowiązywać)?

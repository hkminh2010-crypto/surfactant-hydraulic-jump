# DZIENNIK PROJEKTU

Projekt: kołowy skok hydrauliczny z kinetyką adsorpcji surfaktantu (zob. plan.md)

---

## 2026-12-11: start, przegląd planu, etap 1 (część 1)

**Co zrobiono**
- Przeczytano plan.md. Sprawdzono w sieci dane bibliograficzne z punktu 9 (szczegóły w `poprawki_planu.md`).
- Utworzono strukturę katalogów: `etap1/`, `etap1/wykresy/`.
- Napisano `etap1/01_kurs_podstawy.md`: matematyka (pochodne, całki, ODE, analiza wymiarowa) i mechanika płynów (ciągłość, lepkość, warstwa przyścienna, napięcie powierzchniowe, Marangoni, liczby Re/Fr/We).
- Napisano i uruchomiono `etap1/e1_01_adsorpcja_langmuira.py`: kinetyka Langmuira w zmiennych bezwymiarowych, porównanie `solve_ivp` z rozwiązaniem dokładnym.

**Wyniki**
- Maksymalny błąd `solve_ivp` względem wzoru dokładnego (rtol = 1e-8): 0,6–1,7·10⁻⁹. Błąd maleje proporcjonalnie do rtol (wykres `e1_01_adsorpcja.png`).
- Model zabawkowy (bez przepływu): ułamek równowagowego spadku γ przy skoku rośnie od ~0 (Da ≪ 1) do 1 (Da ≫ 1), przejście przy Da ~ 1 (`e1_01_damkohler_intuicja.png`). To tylko intuicja, nie wynik.
- Szacunek: τ_film ~ 0,02 s przy Q = 10 ml/s. Ważne są więc surfaktanty o czasach adsorpcji od ms do s (do potwierdzenia danymi).

**Decyzje**
- Pracujemy w zmiennych bezwymiarowych, dopóki nie zbierzemy parametrów kinetycznych ze źródłami.
- Każda liczba z literatury ma źródło. Wartości niezweryfikowane w oryginale oznaczamy „do sprawdzenia”.

**Problemy**
- Z tego środowiska nie da się otworzyć arxiv.org, thales.mit.edu ani xiyudu.github.io. Wzory z artykułów sprawdzono tylko pośrednio, przez wyniki wyszukiwania. Potrzebne PDF-y wgra uczeń albo trzeba odblokować te domeny.
- Harmonogram w planie zakłada aplikację na MIT jesienią 2028. Dla ucznia 3. klasy 4-letniego liceum (rok szkolny 2026/27) aplikacja wypada jesienią 2027. Do decyzji.
- Stanley i Du (2012) oraz Mallik i in. (2026) już zajmują się surfaktantem przy skoku. Trzeba przeczytać pełne teksty, zanim uznamy pomysł za nowy.

**Następny krok**
- Odpowiedzi ucznia na pytania sprawdzające. Potem etap 1, część 2: profil prędkości Watsona i drugi program (rzut z oporem / oscylator, zgodnie z planem).

---

## 2026-12-11 (2): poprawki ucznia, odpowiedzi na pytania sprawdzające

**Co zrobiono**
- Uczeń zgłosił: (1) Bush i Aristoff 2003, s. 237: zaniechali eksperymentów z surfaktantem z powodu Marangoniego; (2) Stanley i Du 2012 używają równowagowego Szyszkowskiego bez kinetyki; (3) wgranie PDF-ów 4, 6, 7, 9, 10, 11.
- **PDF-y nie dotarły do sesji** (w katalogu uploadów jest tylko plan.md). Nic nie zostało sprawdzone w oryginale.
- (1): zdanie zostawione w plan.md z przypisem „niepotwierdzone”. Wyszukiwanie go nie potwierdziło ani nie wykluczyło.
- (2): częściowo potwierdzone fragmentem tekstu (Szyszkowski, stężenie w objętości). Brak kinetyki wymaga pełnego tekstu.
- plan.md: uzupełniono pozycje 4 i 5 bibliografii.
- Rok matury nie został podany („[ROK]”). Przygotowano szkic `harmonogram_wariant_2027.md`. plan.md bez zmian w punkcie 5 do czasu potwierdzenia.

**Ocena odpowiedzi na pytania 1–5:** merytorycznie poprawne (szczegóły w rozmowie). Uwagi: w pyt. 2 liczba Bonda zawiera szukane R_j, lepiej użyć grupy z danych wejściowych; w pyt. 5 brakuje wniosku, że γ ≈ γ_0. Odpowiedzi mają formę i linki (utm_source=chatgpt.com) wskazujące na skopiowanie z innego czatu. Zaproponowano, żeby kolejne odpowiedzi uczeń pisał sam, krótko.

**Następny krok:** ponowne wgranie PDF-ów, potwierdzenie roku matury, krótkie własne odpowiedzi na 2 dodatkowe pytania, potem etap 1, część 2.

---

## 2026-12-11 (3): rok matury

- Uczeń podał: matura w maju 2029. Aplikacja na MIT jesienią 2028, więc **harmonogram z plan.md zostaje bez zmian**. Szkic `harmonogram_wariant_2027.md` oznaczony jako nieaktualny.
- W nagłówku plan.md dopisano rok matury. W `poprawki_planu.md` punkt A1 zamknięty.
- Do sprawdzenia nadal: regulaminy E(x)plory/ISEF/EUCYS (terminy 2028 i 2029, limity wieku).

---

## 2026-12-11 (3): harmonogram na maturę 2028

**Decyzja:** uczeń potwierdził maturę w 2028, więc aplikacja na MIT wypada jesienią 2027.

**Co zrobiono:** punkt 5 w plan.md zastąpiono wariantem z `harmonogram_wariant_2027.md`. Najważniejsze terminy: M1 do 28.02.2027, M2 do 31.05.2027, 3a (surfaktant bez Marangoniego) do 1.09.2027, M3 do 30.11.2027, M4 do 28.02.2028. Zaktualizowano też nagłówek „Czas trwania”, wiersz o braku czasu w punkcie 6 oraz krok 1 w punkcie 10.

**Problem:** w nagłówku plan.md jest wiersz „Matura: maj 2029; aplikacja na MIT jesienią 2028”, dopisany spoza tej sesji. Był sprzeczny z decyzją; na prośbę ucznia usunięty.

---

## 2026-12-11 (4): PDF-y Busha i Aristoffa oraz Stanleya i Du; terminy konkursów

**Co zrobiono**
- Przeczytano w całości PDF-y Bush i Aristoff (2003) oraz Stanley i Du (2012).
- **Bush i Aristoff:** potwierdzone. Zaniechali eksperymentów z surfaktantem „owing to the complications that accompany the introduction of surface tension gradients”, a jako przykład podają naprężenia Marangoniego. Cytat jest na **s. 236**, a nie 237, jak podał uczeń. Eksperyment z ~20% poszerzeniem (skok 3 cm, 1–2 krople) opisano na s. 234. Dokładny cytat wpisano do plan.md (przypis ¹).
- **Stanley i Du:** potwierdzone, że kinetyki adsorpcji nie modelują: Szyszkowski od stałego stężenia w objętości. **Nowa informacja:** mają już model z usztywnioną powierzchnią i bilansem Marangoniego. Zmieniono opis luki w plan.md: nowością jest sprzężenie kinetyki z przepływem (Da).
- Napięcie z hipotezą: Stanley i Du widzą lekkie przesunięcie skoku **na zewnątrz** przy rosnącym stężeniu. Zapisano w poprawki_planu.md (D0).
- Harmonogram (wariant: matura 2028) wpisany do plan.md już wcześniej. Teraz dopisano:
  - zgłoszenie na E(x)plory 2027 (termin z explory.pl, wg ucznia zwykle styczeń–luty);
  - zasady ISEF 2028 (wg ucznia: ≤ 12 kolejnych miesięcy badań, nic starszego niż 18 miesięcy przed ISEF). Okres badań do ISEF ustalono na **1.03.2027 – 28.02.2028**.
- Usunięto plik harmonogram_wariant_2027.md (jego treść jest już w plan.md).

**Problemy / do sprawdzenia**
- ISEF (maj 2028) może kolidować z maturą pisemną (maj 2028).
- Regulaminy E(x)plory i ISEF nie zostały sprawdzone w tej sesji (strony spoza listy dostępnych). Terminy pochodzą od ucznia.
- Czy Stanley i Du opublikowali zapowiedzianą kontynuację z SDS?

**Następny krok:** pozostałe PDF-y (6, 7, 9, 10, 11), odpowiedzi ucznia na pytania A i B, etap 1, część 2.

---

## 2026-12-11 (5): ocena wklejonej analizy „punkt B względem pięciu prac”

- Uczeń wkleił ocenę kierunku efektu Marangoniego, powołującą się na prace 6, 7, 9, 10 i 11. **PDF-y tych prac nie dotarły do sesji** (w uploadach są tylko Bush i Aristoff oraz Stanley i Du), więc cytatów z nich nie zweryfikowano.
- Sprawdzono rachunki:
  - Oszacowanie naprężeń jest poprawne co do rzędu wielkości. ū = 0,66 m/s; τ_ściana ≈ 3,3–9,9 Pa zależnie od profilu (wklejone 4,6 Pa mieści się w tym przedziale); stosunek naprężeń Marangoniego do τ_ściana wynosi ok. 1–65%.
  - Liczby przypisane Mallikowi i in. (25,3 → 42,7 mm przy γ 0,072 → 0,010 N/m) nie spełniają dokładnie skalowania γ^(−1/4), które daje 41,4 mm. Różnica ok. 3%, do wyjaśnienia w źródle.
  - Stała 0,286 różni się od 0,2705 (cytat w Bhagat, Wilson, Linden 2021). Do wyjaśnienia w oryginałach.
- Wklejona propozycja przeformułowania hipotezy („może odbiegać”) jest słabsza (trudniej ją sfalsyfikować) niż obecna hipoteza z Da. Nie wprowadzono jej do plan.md.
- Pytanie B (własna odpowiedź ucznia) nadal otwarte.

---

## 2026-12-11 (6): lektura PDF-ów 6, 7, 9, 10 i 11

**Co zrobiono:** wyciągnięto tekst z PDF-ów (pdftotext) i sprawdzono kluczowe twierdzenia. Wyniki wpisano do plan.md (przypisy ³–⁶) i do poprawki_planu.md (sekcja F).

**Wyniki**
- Wszystkie trzy twierdzenia z wklejonej analizy (Duchesne i Limat: „except when Marangoni effects are involved”; Duchesne i in.: wyprowadzenie dla jednorodnego γ; Mallik: 25,3 → 42,7 mm) **zgadzają się ze źródłami**. Mallik sam omawia czynnik 1,69 wobec 1,64.
- Stała C: 0,289 ± 0,015 (dopasowanie, Bhagat 2018 v1), 0,277 (Bhagat 2018 wg Mallika), 0,2705 (Bhagat 2021, teoria), 0,286 (Mallik 2026, teoria); profil paraboliczny 0,264, sześcienny 0,281.
- Bhagat 2018 (arXiv v1): γ dla SDBS = 38 mN/m wzięte z literatury (Sun i in. 2014), stężenia nie podano. Mallik: roztwór „saturated”.

**Decyzje**
- Kryterium M2: zgodność z **danymi**, nie z wzorem. Wybór definicji We raportujemy.
- Dane Bhagata dla SDBS służą tylko do weryfikacji modelu bazowego (reżim Da ≫ 1), nie do testu zależności od Da.

**Do zrobienia:** sprawdzić Mohajera i Li (2015), czy podają stężenie i rodzaj surfaktantu; Sun i in. (2014), czy podają CMC i stężenie roztworu nasyconego.

---

## 2026-12-11 (7): etap 1, część 2: profil Watsona

**Co zrobiono**
- Wyprowadzono równanie profilu Watsona: f'' = −K f², K = (3/2)c², h²U' = −(3/2)c²ν (`etap1/02_profil_watsona.md`).
- `e1_02_profil_watsona.py`: rozwiązanie przez `solve_bvp` z nieznanym parametrem K. Pierwsza próba (strzały + brentq) nie zadziałała, bo f(1) − 1 nie zmienia znaku.
- `e1_03_film_i_stala_C.py`: h(r), U(r), We(r) dla wody, Q = 1 L/min, d₀ = 2 mm. Stała l z warunku dopasowania Bhagata i in. (2018).

**Wyniki**
- f'(0) = 1,40218 (num. = dokł. B(1/3,1/2)/3 do 1e-14); C1 = 0,6150; C2 = 0,4754 = 2/(3c); C3 = 0,4000.
- Literatura: 1,402 / 0,615 (Mallik) / 0,4755 ✅; C1 = 0,6137 u Bhagata i in. 2021 różni się o 0,2%.
- Wzory U(r), h(r) identyczne z Watsonem w zapisie Stanleya i Du (współczynniki 0,06812 i 3,7988).
- Stała C: (a) We z prędkości średniej → 0,2858 (= Mallik 0,286 ✅); (b) strumień pędu → 0,3026; (c) wzory Bhagata i in. 2021 → 0,2769, w pracy podano 0,2705 (niezgodność, do zapytania autorów).
- R_j (We = 1, skończone l, Q = 1 L/min): (a) 24,4 mm, (b) 26,0 mm; symulacja Mallika: 25,3 mm.

**Decyzje**
- Programy „rzut z oporem” i „oscylator” uczeń pisze samodzielnie (własność pracy na konkursy).
- Pominięto przyspieszenie strumienia przez grawitację i obszar r < r_bl; do uwzględnienia w etapie 2.

---

## 2026-12-11 (8): decyzja ucznia; etap 2: model bazowy v1, M2

**Decyzja ucznia:** pominąć samodzielne programy (rzut z oporem, oscylator) i przejść do etapu 2. Uwaga: M1 (notatka własnymi słowami) oraz pytania A i B pozostają otwarte. To zadania ucznia, potrzebne do zgłoszenia na E(x)plory.

**Co zrobiono**
- `etap2/e2_00`: automatyczny odczyt punktów z rys. 3(a) Bhagata i in. 2018 (17 punktów; kalibracja ±0,07 mm). Dane w `etap2/dane/bhagat2018_fig3a.csv`.
- Definicję M2 wpisano do plan.md **przed** porównaniem.
- `etap2/watson.py` (moduł), `e2_01` (porównanie), `e2_02` (testy krytyczne).

**Wyniki**
- M2 spełnione dla wszystkich kryteriów: K2 i K3 dają średni błąd 3–4% (maks. 8,4%); K1 daje 2,8–8,5%.
- Wrażliwość: ±20–25% w U_jet lub r_bl → ≤ 1,2% w R_j.
- Test γ^(−1/4): R_SDBS/R_woda = 1,280 ± 0,031 (pomiar) wobec 1,174 (przewidywanie przy γ = 38 mN/m), ok. 3,4σ. Skalowanie zgadzałoby się przy γ_SDBS ≈ 27 mN/m. Wskazówka, nie wynik; γ = 38 pochodzi z literatury.

**Ograniczenia:** kryterium We = 1 przyjęte od Bhagata (nie rozstrzyga sporu); brak testu klasycznego kryterium grawitacyjnego (brak H w danych); jeden zbiór danych.

**Następny krok (czeka na „dalej”):** drugi zbiór danych (Mallik 2026), Sun i in. 2014 (γ SDBS), pełne r. (9) Bhagata.

---

## 2026-12-11 (9): dokończenie etapu 2

**Co zrobiono**
- Zbiór B: odczyt rys. 13(b) Mallika i in. 2026 (W2P 95/5, WG 8/7; dysza 3 mm). Kontrola: punkty SDBS odczytane z dwóch różnych prac zgadzają się do 0,08 mm.
- R. (9) Bhagata i in. 2018 (bez dp/dr i (ηh')²): test granicy Watsona 7e-10; zbieżność w D_stop do 0,002 mm; woda 1 L/min → 25,25 mm.
- Klasyczne kryterium grawitacyjne (Bush i Aristoff 2003, r. 2.11) z H = 3 mm (Mallik, s. 18).
- Sun i in. 2014 (γ SDBS): nie znaleziono w sieci.

**Wyniki**
- M2: wszystkie 3 modele (K1, K3, B9) na obu zbiorach mają średni błąd < 10%; najlepsze: K1 (2–4% poza SDBS) i B9 (2–6%).
- SDBS niedoszacowany przez każdy model (−3 do −9%).
- Model grawitacyjny + napięcie przy H = 3 mm: 5–7%; bardzo czuły na H (±0,5 mm → ±10 pkt %). Dane nie rozstrzygają sporu grawitacja/napięcie.

**Decyzja:** w etapie 3 równolegle K1 i B9.
**Etap 2 zakończony.** Czeka na „dalej” ucznia.

---

## 2026-12-11 (10): etap 3a – surfaktant z kinetyką Langmuira

**Co zrobiono**
- `etap3/surfaktant.py`: bilans d(rU_sθ)/dr = r(θ_eq − θ)/τ_ads na filmie Watsona (od r = a = d₀/2, strefa nielepka U_s = U_jet), równanie Szyszkowskiego, skok K1/K2 z lokalnym γ(r). Da = τ_film/τ_ads, τ_film = czas przelotu do R_eq (14,2 ms), zdefiniowane z góry.
- Testy `e3_01`: przypadki graniczne 1 i 2, porównanie z rozwiązaniem dokładnym (błąd ≤ 4·10⁻¹¹), zbieżność, czysta woda = etap 2.
- Mapa R_j/R_eq(Da) dla θ_eq ∈ {0,5; 0,9; 0,99} i θ_in ∈ {0, θ_eq} (`e3_02`); test spójności pominięcia Marangoniego (`e3_03`).

**Decyzje**
- B9 nie w 3a (wymaga członu dγ/dr = Marangoni) → 3b. W 3a: K1 i K2.
- Gdy θ ≥ 1 lub γ ≤ 0 przed skokiem → NaN, bez przycinania.
- Ward–Tordai (ograniczenie dyfuzją) odłożone do 3b/4.

**Wyniki**
- Da ≪ 1 → R_0 (czysta woda), Da ≫ 1 → R_eq; przejście Da ≈ 0,3–3.
- Kinematyka filmu: r·U_s maleje 2,4× od 11,5 mm do R_eq → ściskanie powierzchni → surfaktant gromadzi się przed skokiem (odpowiedź na pytanie B).
- Przestrzelenie: dla Da ≈ 1–100 θ > θ_eq, γ < γ_eq, R_j do +12% ponad R_eq (θ_eq = 0,5) → R_j(Da) niemonotoniczne. NIE ogłaszać: S = τ_M/τ_w = 0,3–0,66 przy Da ~ 1, więc Marangoni nie do pominięcia.

**Problemy**
- Langmuir + ściskanie: θ > 1 dla θ_eq ≥ 0,9, Da ≈ 1,5–150; Szyszkowski daje γ ≤ 0 przy θ ≈ 0,99. Pierwsza wersja kodu dawała przez to fałszywy pierwiastek (γ < 0 → We < 0); wykryte na wykresie, naprawione.
- Parametry kinetyczne surfaktantów: jeszcze niezebrane (zadanie ucznia, punkt startowy: przegląd Chang i Franses 1995, dane bibliograficzne do potwierdzenia).

**Następny krok (czeka na „dalej”):** etap 3b – Marangoni, lepsze równanie stanu, B9 z dγ/dr.

---

## 2026-12-11 (11): etap 3b – naprężenie Marangoniego (wersja robocza)

**Co zrobiono**
- `etap3/marangoni.py`: film całkowy z profilem u = Aη + Bη² (parametr u_s od swobodnej do sztywnej), bilans pędu z τ_s = dγ/dr, bilans surfaktantu jak w 3a; zmienne P, φ = −ln(1−θ), J; solve_bvp na [r_bl, R], skok K1 z lokalnym γ (R szukane brentq po długości obszaru).
- Testy `e3_05`: film całkowy vs Watson (R różni się o 7%, stosunek R_0/R_eq o 0,4%), granica słabego surfaktantu, Da → ∞, zbieżność (R stałe do 6 cyfr), bilans surfaktantu (7·10⁻¹¹), histereza.
- Mapa `e3_04` (θ_eq 0,5/0,9/0,99 × dwa warunki przy skoku × z/bez Marangoniego), wykresy `e3_06`.

**Decyzje**
- Marangoni = „dyfuzja” z D_M = hE/(4μ) → zagadnienie brzegowe; warunek przy skoku nieznany → dwa warianty (swobodny = główny, równowaga).
- Zmienna φ zamiast θ (θ < 1 zawsze).
- Wyniki 3b jako R_j/R_eq TEGO SAMEGO modelu całkowego (porównanie z „bez Marangoniego” na tym samym filmie).
- Na wykresie R_j nie rysujemy punktów z γ_min < 10 mN/m (umowa, nie literatura).
- B9 z dγ/dr → etap 4.

**Problemy**
- Iteracja punktu stałego dla R nie zbiegała się (Da ≈ 3) → zamiana na brentq po długości obszaru.
- Zgadywanie startowe na zagęszczonej siatce psuło solve_bvp → próbkowanie na równej siatce.
- Wariant „równowaga” nie działa dla Da < 0,05–0,15 (cienka warstwa przy końcu).

**Wyniki**
- Przypadki graniczne OK → M3 (wersja robocza).
- Najbardziej odporny wynik: przy Da ≈ 1 Marangoni przesuwa skok do środka (θ_eq = 0,5: 0,90–0,92 R_eq wobec 0,96 bez Marangoniego); powierzchnia zwalnia do 0,80 prędkości swobodnej.
- Przestrzelenie z 3a maleje (θ_eq = 0,5: z 8,5% do 3%/−1%); dla θ_eq = 0,9 przeskok do +28% przy γ_min ≈ 11 mN/m – efekt ekstrapolacji równania stanu, NIE wynik.

**Następny krok (czeka na „dalej”):** etap 4 – ale najpierw potrzebne prawdziwe parametry kinetyczne i równanie stanu (zadanie ucznia).

---

## 2026-12-11 (12): parametry surfaktantów – przygotowanie

**Co zrobiono**
- Decyzja ucznia: przed etapem 4 zebrać parametry.
- Wyszukiwanie (WebSearch, 4 zapytania): kandydaci dla SDS (k_a, k_d: arXiv 2608.28112; Γ∞: arXiv 2202.04570), SDBS (Γ∞, Frumkin: core.ac.uk 193971059), Triton X-100 (Γ∞ ok. 3e-6 – źródło niepewne). Przegląd Chang i Franses 1995 nie odnaleziony, tylko cytowania → dane bibliograficzne z etapu 3a nadal niepotwierdzone.
- Szablon CSV ze statusem każdej liczby (ZWERYFIKOWANE / NIEZWERYFIKOWANE / BRAK), instrukcja, skrypt `e3_07` (parametry → θ_eq, τ_ads, γ_eq, δ, Da dla układu Bhagata; domyślnie tylko zweryfikowane).

**Decyzje**
- Liczby z wyszukiwarki wpisane wyłącznie jako NIEZWERYFIKOWANE; nie trafiają do żadnego wyniku.
- Zalecenie: jeden surfaktant, jeden spójny zestaw parametrów, jedno źródło danych ze skokiem przy znanym stężeniu.

**Problemy**
- arxiv.org niedostępne z tego środowiska → potrzebne PDF-y od ucznia.
- Test skryptu na kandydatach SDS: γ_eq < 0 (θ_eq ≈ 0,9995 przy 1 mM) → parametry z różnych prac niespójne (jednostki? model? n?). Dobry przykład, dlaczego zasada „jeden zestaw z jednego źródła”.
- Stężenie SDBS u Bhagata nadal nieznane → bez niego Da dla tych danych nieoznaczone.

**Następny krok:** uczeń wybiera surfaktant i wgrywa PDF-y; weryfikacja liczb; potem etap 4.

---

## 2026-12-11 (13): decyzja – SDS + Triton X-100; weryfikacja parametrów; maile

**Decyzja ucznia:** SDS jako główny surfaktant, Triton X-100 jako kontrast. Powody (słowa ucznia): (1) SDS ma najwięcej danych kinetycznych, łatwiej o spójny zestaw z jednej pracy; (2) para szybki/wolny jest potrzebna do sprawdzenia hipotezy; (3) arXiv 2607.02309 ma SDS i Triton w jednej pracy; (4) SDBS dopiero, jeśli Bhagat poda stężenie.

**Co zrobiono**
- Przeczytane PDF-y: 2607.02309v1, 2605.03504v1, 2608.28112v2, 2202.04570v1 (szczegóły: `etap3/parametry/03_parametry_instrukcja.md`, p. 7).
- CSV uzupełnione: ZWERYFIKOWANE Γ∞, L_d, CMC (SDS, Triton), D (SDS); oznaczone INNY_UKLAD wartości z granicy woda/heksadekan.
- Skrypt `e3_07` liczy równowagę z L_d = k_a/k_d i podaje Da = k_a·X, dopóki k_a nieznane; liczy też δ = Γ/c i t_dyf = δ²/D.
- `maile.md`: mail do Bhagata z pytaniem o stężenie SDBS (i źródło 38 mN/m); krótki mail do Mohajera i Li (surfaktant, stężenie, dane). NIE wysłane.

**Problemy / odkrycia**
- Wyszukiwarka przypisała SDS-owi stałe C10E8 (17,1; 8,3e-3), a stałe SDS z 2608.28112 dotyczą granicy woda/heksadekan → nieprzydatne. Zasada „tylko z PDF-u” się obroniła.
- Chang i Franses 1995 potwierdzone bibliograficznie (ref. [42] w 2202.04570).
- k_a (powietrze/woda) nadal brak dla obu.
- Szacunek: t_dyf (SDS, 0,5–2 mM) = 7–83 ms ~ τ_film; δ (Triton) = 13–280 µm ~ h → stałe stężenie pod powierzchnią (założenie 3a/3b) nieuzasadnione → dyfuzja/zubożenie do modelu.
- γ przy CMC z Langmuira (≈ 30 mN/m) niższe o 5–6 mN/m od wartości odniesienia w 2605.03504 (35,8; 34,2) → do sprawdzenia na rys. 5a.

**Następny krok (czeka na ucznia):** decyzja: model z dyfuzją (Ward–Tordai) czy dalsze szukanie k_a; wysłanie maili po przeczytaniu prac.

---

## 2026-12-11 (14): dyfuzja i zubożenie (Ward–Tordai) jako wariant główny

**Decyzja ucznia:** dyfuzja i zubożenie w modelu = wariant główny; równolegle D dla Tritonu, k_a w Chang i Franses 1995; wyjaśnić rozbieżność γ przy CMC (rys. 5a w 2605.03504); każdą zmianę modelu tłumaczyć prostym językiem.

**Co zrobiono**
- Rozbieżność γ(CMC): automatyczny odczyt 16 punktów SDS z rys. 5a (Rubio i in. 2026, dane Tajimy 1970). Parametry z tekstu (n = 1, L_d = 37 µm) dają RMS 10 mN/m → nie opisują danych. Własne dopasowanie n = 2, Γ∞ = 3,9 µmol/m², K = 0,644 m³/mol: RMS 1,5 mN/m, γ(CMC) = 36,7. 35,8 i 34,2 mN/m to wartości z innej pracy (Varghese i in. 2024, MBP; podpis rys. 4, s. 9). Triton: model 29,1 vs dane 29–30 → zgodne.
- `dyfuzja.py`: dyfuzja pod ruchomą, rozciąganą/ściskaną powierzchnią + szybka kinetyka (izoterma Langmuira); metoda linii (160 węzłów), BDF.
- Testy `e3_09`: Ward–Tordai 3e-4; D → ∞, D → 0 (oba warianty θ_in) do 6e-5; zbieżność ~0,05%.
- Wyniki `e3_10`: SDS 0,1–8 mM, Q = 0,5/1/1,3 L/min; Triton skan D.
- Literatura: D Tritonu – kandydaci 2,6e-10 (arXiv 2105.12361) i 4e-10 (arXiv 1008.1230), NIEZWERYFIKOWANE. Chang i Franses: DOI 10.1016/0927-7757(94)03061-4, brak otwartego PDF.

**Decyzje**
- Równanie stanu SDS: wariant C (n = 2), oznaczony w CSV jako WLASNE_DOPASOWANIE.
- Szybka kinetyka (bez k_a) w modelu dyfuzyjnym: najkorzystniejszy przypadek dla adsorpcji.
- Triton: tylko skan D, dopóki brak zweryfikowanego źródła.

**Wyniki (model)**
- SDS: R_j/R_eq = 0,994–1,005 (Q = 1); ≤ 2% przy Q = 0,5. Poniżej rozrzutu pomiarów → SDS „równowagowy”. Marangoni ≤ 4% → pominięcie OK.
- Triton: R_j ≈ R_0 (czysta woda) w całym zakresie; R_j/R_eq = 0,94 … 0,78 (CMC); czułość na D (×10) < 1%, na θ_in ≤ 1%.
- Wcześniejszy szacunek „SDS przy Da ~ 1” był błędny (złe parametry równania stanu) – poprawiony.

**Problemy:** brak D dla Tritonu; brak dostępu do Chang i Franses; temperatura w źródłach nieznana; równanie stanu SDS to nasze dopasowanie.

**Następny krok (czeka na ucznia):** PDF-y dla D Tritonu; ewentualnie model mieszany k_a + dyfuzja; prognoza do eksperymentu SDS/Triton.

---

## 2026-12-11 (15): D Tritonu zweryfikowane; etap 4 – Stanley i Du

**Decyzja ucznia:** sprawdzić D w dwóch PDF-ach. Model k_a + dyfuzja odłożony do zdobycia pracy Chang i Franses (uczeń próbuje przez bibliotekę lub ResearchGate). Potem etap 4, zaczynając od pytania, czy model wyjaśnia kierunek przesunięcia u Stanleya i Du. Uczeń prosi, żeby nie zadawać mu pytań; pytania kontrolne zostają w raportach do późniejszej nauki.

**Wyniki**
- D Tritonu, oba cytaty wtórne:
  - 2,6e-10 m²/s – Quetzeri-Santiago i in. 2021 (arXiv 2105.12361v1, s. 9, rozdz. 4.1); tam też Γ∞ = 2,9e-6 i K = 1,5e3, zgodne z Rubio;
  - 4e-10 m²/s – Ritacco i in. 2010 (arXiv 1008.1230v2, s. 3), bez źródła.
  - CSV: ZWERYFIKOWANE.
- `e3_11`: Triton z tymi D daje R_j/R_0 = 1,000–1,010, czyli zachowuje się jak czysta woda (wniosek bez zmian). SDS w geometrii Stanleya i Du: R_j/R_eq = 0,987–0,995.
- Stanley i Du (PDF): rys. 3 odczytany ręcznie. r_j: 3,04 → 2,65 cm (pierwsza dawka) → 3,00 cm (4,4 mL/L).
- `e4_01`: w ich geometrii Q ≈ 1,35–1,5 L/min, 1/Fr² ≈ 0,005, więc grawitacja do pominięcia. Model równowagowy: γ 72 → 30 mN/m daje +27–35%.
- **Wniosek:** model wyjaśnia kierunek „na zewnątrz” (efekt równowagowy, jeśli surfaktant szybki). Nie wyjaśnia spadku przy pierwszej dawce (dane wody niepewne wg autorów; ewentualnie Marangoni) ani pierścienia r_i. Porównanie ilościowe niemożliwe bez γ(c) płynu.

**Problemy:** skład i γ płynu do naczyń nieznane; Q nie podane; pierścień r_i poza zakresem modelu.

**Następny krok:** Bush i Aristoff (+20%), potem Mohajer i Li.

---

## 2026-12-11 (16): podsumowanie na E(x)plory i plan eksperymentu domowego

- Napisano `PODSUMOWANIE_PROJEKTU.md` (1 strona, prostym językiem). Treść: hipoteza, reżimy 1–2 potwierdzone w modelu, reżim 3 odrzucony jako niemierzalny (≤ 1–4%, Marangoni ≤ 4%), prognoza SDS vs Triton, ograniczenia. Uczeń sam napisze zgłoszenie na E(x)plory.
- Do plan.md dodano punkt 4.6: opcjonalny eksperyment SDS (4 mM) vs Triton X-100 (ok. 0,02 mM, to samo γ_eq ok. 47 mN/m wg modelu), pomiar telefonem, procedura i bezpieczeństwo. Stężenie Tritonu policzone z izotermy Rubio i in.; masa molowa Tritonu ok. 625 g/mol do sprawdzenia na karcie produktu.
- Uczeń wysyła maile do Bhagata oraz Mohajera i Li (dziś/jutro).

---

## 2026-12-14 (17): repozytorium GitHub i pliki do Zenodo

- Prośba ucznia: wgrać projekt na https://github.com/hkminh2010-crypto/surfactant-hydraulic-jump i przygotować pliki do Zenodo.
- Ta sesja **nie ma dostępu** do tego repozytorium (GitHub odmówił), więc projekt przygotowano jako ZIP do ręcznego wgrania: `wydanie/surfactant-hydraulic-jump.zip`.
- Zawartość ZIP: kod, raporty, plan.md, DZIENNIK.md, PODSUMOWANIE_PROJEKTU.md, poprawki_planu.md, dane, wykresy, `docs/summary_EN.pdf`, README.md (EN), requirements.txt, LICENSE (MIT), .gitignore.
- Pominięto `maile.md` (prywatne szkice listów). Pominięto też PDF-y cytowanych prac, bo są chronione prawem autorskim.
- Zmiana techniczna: symlinki `etap3/watson.py` i `etap3/dane` zastąpiono plikiem-łącznikiem i zwykłym folderem (`e3_04_mapa.npz` przeniesiony do `etap3/dane`). Symlinki nie działają na Windows ani przy wgrywaniu przez przeglądarkę.
- Wszystkie skrypty obliczeniowe uruchomiono w czystej kopii (bez skryptów digitalizacji, które wymagają obrazów z PDF-ów).
- Zenodo:
  - `wydanie/preprint_PL_szkic.md`, `.docx`, `.pdf`: szkic preprintu po polsku do poprawki, z miejscami [DO ZROBIENIA];
  - `wydanie/summary_EN.pdf`: jednostronicowe podsumowanie po angielsku (do maila do prof. Zawały).
- W README, preprincie i podsumowaniu jest oświadczenie o użyciu asystenta AI. Treść do decyzji i redakcji ucznia.

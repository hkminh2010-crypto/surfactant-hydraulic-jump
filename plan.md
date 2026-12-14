# Plan projektu badawczego

## Gdzie skacze woda z detergentem? Model numeryczny kołowego skoku hydraulicznego z kinetyką adsorpcji surfaktantu

**Autor:** _(Twoje imię i nazwisko)_
**Czas trwania:** grudzień 2026 – wrzesień 2028 (matura maj 2028, aplikacja na MIT jesienią 2027)
**Charakter:** projekt obliczeniowy (laptop + Python), weryfikowany na danych opublikowanych w literaturze, bez eksperymentów laboratoryjnych

---

## 1. Hipoteza

> O promieniu kołowego skoku hydraulicznego cieczy z surfaktantem decyduje nie samo równowagowe napięcie powierzchniowe γ_eq, lecz stosunek czasu adsorpcji surfaktantu (τ_ads) do czasu przepływu cieczy od strumienia do skoku (τ_film). Model cienkiej warstwy z transportem surfaktantu, kinetyką adsorpcji i naprężeniem Marangoniego przewiduje trzy reżimy:
>
> 1. **τ_ads ≪ τ_film** (szybki surfaktant): R_j ∝ γ_eq^(−1/4), zgodnie z modelem Bhagata i in. (2018);
> 2. **τ_ads ≫ τ_film** (wolny surfaktant): R_j bliski wartości dla czystej wody, mimo niższego γ_eq;
> 3. **reżim pośredni:** zależność R_j od stosunku τ_ads/τ_film jest **niemonotoniczna**, ponieważ surfaktant gromadzi się przy skoku, a gradient napięcia usztywnia powierzchnię i może przesuwać skok do środka.
>
> Ten sam model powinien odtworzyć położenie nieruchomego pierścienia fal kapilarnych przed skokiem, obserwowanego w cieczach z detergentem (Stanley i Du, 2012).

**Parametr kontrolny:** liczba Damköhlera **Da = τ_film / τ_ads**.

**Kryterium falsyfikacji:** jeśli przy realistycznych parametrach R_j zależy wyłącznie od γ_eq (brak zależności od Da), hipoteza zostaje odrzucona. To też jest wartościowy wynik, bo potwierdza, że obecny model z Cambridge jest kompletny.

---

## 2. Tło i luka badawcza

| Rok | Praca | Co ustalono | Czego brakuje |
|---|---|---|---|
| 1964 | Watson | Klasyczna teoria lepkiej warstwy i skoku (grawitacja) | Brak napięcia powierzchniowego |
| 1993 | Bohr, Dimon, Putkaradze | Model uśredniony (shallow-water) skoku | Brak surfaktantu |
| 2003 | Bush i Aristoff (MIT) | Poprawka od napięcia powierzchniowego (siła krzywizny skoku); 1–2 krople detergentu poszerzają skok o ok. 20% (z 3 cm) | Badań z detergentem **zaniechano** z powodu gradientów napięcia i oczekiwanych naprężeń Marangoniego; wpływ gradientów „pozostawiony do przyszłych badań” ¹ |
| 2012 | Stanley i Du | Detergent tworzy nieruchomy pierścień zmarszczek przed skokiem; wyjaśnienie przez Marangoniego. Model: Watson z „usztywnioną” powierzchnią za pierścieniem + bilans naprężenia Marangoniego | Tylko płyn do naczyń (stężenie w mL/L), równowagowy Szyszkowski od stałego stężenia w objętości, bez kinetyki adsorpcji i bez transportu Γ; teoria odbiega od danych o ok. 50% ² |
| 2015 | Mohajer i Li | Surfaktant wyraźnie zwiększa promień skoku | Brak modelu kinetyki |
| 2018–2021 | Bhagat, Linden, Wilson (Cambridge) | Skok w zlewie wyznacza napięcie powierzchniowe, nie grawitacja: R_j ∝ (ρQ³/νγ)^(1/4) ³ | γ traktowane jako stała; dla SDBS γ = 38 mN/m wzięte z literatury, a nie zmierzone ⁴ |
| 2019 | Duchesne, Andersen, Bohr | Krytyka teorii Bhagata: wpływ γ „fully contained in the Laplace pressure”, dla cienkich filmów „much smaller than claimed” | Wyprowadzenie zakłada jednorodne γ (rozdz. II); spór nierozstrzygnięty ⁵ |
| 2022 | Duchesne i Limat | Próba pogodzenia obu teorii | Brak surfaktantu; sami wskazują Marangoniego jako jedyny wyjątek ⁵ |
| 2026 | Mallik, Jasak, Wilson, Linden, Bhagat (arXiv) | Eksperymenty + symulacje (OpenFOAM) potwierdzają R_j = 0,286(ρQ³/νγ)^(1/4); przy Q = 1 L/min zmiana γ z 0,072 na 0,010 N/m przesuwa skok z 25,3 na 42,7 mm | γ stałe w symulacjach; brak dynamicznego napięcia, adsorpcji i Marangoniego (w tekście nie pada słowo „Marangoni”) ⁶ |

¹ Bush i Aristoff (2003), **s. 236** (rozdz. 4, Discussion), sprawdzone w PDF 2026-12-11: „The dynamic significance of surface tension on the circular hydraulic jump was clearly demonstrated by the substantial (20%) jump expansion prompted by the addition of surfactant. However, these experiments were not pursued owing to the complications that accompany the introduction of surface tension gradients. For example, one expects Marangoni stresses to influence both the incident jet (Hancock & Bush 2002) and flow regimes marked by pronounced surface divergence, such as the Type II jumps (figure 2). The influence of surface tension gradients on the circular hydraulic jump is left as a subject for future consideration.” Opis samego eksperymentu (skok 3 cm, 1–2 krople detergentu lub środka zwilżającego, nowy promień „approximately 20% larger”): s. 234. Uwaga: ich eksperymenty główne prowadzono na roztworach glicerolu z wodą (1–30 cS), nie na czystej wodzie.

² Stanley i Du (2012), IPCSIT vol. 33, s. 7–12, sprawdzone w PDF 2026-12-11. Obniżenie napięcia liczą równaniem Szyszkowskiego Δσ = (RT/ω) ln(1 + K_ad c) (s. 10) i zakładają, że stężenie w objętości jest stałe, bo grubość warstwy zmienia się szybciej niż zachodzi dyfuzja surfaktantu (s. 10). Nie mają równania kinetyki adsorpcji ani bilansu Γ(r). **Mają już jednak** (s. 8–9): (a) zmodyfikowany profil Watsona z nieruchomą powierzchnią za pierścieniem (h_s = √2·h_w, U_x = U_w/√2), (b) bilans naprężenia Marangoniego z oporem lepkim, który wyznacza położenie pierścienia, (c) prognozę r_j − r_i ≈ A + B ln c, dobrze zgodną z danymi (s. 11, rys. 3). Ich model skoku odbiega od pomiarów o rząd 50% (s. 11). Sami piszą, że potrzebna jest teoria dla surfaktantów rozpuszczalnych i porównanie z czystym SDS (s. 12). Do sprawdzenia: czy ta zapowiedziana kontynuacja została opublikowana.

³ **Stała we wzorze R_j = C·(ρQ³/νγ)^(1/4) różni się między pracami** (sprawdzone w PDF 2026-12-11):

| C | Skąd | Źródło |
|---|---|---|
| 0,289 ± 0,015 | dopasowanie do danych (kolaps na rys. 2) | Bhagat i in. 2018, arXiv:1712.04255v1, s. 3 |
| 0,277 | teoria, We liczone ze strumienia pędu | Bhagat i in. 2018, wg Mallika i in. 2026, s. po r. (4.7) |
| 0,2705 | teoria, profil Watsona: C₁ = 0,6137, C₂ = 0,4755, f′(0) = 1,402; granica Q ≫ Q_c | Bhagat, Wilson, Linden 2021, arXiv:2010.04107v3, r. (3.6) |
| 0,286 | teoria, profil Watsona, We = ρU²h/γ = 1 | Mallik i in. 2026, arXiv:2609.22403v1, r. (4.7) |
| 0,264 / 0,281 | jw., profil paraboliczny / sześcienny | Mallik i in. 2026, s. po r. (4.7) |

Rozrzut 0,264–0,289 to ok. 9%, czyli prawie tyle, ile wynosi próg M2 (10%). **Wniosek dla M2:** model porównujemy z **danymi pomiarowymi**, a nie z którymś wzorem. Definicję We i kształt profilu traktujemy jako decyzję modelową, którą raportujemy.

⁴ Bhagat i in. 2018 (arXiv:1712.04255v1, tabela 1): woda 72 mN/m; WP95/5 42,5 mN/m (ref. [14] Vazquez i in. 1995); SDBS **38 mN/m, ref. [15] Sun i in., Soft Matter 10, 5463 (2014)**. Stężenia SDBS nie podano; Mallik i in. (2026) nazywają roztwór „saturated”. Dysza 2 mm, Q = 0,49–2 L/min. Do sprawdzenia, czy opublikowana wersja JFM 851 R5 różni się od arXiv v1. Wniosek (nasz, nie autorów): roztwór nasycony jest daleko powyżej CMC, więc adsorpcja jest szybka (Da ≫ 1). Według hipotezy to reżim 1, w którym R_j ∝ γ_eq^(−1/4) powinno działać, i tak jest w ich danych.

⁵ Duchesne, Andersen, Bohr (2019), arXiv:1903.11495v3, rozdz. II: „Surface tension thus only enters the normal component of the stress condition, and its effect is fully contained in the Laplace pressure. These results hold in general when the surface tension is uniform…”. Duchesne i Limat (2022), arXiv:2112.09538v1, rozdz. końcowy: „there is no increase or decrease of velocity that could be due alone to the action of surface tension, except when Marangoni effects are involved [Marmottant et al. (2000)]”.

⁶ Mallik i in. (2026), arXiv:2609.22403v1, rozdz. 5–6: symulacje przy ρ = 1000 kg/m³, ν = 10⁻⁶ m²/s, Q = 1 L/min, γ = 0,010–0,072 N/m. Promień maleje z 42,7 do 25,3 mm (czynnik 1,69, wobec 1,64 z γ^(−1/4)); symulacje leżą w granicach 4% od (4.7). Wartość 0,010 N/m to parametr symulacji, a nie realna ciecz. Wzrost R_j o 17% dla SDBS wynika z (0,072/0,038)^(1/4) = 1,17.

**Luka:** z dotychczasowego przeglądu (ok. 15 wyszukiwań, grudzień 2026) wynika, że nikt nie zbudował modelu skoku hydraulicznego uwzględniającego **kinetykę adsorpcji** surfaktantu i transport Γ(r). Sam efekt Marangoniego (usztywnienie powierzchni) jest już w modelu Stanleya i Du (2012), więc nowością projektu jest **sprzężenie kinetyki z przepływem** (liczba Da), a nie Marangoni jako taki. Nowość jest prawdopodobna, ale niepewna, i musi zostać potwierdzona przez ekspertów (zob. punkt 7).

---

## 3. Cel i pytania badawcze

**Cel główny:** zbudować i zweryfikować jednowymiarowy model numeryczny skoku hydraulicznego z transportem surfaktantu.

**Pytania badawcze:**

1. Czy model bez surfaktantu odtwarza znane wyniki (Watson, Bohr, Bhagat)?
2. Jak R_j zależy od Da przy stałym γ_eq?
3. Czy istnieje reżim niemonotoniczny i przy jakich parametrach?
4. Czy model odtwarza: poszerzenie o ~20% (Bush i Aristoff), dane Mohajera i Li, dane SDBS Bhagata, pierścień Stanleya i Du?
5. Jakie konkretne, sprawdzalne prognozy daje model dla par surfaktantów o tym samym γ_eq, ale różnej kinetyce (np. SDS i Triton X-100)?

---

## 4. Metoda

### 4.1. Model bazowy (bez surfaktantu)

- Osiowo symetryczna, stacjonarna cienka warstwa: grubość h(r), prędkość u(r, z).
- Podejście całkowe (Kármán–Pohlhausen), z założonym profilem prędkości jak u Bohra i in. (1993) lub Watsona (1964). Daje to układ **równań różniczkowych zwyczajnych w r**.
- Napięcie powierzchniowe uwzględnione przez ciśnienie Laplace'a i/lub kryterium Bhagata (We = 1 lub 1/We + 1/Fr² = 1).
- Położenie skoku: miejsce osobliwości rozwiązania albo spełnienia kryterium skoku. Dokładny wybór kryterium zostanie ustalony w etapie 2 i wszystkie warianty zostaną porównane.

### 4.2. Rozszerzenie o surfaktant

- **Stężenie powierzchniowe Γ(r)**, bilans na powierzchni:
  (1/r) · d(r · u_s · Γ)/dr = j_ads
- **Kinetyka adsorpcji Langmuira:**
  j_ads = k_a · c · (1 − Γ/Γ_∞) − k_d · Γ
  (wariant 2: adsorpcja ograniczona dyfuzją, przybliżenie Warda–Tordaia)
- **Równanie stanu** (Szyszkowski/Langmuir):
  γ(Γ) = γ_0 + R·T·Γ_∞ · ln(1 − Γ/Γ_∞)
- **Warunek Marangoniego** na swobodnej powierzchni:
  μ · ∂u/∂z |_(z=h) = dγ/dr
- **Warunek początkowy:** wiek powierzchni w chwili uderzenia strumienia t_0 = H_dyszy / U_strumienia, czyli Γ(r_0) z kinetyki adsorpcji na strumieniu.

### 4.3. Bezwymiarowanie

Kluczowe liczby: Re, We, Fr, **Da = τ_film/τ_ads**, **Ma** (liczba Marangoniego, czyli siła gradientów napięcia). Wyniki prezentowane jako R_j/R_Bhagat w funkcji (Da, Ma).

### 4.4. Narzędzia

| Narzędzie | Zastosowanie |
|---|---|
| Python 3, NumPy, SciPy (`solve_ivp`, `solve_bvp`) | Rozwiązywanie układu ODE |
| Matplotlib | Wykresy i mapy reżimów |
| Jupyter / VS Code | Środowisko pracy |
| Git + GitHub | Wersjonowanie kodu (publiczne repozytorium dokumentuje pracę) |
| WebPlotDigitizer | Odczyt danych z wykresów w artykułach |
| Zotero | Zarządzanie literaturą |
| _(opcjonalnie)_ Basilisk | Weryfikacja kilku przypadków pełną symulacją 2D osiowosymetryczną |

### 4.5. Dane do weryfikacji

1. Bhagat i in. (2018): woda, mieszanina woda/1-propanol, roztwór SDBS.
2. Bhagat, Wilson i Linden (2021): zestawienie danych z literatury (tabela 1).
3. Mohajer i Li (2015): woda i roztwór surfaktantu.
4. Bush i Aristoff (2003): poszerzenie skoku o ~20% po dodaniu detergentu.
5. Stanley i Du (2012): położenie pierścienia w zależności od stężenia.
6. Parametry kinetyczne surfaktantów (k_a, k_d, Γ_∞, CMC) z literatury chemii powierzchni dla SDS, SDBS i Tritonu X-100.

### 4.6. Opcjonalny eksperyment domowy: SDS vs Triton X-100 przy tym samym γ (dopisane 2026-12-11)

**Cel.** Sprawdzić główną prognozę modelu: przy tym samym γ z tensjometru skok z SDS jest o ok. 12–16% dalej niż dla czystej wody, a z Tritonem X-100 taki sam jak dla wody. Liczby z `etap3/e3_10`, `e3_11`; dla geometrii Bhagata i Stanleya–Du.

**Roztwory** (woda demineralizowana ze sklepu, nie z kranu: jony wapnia z twardej wody wytrącają SDS):

| Roztwór | Stężenie | Na 5 L | γ_eq z modelu |
|---|---|---|---|
| A: czysta woda | – | – | 72 mN/m |
| B: SDS | 4 mM (M = 288,4 g/mol) | 5,8 g | ok. 47 mN/m |
| C: Triton X-100 | ok. 0,02 mM | ok. 63 mg* | ok. 47 mN/m |
| D (opcja): Triton X-100 | 0,2 mM (blisko CMC) | ok. 0,63 g* | ok. 30 mN/m |

\* Przy średniej masie molowej ok. 625 g/mol (wartość katalogowa; **sprawdź na etykiecie/karcie produktu**). 63 mg nie odważysz wagą kuchenną, więc zrób roztwór podstawowy: 1,00 g Tritonu w 100 mL wody (10 g/L), potem 6,3 mL tego roztworu na 5 L. γ_eq to **wartości z modelu**. Jeśli szkoła ma tensjometr, zmierz je; ewentualnie zrób przybliżony pomiar metodą ważenia kropli (masa kropli z pipety ∝ γ; porównaj z wodą).

**Sprzęt** (koszt rzędu 100–200 zł, bez odczynników):
- płaska płyta: szkło lub pleksi, min. 30×30 cm, poziomowana (aplikacja poziomicy w telefonie);
- duża miska lub wanienka pod płytą na zebraną ciecz;
- zbiornik ze stałym poziomem: 5-litrowa butelka z kranikiem albo butla Mariotte'a (rurka w korku); przepływ nie zależy wtedy od ubytku cieczy;
- wylot: sztywna rurka o średnicy wewn. 3–5 mm, zamocowana pionowo w statywie 3–10 cm nad płytą;
- pomiar przepływu: menzurka + stoper (5 pomiarów, średnia);
- telefon na statywie **pionowo nad płytą**; linijka lub papier milimetrowy z okręgami pod przezroczystą płytą jako skala; termometr.

**Procedura:**
1. Ustal przepływ tak, żeby skok w czystej wodzie miał ok. 2–3 cm. **Nie ruszaj** potem wysokości ani zaworu.
2. Kolejność: A → C → D → B → A (kontrola na końcu). SDS na końcu, bo najtrudniej go spłukać. Między roztworami przepłucz zbiornik, rurkę i płytę wodą demineralizowaną (3×).
3. Na każdy roztwór: zmierz przepływ i temperaturę, zrób 5 zdjęć w odstępach ok. 10 s. Promień mierz na zdjęciu w 4 kierunkach (np. ImageJ albo dowolny program z linijką pikselową).
4. Powtórz całą serię innego dnia (≥ 2 serie).
5. Analiza: R/R_wody dla każdego roztworu, niepewność = rozrzut zdjęć i serii. Porównaj z prognozą: B ≈ 1,12–1,16; C ≈ 1,00; D ≈ 1,00 (a model równowagowy dawałby C ≈ D ≈ 1,10–1,30).
6. Zapisz wszystko w DZIENNIK.md, także wyniki, które nie pasują.

**Interpretacja:** jeśli B wyraźnie > C przy tym samym γ, to mocne wsparcie dla hipotezy. Jeśli B ≈ C ≈ 1,1–1,3, γ_eq wystarcza i reżim 2 jest odrzucony. Taki wynik też jest wartościowy.

**Bezpieczeństwo (najlepiej w szkolnej pracowni, pod opieką nauczyciela chemii; odczynniki kupuje szkoła):**
- **Przed zakupem przeczytaj karty charakterystyki** od dostawcy obu odczynników. Tam są obowiązujące zwroty zagrożeń; tu wymieniam tylko ogólne ryzyka.
- SDS w proszku: pyli się, drażni oczy, skórę i drogi oddechowe, szkodliwy po połknięciu. Waż w rękawiczkach, okularach ochronnych i masce przeciwpyłowej, bez przeciągu.
- Triton X-100 (stężony): grozi poważnym uszkodzeniem oczu, szkodliwy po połknięciu, toksyczny dla organizmów wodnych. Okulary obowiązkowo, pipeta zamiast nalewania.
- Rozcieńczone roztwory (~0,1%) są łagodne jak płyn do naczyń. **Stężonych resztek nie wylewaj do zlewu**; utylizacja wg karty i zaleceń szkoły.
- Woda i elektryczność: telefon i ładowarka z dala od rozprysków, żadnych pomp sieciowych przy misce. Mokra podłoga jest śliska: mata lub ręcznik, od razu wycieraj.
- Opisz naczynia z roztworami. Nic nie trzymaj w butelkach po napojach ani w naczyniach kuchennych używanych potem do jedzenia.

---

## 5. Harmonogram (wariant: matura maj 2028, aplikacja na MIT jesienią 2027)

> Wersja z 2026-12-11. Zastępuje harmonogram styczeń 2027 – grudzień 2028.
>
> **Terminy zewnętrzne** (podane przez ucznia, do potwierdzenia w regulaminach):
> - **E(x)plory 2027:** termin zgłoszeń sprawdzić na explory.pl (w poprzednich latach styczeń–luty).
> - **ISEF 2028 (maj 2028):** projekt może obejmować najwyżej **12 kolejnych miesięcy badań** i nic starszego niż **18 miesięcy przed ISEF**, czyli nic sprzed ok. listopada 2026 (sprawdzić dokładną datę ISEF 2028). Dlatego **okres badań do ISEF ustalamy na 1.03.2027 – 28.02.2028** (etapy 2–4). Etapy 0–1 to nauka i przegląd literatury. Wszystko datujemy w DZIENNIK.md, który służy też jako dziennik badań wymagany na ISEF.
> - **Konflikt:** ISEF w maju 2028 nakłada się na pisemną maturę (maj 2028). Sprawdzić daty obu, zanim zgłosimy się do ścieżki ISEF.
> „Pierwsze wyniki z surfaktantem” na wrzesień 2027 oznaczają wariant uproszczony (γ_dyn z kinetyki, bez pełnego Marangoniego; zob. punkt 6). Pełny Marangoni powstaje po wrześniu.

### Etap 0: Przygotowanie (grudzień 2026 – styczeń 2027)
- [ ] Przeczytać Mallika i in. (2026) oraz Stanleya i Du (2012) i ocenić, czy pomysł jest nowy.
- [ ] **Dopiero potem** wysłać e-mail do grupy Bhagata i Lindena (Cambridge) oraz do J. Busha (MIT).
- [ ] Znaleźć opiekuna naukowego (doktorant lub pracownik wydziału fizyki lub mechaniki, np. UW, PW, AGH, UJ).
- [ ] Założyć repozytorium GitHub i bibliotekę Zotero.
- **Decyzja „idziemy dalej / zmieniamy zakres”: do 31.01.2027.**

### Zgłoszenie na E(x)plory 2027 (styczeń – luty 2027, dokładny termin z explory.pl)
- [ ] Sprawdzić regulamin: wymagany format, limity wieku, ścieżka do ISEF 2028.
- [ ] Zgłoszenie zawiera: hipotezę, przegląd literatury (z cytatami z Busha i Aristoffa oraz Stanleya i Du), metodę, harmonogram i to, co już zrobione (kurs, pierwszy program, profil Watsona). Wyniki etapów 2–3a dojdą przed finałem.
- Zgłoszenie piszesz **sam**; ja mogę tylko skomentować wersję roboczą.

### Etap 1: Podstawy, wersja skrócona (styczeń – luty 2027)
- [x] Kurs: pochodne, całki, ODE, analiza wymiarowa; ciągłość, lepkość, warstwa przyścienna, Marangoni (`etap1/01_kurs_podstawy.md`).
- [x] Pierwszy program: kinetyka Langmuira, weryfikacja `solve_ivp` rozwiązaniem dokładnym.
- [x] Profil prędkości Watsona: wyprowadzenie, `solve_bvp`, zgodność stałych z literaturą (`etap1/02_profil_watsona.md`, `e1_02`, `e1_03`).
- [ ] 2 programy ODE pisane samodzielnie przez ucznia: rzut z oporem, oscylator tłumiony.
- [ ] Przeczytać: Watson (1964), Bush i Aristoff (2003), Bhagat i in. (2018), Duchesne i in. (2019).
- **Kamień milowy M1 (do 28.02.2027):** notatka (5–10 stron) „Co wiem o skoku hydraulicznym” własnymi słowami.

### Etap 2: Model bazowy (marzec – maj 2027, zapas: czerwiec) · początek okresu badań do ISEF (1.03.2027)
- [x] Zaimplementować model Watsona (sama lepkość + grawitacja): film (`etap2/watson.py`) i klasyczny warunek z H, wzór (2.11) Busha i Aristoffa (`e2_05`).
- [x] Dodać napięcie powierzchniowe zgodnie z Bhagatem: kryteria K1–K3 oraz pełne r. (9) bez dp/dr (`e2_04`).
- [x] Odtworzyć wykresy R_j(Q) z prac Bhagata dla wody i SDBS: **M2 formalnie spełnione 2026-12-11** (średni błąd 3–4% dla K2/K3; `etap2/01_model_bazowy.md`). Drugi, niezależny zbiór: Mallik i in. 2026 (W2P, WG) ✅. **M2 spełnione dla 3 modeli na 2 zbiorach.**
- **Kamień milowy M2 (do 31.05.2027):** kod odtwarza opublikowane wyniki z błędem < 10%. **Bez tego nie przechodzimy dalej.**
- **Definicja M2 (ustalona 2026-12-11, PRZED pierwszym porównaniem):** dla każdej cieczy z rys. 3(a) Bhagata i in. (2018) (woda, WP95/5, SDBS; punkty odczytane z wykresu) średni względny błąd |R_model − R_pomiar|/R_pomiar < 10%. Raportujemy też błąd maksymalny. Model nie ma parametrów dopasowywanych do tych danych; wszystkie stałe pochodzą z teorii (profil Watsona) lub z tabeli 1 pracy.

### Etap 3a: Surfaktant, wersja uproszczona (czerwiec – sierpień 2027)
- [x] Przypadek graniczny 1: surfaktant w równowadze, czyli γ = γ_eq wszędzie (musi dać wynik z etapu 2). ✅ 2026-12-11 (`etap3/e3_01`, różnica 0; zbieżność ∝ 1/Da)
- [x] Przypadek graniczny 2: surfaktant nierozpuszczalny i bez adsorpcji. ✅ (błąd 4·10⁻¹¹)
- [x] Kinetyka Langmuira → γ(r) → R_j, bez naprężenia Marangoniego (K1, K2; `etap3/01_surfaktant_kinetyka.md`). Ward–Tordai → 3b/4. Uwaga: model poza zakresem (θ>1) dla θ_eq ≥ 0,9 i Da ≈ 1,5–150; Marangoni nieistotny tylko dla Da ≤ 0,1 i ≥ 30.
- [ ] Zebrać parametry kinetyczne (k_a, k_d, Γ_∞, CMC) dla SDS, SDBS i Tritonu X-100, każdy ze źródłem.
  - W toku (2026-12-11): szablon `etap3/parametry/parametry_surfaktantow.csv`, instrukcja `etap3/parametry/03_parametry_instrukcja.md`, skrypt kontrolny `etap3/e3_07_parametry_na_Da.py`. Kandydaci z wyszukiwarki NIEZWERYFIKOWANI (brak dostępu do arxiv.org – potrzebne PDF-y). Test spójności na kandydatach SDS dał γ_eq < 0 → zestaw z różnych prac się nie składa.
  - 2026-12-11: **wybór: SDS (główny) + Triton X-100 (kontrast)**. Zweryfikowane w PDF: Γ∞, L_d = k_a/k_d, CMC (oba; Rubio i in. 2026, s. 10), D dla SDS (Pierre i in. 2022, s. 4). k_a dla powietrza/wody: BRAK. Szacunek: dopływ przez dyfuzję/zubożenie może dominować → priorytet: dyfuzja w modelu (Ward–Tordai).
- **Pierwsze wyniki (do 1.09.2027):** wykres R_j/R_Bhagat(Da) + podsumowanie projektu na 1 stronę.

### Aplikacja na MIT (wrzesień – październik 2027)
- [ ] Opis projektu w aplikacji (stan: M2 + wyniki 3a), uczciwie oddzielając to, co zrobione, od tego, co planowane.
- [ ] Early Action: ok. 1.11.2027; Regular Decision: początek stycznia 2028 (daty sprawdzić na mitadmissions.org).

### Etap 3b: Pełny Marangoni (wrzesień – listopad 2027) · wersja robocza zrobiona 2026-12-11
- [ ] Lepsze równanie stanu/kinetyka przy ściskaniu (θ ≤ 1, γ > 0), np. Frumkin; zadanie literaturowe z etapu 3a. Model z Marangonim usuwa problem θ > 1, ale przewiduje γ ≪ γ_eq przy ściskaniu → wynik dla Da ≈ 1–30 zależy od tego równania.
- [ ] B9 (r. 9 Bhagata) z członem dγ/dr – wymaga wyprowadzenia, przeniesione do etapu 4.
- [x] **Dyfuzja w filmie (Ward–Tordai) – wariant główny** ✅ 2026-12-11 (`etap3/dyfuzja.py`, `etap3/04_dyfuzja.md`): testy OK; SDS ≈ równowaga (≤ 0,6%), Triton ≈ czysta woda (do −21% wobec R_eq przy CMC). Równanie stanu SDS: własne dopasowanie n = 2.
- [x] D dla Tritonu X-100: 2,6e-10 (arXiv 2105.12361, s. 9) i 4e-10 (arXiv 1008.1230, s. 3) ✅ 2026-12-11; wynik bez zmian.
- [ ] Model mieszany: skończone k_a + dyfuzja – ODŁOŻONY do zdobycia Chang i Franses 1995.
- [x] Profil prędkości z parametrem prędkości powierzchni u_s (od swobodnej do sztywnej). ✅ (`etap3/marangoni.py`, rodzina parabol)
- [x] Warunek Marangoniego na powierzchni. ✅ Zagadnienie brzegowe; dwa warianty warunku przy skoku (swobodny / równowaga).
- [x] Testy zbieżności numerycznej (siatka, tolerancje). ✅ (`e3_05`)
- [ ] Warunek przy skoku: model obszaru za skokiem lub argument z pomiarów (wynik zależy od tego dla Da ≈ 1–30).
**Kamień milowy M3 (do 30.11.2027):** model z surfaktantem i Marangonim działa i zgadza się z oboma przypadkami granicznymi. ✅ wersja robocza 2026-12-11 (`etap3/02_marangoni.md`)

### Etap 4: Wyniki (grudzień 2027 – luty 2028)
- [ ] Mapa reżimów: R_j/R_Bhagat w funkcji (Da, Ma).
- [ ] Sprawdzenie, czy występuje niemonotoniczność.
- [ ] Porównanie z danymi z punktu 4.5.
- [x] Stanley i Du: kierunek przesunięcia skoku – model wyjaśnia jakościowo (`etap4/01_stanley_du.md`) ✅ 2026-12-11
- [ ] Przewidywanie położenia pierścienia r_i (wymaga modelu „czapy” przed skokiem).
- [ ] Bush i Aristoff (+20%), Mohajer i Li.
- [ ] Prognozy dla par SDS / Triton X-100 przy tym samym γ_eq.
- **Kamień milowy M4 (do 28.02.2028):** zestaw 6–8 wykresów odpowiadających na pytania badawcze 1–5. **Koniec okresu badań do ISEF (12 miesięcy).**

### Przerwa maturalna (marzec – maj 2028)
- Tylko drobne poprawki.

### Etap 5: Opracowanie i publikacja (czerwiec – wrzesień 2028)
- [ ] Praca w formacie artykułu (abstrakt, wstęp, metoda, wyniki, dyskusja, ograniczenia).
- [ ] Konsultacja z opiekunem i, jeśli się uda, z autorami z Cambridge lub MIT.
- [ ] Preprint na arXiv (physics.flu-dyn); wymaga rekomendacji, o którą można poprosić opiekuna.
- [ ] Publiczne repozytorium z kodem i danymi.
- **Kamień milowy M5:** praca gotowa.

> **Konkursy:** szczegóły w ramce na początku punktu 5. Prace po 28.02.2028 (etap 5) nie wchodzą do projektu ISEF; to opracowanie i publikacja.

---

## 6. Ryzyka i plan awaryjny

| Ryzyko | Prawdopodobieństwo | Co robię |
|---|---|---|
| Ktoś już opublikował taki model | Średnie | Zmieniam zakres: inny surfaktant, inna geometria (skok na pochylonej płycie, skok planarny) albo porównanie kryteriów skoku |
| Matematyka okazuje się za trudna | Średnie | Upraszczam: model z γ_dyn(t) bez pełnego Marangoniego (sama kinetyka); pomoc opiekuna |
| Model bazowy nie odtwarza danych (M2) | Średnie | Wynik sam w sobie: porównanie, które kryterium skoku najlepiej pasuje do danych; to też wkład w spór Bhagat–Bohr |
| Brak niemonotoniczności | Wysokie, i to jest OK | Raportuję wynik negatywny i mapę reżimów 1–2; hipoteza częściowo odrzucona |
| Za mało danych z literatury | Wysokie | Wyniki jako prognozy do sprawdzenia; prośba do autorów o surowe dane |
| Brak czasu (matura, olimpiady, aplikacja) | Wysokie | M2 do 31.05.2027 i wersja uproszczona 3a w wakacje; etap 4 skrócony do kluczowych wykresów; olimpiady zaplanować poza marcem–majem 2027 |

---

## 7. Weryfikacja nowości

- [ ] Google Scholar: „circular hydraulic jump surfactant”, „hydraulic jump adsorption kinetics”, „hydraulic jump Marangoni”, „hydraulic jump dynamic surface tension”.
- [ ] Sprawdzić prace cytujące Bush i Aristoff (2003), Stanley i Du (2012) oraz Bhagat i in. (2018).
- [ ] arXiv: kategoria physics.flu-dyn, słowa kluczowe jw.
- [ ] E-mail do ekspertów (wzór poniżej).

**Wzór e-maila (po angielsku):**

> Subject: Question from a high-school student about surfactant kinetics and the circular hydraulic jump
>
> Dear Dr Bhagat,
>
> I am a high-school student from Poland and I have been reading your papers on the circular hydraulic jump. I would like to build a thin-film model of the jump that includes surfactant adsorption kinetics and Marangoni stresses, to test whether the jump radius depends on the ratio of adsorption time to film transit time rather than on equilibrium surface tension alone. Before I start, could you tell me whether this has already been studied? Any suggestions would be greatly appreciated.
>
> Kind regards,
> _(imię i nazwisko)_

---

## 8. Kryteria sukcesu

| Poziom | Co oznacza |
|---|---|
| **Minimum** | Działający model bazowy odtwarzający literaturę (M2) + dobrze opisane ograniczenia |
| **Dobry wynik** | Model z surfaktantem, mapa reżimów, porównanie z danymi (M4) |
| **Bardzo dobry wynik** | Konkretne, sprawdzalne prognozy + odtworzenie pierścienia Stanleya i Du |
| **Wybitny wynik** | Preprint na arXiv, nagroda na E(x)plory/ISEF, kontakt lub współpraca z grupą badawczą |

---

## 9. Literatura startowa

1. Watson, E. J. (1964). The radial spread of a liquid jet over a horizontal plane. *J. Fluid Mech.* 20, 481–499.
2. Bohr, T., Dimon, P., Putkaradze, V. (1993). Shallow-water approach to the circular hydraulic jump. *J. Fluid Mech.* 254, 635–648.
3. Bush, J. W. M., Aristoff, J. M. (2003). The influence of surface tension on the circular hydraulic jump. *J. Fluid Mech.* 489, 229–238.
4. Stanley, P., Du, X. (2012). Modifications to the behavior of a circular hydraulic jump in the presence of a soluble surfactant. IPCSIT vol. 33 (Int. Conf. on Fluid Dynamics and Thermodynamics Technologies).
5. Mohajer, B., Li, R. (2015). Circular hydraulic jump on finite surfaces with capillary limit. *Phys. Fluids* 27, 117102.
6. Bhagat, R. K., Jha, N. K., Linden, P. F., Wilson, D. I. (2018). On the origin of the circular hydraulic jump in a thin liquid film. *J. Fluid Mech.* 851, R5.
7. Duchesne, A., Andersen, A., Bohr, T. (2019). Surface tension and the origin of the circular hydraulic jump in a thin liquid film. *Phys. Rev. Fluids* 4, 084001.
8. Bhagat, R. K., Linden, P. F. (2020). The circular capillary jump. *J. Fluid Mech.* (arXiv:1812.09210).
9. Bhagat, R. K., Wilson, D. I., Linden, P. F. (2021). Experimental evidence for surface tension origin of the circular hydraulic jump. arXiv:2010.04107.
10. Duchesne, A., Limat, L. (2022). Circular hydraulic jumps: where does surface tension matter? *J. Fluid Mech.* (arXiv:2112.09538).
11. Mallik, A. K., Jasak, H., Wilson, D. I., Linden, P. F., Bhagat, R. K. (2026). An experimental and numerical study of the circular hydraulic jump. arXiv:2609.22403.
12. Ward, A. F. H., Tordai, L. (1946). Time-dependence of boundary tensions of solutions. *J. Chem. Phys.* 14, 453.
13. Podręczniki: Craster i Matar, „Dynamics and stability of thin liquid films” (*Rev. Mod. Phys.* 2009); dowolny podręcznik wprowadzający do mechaniki płynów (np. Kundu i Cohen, *Fluid Mechanics*).

> Część danych bibliograficznych (zwłaszcza poz. 5) trzeba zweryfikować w Google Scholar przed cytowaniem.

---

## 10. Następne kroki (ten tydzień)

1. Przeczytać Mallika i in. (2026) oraz Stanleya i Du (2012); e-mail z punktu 7 wysłać dopiero potem.
2. Pobrać i przeczytać abstrakty prac 3, 6, 7 i 11.
3. Zainstalować Pythona (Anaconda) i rozwiązać pierwsze ODE w SciPy.
4. Zapytać nauczyciela fizyki lub informatyki o kontakt do uczelni.

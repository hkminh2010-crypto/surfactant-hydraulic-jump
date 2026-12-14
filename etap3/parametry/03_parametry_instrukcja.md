# Zadanie: parametry surfaktantów (przed etapem 4)

Data: 2026-12-11. Plik z danymi: `parametry_surfaktantow.csv`. Skrypt, który zamienia je na Da: `../e3_07_parametry_na_Da.py`.

## 1. Czego potrzebujemy i po co

| Parametr | Jednostka | Gdzie w modelu |
|---|---|---|
| k_a (stała adsorpcji) | m³/(mol·s) | τ_ads = 1/(k_a c + k_d), θ_eq |
| k_d (stała desorpcji) | 1/s | jw. |
| Γ∞ (maks. stężenie powierzchniowe) | mol/m² | równanie stanu γ(θ), „głębokość zubożenia” δ |
| CMC | mol/m³ (= mM) | powyżej CMC model monomerowy się zmienia |
| Frumkin a (oddziaływanie) | – | lepsze równanie stanu (problem z etapu 3b!) |
| D (dyfuzja monomeru) | m²/s | czy dopływ ogranicza dyfuzja (Ward–Tordai) |
| n (1 lub 2) | – | czynnik w równaniu stanu dla surfaktantów jonowych |
| temperatura pomiaru | °C | wszystkie powyższe od niej zależą |

## 2. Zasady (te same co dla całego projektu)

1. **Jeden spójny zestaw z jednej pracy (jednego dopasowania)** jest lepszy niż „najlepsze” liczby z trzech różnych prac. Dlaczego, pokazuje punkt 5.
2. Przy każdej liczbie wpisz: autor i rok, link, **stronę i numer tabeli/rysunku**, metodę pomiaru, temperaturę.
3. Status w CSV:
   - `ZWERYFIKOWANE`: sam przeczytałeś liczbę w PDF-ie (albo ja ją sprawdziłem w PDF-ie, który wgrasz);
   - `NIEZWERYFIKOWANE`: liczba pochodzi z opisu wyszukiwarki albo z cudzego cytatu;
   - `BRAK`: jeszcze nie znaleziono.
   Skrypt domyślnie używa **tylko** wierszy `ZWERYFIKOWANE`.
4. Sprawdź, **jakiego modelu** użyli autorzy: Langmuir czy Frumkin, kinetyka czy dyfuzja. Stała k_a z modelu dyfuzyjno-kinetycznego to nie to samo co k_a z czystej kinetyki.
5. Uważaj na jednostki:
   - k_a bywa podawane w m/s (wtedy mnoży Γ∞) albo w m³/(mol·s);
   - Γ∞ bywa podawane jako pole na cząsteczkę (Å²). Przelicznik: Γ∞ = 1/(N_A·A), gdzie dla A w Å² trzeba najpierw zamienić A na m² (1 Å² = 10⁻²⁰ m²);
   - stała Szyszkowskiego bywa podawana jako K [m³/mol] albo a_L = 1/K [mol/m³].

## 3. Kandydaci z wyszukiwarki: wszystko NIEZWERYFIKOWANE

Poniższe to opisy wygenerowane przez wyszukiwarkę, a nie przeczytane prace. **Żadnej liczby stąd nie wolno używać, dopóki nie przeczytasz jej w PDF-ie.**

- **SDS, k_a i k_d:** arXiv [2608.28112](https://arxiv.org/pdf/2608.28112), „Geometry-Controlled Dynamic Tensiometry Resolves Intrinsic Surfactant Adsorption Kinetics”. Opis podaje k_a = 17,1 m³/(mol·s) i k_d = 8,3·10⁻³ 1/s, ale też „9,63–10,62” przy innym modelu transportu. To trzeba wyjaśnić w tekście.
- **SDS, Γ∞:** arXiv [2202.04570](https://arxiv.org/pdf/2202.04570), „Influence of surfactant concentration on drop production by bubble bursting”. Opis: Γm = 4·10⁻⁶ mol/m²; praca podobno pisze, że stałe kinetyczne w literaturze są nieprecyzyjne.
- **SDBS, Γ∞ i Frumkin:** [core.ac.uk/download/193971059.pdf](https://core.ac.uk/download/193971059.pdf). Opis: 3,19 µmol/m², 52 Å² na cząsteczkę, Frumkin pasuje najlepiej. Parametr a i CMC trzeba odczytać.
- **SDS, desorpcja (inny model):** Morgan i in., *Langmuir* 2012, [PDF](https://people.maths.ox.ac.uk/griffit4/papers/morgan_langmuir_2012.pdf). Używa innego modelu, więc liczb nie da się wprost przenieść.
- **Triton X-100:** wartości ok. 3·10⁻⁶ mol/m² pojawiają się w opisach arXiv [2605.03504](https://arxiv.org/pdf/2605.03504), [2607.02309](https://arxiv.org/pdf/2607.02309), [2409.16029](https://www.arxiv.org/pdf/2409.16029). Nie wiadomo, w której, a D nie znaleziono.
- **Przegląd Chang i Franses (1995):** wyszukiwarka nie znalazła samej pracy, tylko cytowania. Dane bibliograficzne, które podałem w etapie 3a, nadal są **niepotwierdzone**. W cytowaniach pojawia się też Chang, Wang, Franses (1992), *Colloids and Surfaces*.

Z tego środowiska nie mam dostępu do arxiv.org (tak było też w etapie 1). **Wgraj PDF-y**, a sprawdzę liczby tak jak przy Bushu i Aristoffie: cytat, strona, tabela.

## 4. Najważniejsze pytanie strategiczne: który surfaktant?

Do porównania z pomiarami potrzebujemy surfaktantu, dla którego znamy **i parametry, i stężenie użyte w eksperymencie ze skokiem**.
- **SDBS u Bhagata:** stężenie nieznane (etap 2: Mallik pisze tylko „saturated”). Bez tego nie wyznaczymy Da, nawet z idealnymi parametrami. Pytanie o stężenie warto dopisać do maila do autorów (lista z etapu 2).
- **SDS lub Triton X-100:** dużo danych kinetycznych w literaturze. Trzeba jednak znaleźć eksperyment ze skokiem hydraulicznym, w którym podano stężenie. Kandydat do sprawdzenia: Mohajer i Li (2015), *Phys. Fluids* 27, 117102 (pozycja z plan.md, otwarta od etapu 2).

Proponuję: **jeden surfaktant, jeden spójny zestaw parametrów, jedno źródło danych ze skokiem.** Lepiej mało, ale pewnie.

## 5. Pierwsze uruchomienie skryptu: przykład, dlaczego zasada 1 jest ważna

Uruchomiłem `e3_07` na kandydatach dla SDS z opcją `--niezweryfikowane`. **To nie jest wynik**, tylko test skryptu:

```
 c [mM]   θ_eq   τ_ads [ms]  γ_eq [mN/m]  δ [µm]  Da (Q = 0,5…1,3 L/min)
   1    0.9995     58.5         -3.7       4.00    0.158 … 0.295
   8    0.9999     7.31        -24.3       0.50    1.27 … 2.36
```

- **γ_eq < 0 jest fizycznie niemożliwe.** k_a/k_d z jednej pracy i Γ∞ z drugiej nie pasują do siebie: θ_eq ≈ 0,9995 przy 1 mM, a równanie Szyszkowskiego daje wtedy ujemne napięcie. Możliwe przyczyny: inne jednostki k_a, inny model w źródle (np. Frumkin), n = 1 zamiast 2 albo zła liczba z wyszukiwarki. Skrypt wychwycił to w kilka sekund i po to istnieje.
- Gdyby parametry się potwierdziły (i zgadzały z γ), dla SDS w zakresie 1–8 mM wyszłoby Da ~ 0,2–2. To właśnie zakres, w którym mapy z etapów 3a/3b pokazują największe efekty. **Nie wpisujemy tego jako wyniku.** Pokazuje to tylko, że warto szukać dobrze.
- θ_eq bardzo bliskie 1 oznacza, że prawdziwe roztwory mogą leżeć w zakresie, w którym równanie stanu Szyszkowskiego zawodzi (etap 3b, p. 5a). To kolejny argument za Frumkinem.

## 6. Lista kontrolna

- [ ] Wybrać surfaktant (punkt 4) i zapisać uzasadnienie w DZIENNIK.md.
- [ ] Znaleźć jedną pracę z pełnym zestawem: k_a, k_d, Γ∞ (+ a Frumkina), z temperaturą i metodą.
- [ ] Znaleźć D i CMC (mogą być z innej pracy, ale ta sama temperatura).
- [ ] Wgrać PDF-y. Zweryfikowane liczby wpisać do CSV ze statusem `ZWERYFIKOWANE` i stroną/tabelą.
- [ ] Uruchomić `python e3_07_parametry_na_Da.py <surfaktant> <stężenia w mM>` i porównać γ_eq z modelu ze zmierzonym γ. Musi się zgadzać, zanim przejdziemy dalej.
- [ ] Znaleźć eksperyment ze skokiem i znanym stężeniem (Mohajer i Li 2015?) albo dopisać pytanie o stężenie do maila do Bhagata.

---

## 7. Wynik weryfikacji PDF-ów (2026-12-11)

Decyzja: **SDS główny, Triton X-100 jako kontrast** (szybki/wolny), SDBS tylko jeśli Bhagat poda stężenie.

| Praca | Co faktycznie zawiera | Do modelu? |
|---|---|---|
| Rodríguez-Aparicio i in. 2026, arXiv 2607.02309v1 | s. 5: CMC = 0,24 / 8,1 mM (Triton / SDS), Γ∞ = 3,0 / 3,9 µmol/m² (SDS za Tajima 1970). s. 2: „We do not consider any model to describe surfactant transport and sorption kinetics, as these become complicated for ionic surfactants such as SDS”. **Brak k_a, k_d.** | CMC, Γ∞ ✅ |
| Rubio i in. 2026, arXiv 2605.03504v1 | s. 10: równanie stanu σ = σc − Γ∞RgT ln(1 + L_d c/Γ∞), L_d = k_a/k_d (s. 4). Triton: Γ∞ = 3,03 µmol/m², L_d = 3,83 mm (dopasowanie). SDS: Γ∞ = 3,9 µmol/m², L_d = 0,037 mm (Tajima 1970). Zastrzeżenie autorów: SDS nie spełnia ściśle Langmuira. **Brak k_a osobno.** | **Spójny zestaw równowagowy dla obu** ✅ |
| Brigodiot i in. 2026, arXiv 2608.28112v2 | k_a = 17,1 i k_d = 8,3·10⁻³ to **C10E8 na granicy woda/heksadekan** (tab. 1, s. 9), nie SDS. SDS: k_a = 9,63 m³/(mol·s), k_d = 1,86 1/s (tab. 2, s. 11), ale też **woda/heksadekan**, model jonowy, γ0 = 48,9 mN/m. | ❌ inny układ. Wyszukiwarka pomyliła substancje: dobra lekcja |
| Pierre, Poujol, Séon 2022, arXiv 2202.04570v1 | s. 4: Γm = 4·10⁻⁶ mol/m² (za Lu i in. 1995), D = 5·10⁻¹⁰ m²/s (za Kinoshita i in. 2017); „lack of precision in the sorption rates”; wniosek: dynamika SDS ograniczona dyfuzją. Wzór na τ_b w tekście jest wymiarowo niepoprawny (literówka?), więc go nie używamy. | D ✅, Γ∞ (wartość alternatywna) |
| Chang i Franses 1995 | **Dane potwierdzone** przez ref. [42] w 2202.04570: *Colloids Surf. A* 100, 1–45. Samej pracy nie mamy. | – |

**Wynik skryptu** (`e3_07`, tylko liczby zweryfikowane, T = 25 °C założone, bo żadne źródło nie podaje temperatury):

| | c [mM] | θ_eq | γ_eq model [mN/m] | δ = Γ/c [µm] | t_dyf = δ²/D [ms] |
|---|---|---|---|---|---|
| SDS | 0,5 / 1 / 2 / 4 / 8,1 | 0,83 … 0,987 | 55 / 49 / 43 / 37 / 30 | 6,4 / 3,5 / 1,9 / 0,95 / 0,48 | 83 / 25 / 6,9 / 1,8 / 0,45 |
| Triton | 0,01 … 0,24 | 0,93 … 0,997 | 52 … 29 | 280 … 13 | brak D |

**Wnioski, które zmieniają plan:**
1. **k_a dla powietrza/wody nadal brak** dla obu surfaktantów. Pewne jest tylko K = k_a/k_d.
2. **Dyfuzja jest prawdopodobnie ważniejsza niż kinetyka adsorpcji.** Dla SDS czas dyfuzji t_dyf przy 0,5–2 mM (7–83 ms) jest porównywalny z czasem przelotu filmu (≈ 14 ms). Dla Tritonu δ = 13–280 µm jest porównywalne z **grubością filmu** (h ≈ 0,1–0,3 mm). Film może więc w ogóle nie zawierać dość surfaktantu, żeby pokryć powierzchnię (zubożenie). Założenie z etapów 3a/3b, że stężenie pod powierzchnią jest stałe, **nie jest uzasadnione** dla Tritonu i dla SDS poniżej ok. 2 mM.
3. Liczba Damköhlera powinna więc mieć wersję dyfuzyjną: Da_D = τ_film / t_dyf. Dla SDS przy 0,5–4 mM wychodzi ok. 0,2–8. **Szacunek, nie wynik:** SDS w tym zakresie stężeń przechodziłby przez Da_D ~ 1, czyli dokładnie przez zakres ciekawy dla hipotezy.
4. Model Langmuira z tymi parametrami daje przy CMC γ ≈ 30 mN/m (SDS) i 29 mN/m (Triton). W 2605.03504 (s. 9, podpis rys. 4) jako wartości odniesienia do normalizacji podano 35,8 mN/m (SDS, c/cmc = 1,3) i 34,2 mN/m (Triton, c/cmc = 1). **Różnica ok. 5–6 mN/m do wyjaśnienia:** może chodzić o inną wielkość (normalizacja danych MBP) albo o granicę równania Langmuira. Trzeba porównać z rys. 5a tej pracy.

**Następne kroki (propozycja):** (a) dodać do modelu dyfuzję i zubożenie w filmie (Ward–Tordai), zamiast szukać k_a; (b) znaleźć D dla Tritonu; (c) sprawdzić rys. 5a w 2605.03504 (punkt 4).

### 7.x Aktualizacja 2026-12-11 (po `e3_08` i etapie dyfuzji)

- **Rozbieżność γ przy CMC – rozwiązana.** Parametry SDS cytowane przez Rubio i in. (n = 1, L_d = 37 µm) nie odtwarzają danych z ich rys. 5a (RMS 10 mN/m). Przyjęto własne dopasowanie: n = 2, Γ∞ = 3,9 µmol/m², K = 0,644 m³/mol (RMS 1,5; γ(CMC) = 36,7). 35,8/34,2 mN/m to dane Varghese i in. 2024 (MBP), podpis rys. 4, s. 9. Szczegóły: `etap3/04_dyfuzja.md`, zmiana 1.
- **Szacunek „Da_D ~ 0,2–8” w tej sekcji jest NIEAKTUALNY** (oparty na złym równaniu stanu). Po poprawce SDS: t_dyf = 0,3–7 ms < τ_film = 14 ms.
- D dla Tritonu: kandydaci w CSV ze statusem NIEZWERYFIKOWANE; potrzebne PDF-y.

# Gdzie skacze woda z detergentem? Podsumowanie projektu (stan: 11.12.2026)

**Zjawisko.** Strumień wody uderza w płaski talerz i rozlewa się cienką, szybką warstwą. W pewnej odległości warstwa nagle grubieje i zwalnia: to kołowy skok hydrauliczny. Widać go w każdym zlewie. Od Bhagata i in. (2018) wiadomo, że dla małych przepływów o promieniu skoku decyduje głównie **napięcie powierzchniowe** γ: im niższe, tym skok dalej.

**Problem.** Detergent (surfaktant) obniża γ, ale nie od razu. Cząsteczki muszą najpierw dotrzeć z cieczy do powierzchni. Tymczasem warstwa wody płynie od strumienia do skoku tylko ok. **14 ms**. Tensjometr mierzy γ po długim czasie, a skok „widzi” γ świeżej powierzchni.

## Hipoteza

O promieniu skoku nie decyduje samo γ z tensjometru, tylko porównanie dwóch czasów: **czasu, w którym surfaktant obsadza powierzchnię**, i **czasu przepływu warstwy do skoku**. Przewidywane były trzy reżimy:
1. surfaktant szybki: skok jak w równowadze (wzór Bhagata);
2. surfaktant wolny: skok jak dla czystej wody, mimo niższego γ;
3. reżim pośredni: nietypowe, niemonotoniczne zachowanie przez efekt Marangoniego (różnice napięcia ciągną powierzchnię).

## Co zrobiłem

Napisałem w Pythonie model numeryczny cienkiej warstwy (profil Watsona 1964, kryterium skoku Bhagata 2018). Krok po kroku dodałem:
- przyklejanie się surfaktantu do powierzchni (kinetyka);
- rozciąganie i ściskanie powierzchni przez przepływ;
- efekt Marangoniego;
- dyfuzję cząsteczek z głębi cieczy (równanie Warda–Tordaia).

**Kontrola modelu:**
- Bez surfaktantu model trafia w zmierzone promienie skoku Bhagata i in. (2018) ze średnim błędem 3–9%.
- Każdy krok przeszedł testy: znane rozwiązania dokładne i przypadki graniczne (czysta woda, równowaga).

**Parametry:**
- Do obliczeń wybrałem parę: **SDS** (szybki) i **Triton X-100** (wolny).
- Każdy parametr ma źródło z numerem strony.
- Jedna liczba jest moim dopasowaniem: równanie stanu SDS, dopasowane do danych Tajimy (1970), bo wartości podane w literaturze do tych danych nie pasowały.

## Co model pokazuje

- **Reżim 1 – SDS:** skok praktycznie jak w równowadze (różnica ≤ 0,6% przy 1 L/min). SDS „zdąży”, bo wystarczy mu warstwa cieczy grubości ok. 1 µm, a dyfuzja w 14 ms sięga kilku µm.
- **Reżim 2 – Triton X-100:** skok jak dla czystej wody, choć według γ z tensjometru powinien być nawet **28–35% dalej** (przy CMC). Triton musiałby zebrać cząsteczki z warstwy grubości 13–600 µm, więc nie zdąży.
- **Odporność:** wynik dla Tritonu prawie nie zależy od niepewnych parametrów. Dziesięciokrotna zmiana współczynnika dyfuzji zmienia go o < 1%, a stan powierzchni strumienia przed uderzeniem o ≤ 1%.
- **Nowy wniosek:** o „szybkości” decyduje głównie **dyfuzja** (skąd cząsteczki muszą przypłynąć), a nie samo przyklejanie się.

## Co odrzucam (uczciwie)

- **Reżim 3 nie daje mierzalnego efektu.**
  - Prosta wersja modelu pokazała niemonotoniczny wynik.
  - Po dodaniu Marangoniego efekt maleje do 1–4%, czyli poniżej rozrzutu pomiarów (~3%).
  - Dla realnych surfaktantów naprężenie Marangoniego to **≤ 4%** tarcia o dno. Nie twierdzę więc, że reżim 3 istnieje w praktyce.
- **Pierścienia zmarszczek** obserwowanego przez Stanleya i Du (2012) mój model na razie nie odtwarza.

## Główna prognoza (sprawdzalna)

Dwa roztwory o **tym samym γ z tensjometru** (ok. 47 mN/m: SDS ok. 4 mM, Triton ok. 0,02 mM) dają **różne skoki**:
- SDS: ok. **13% dalej** niż czysta woda;
- Triton: **tak samo** jak czysta woda.

Zwykły wzór, który używa tylko γ, przewiduje dla obu to samo. Pomiar promienia z dokładnością ~2–3% wystarczy, żeby to rozstrzygnąć.

**Zgodność z literaturą (jakościowa):** u Stanleya i Du (2012) skok przy rosnącym stężeniu płynu do naczyń przesuwa się na zewnątrz. Model to wyjaśnia, jeśli ich płyn jest „szybki”. Liczbowo porównać się nie da, bo nie podali γ ani przepływu.

## Ograniczenia

1. Model zakłada najkorzystniejszą dla adsorpcji, natychmiastową kinetykę przyklejania; brakuje stałej k_a. Dla Tritonu wniosek to tylko wzmacnia, dla SDS efekt mógłby być trochę większy.
2. Kryterium skoku (We = 1, Bhagat 2018) jest w literaturze sporne (Duchesne i in. 2019).
3. Liczę tylko roztwory poniżej CMC (bez miceli); temperatura 25 °C jest przyjęta.
4. Pomiary z surfaktantem, z którymi mogę się porównać, nie podają stężenia ani γ. Napisałem do autorów (Bhagat; Mohajer i Li).
5. To model, nie pomiar: prognoza czeka na eksperyment.

**Co dalej:** porównanie z Bushem i Aristoffem (2003) oraz Mohajerem i Li (2015); prosty eksperyment SDS vs Triton (plan w plan.md, punkt 4.6).

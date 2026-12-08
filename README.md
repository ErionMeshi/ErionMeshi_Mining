# Optimizimi i misionit «Mine the Belt» me kërkim me tufë dhe vlerësim me mbushje me ujë

Erion Meshi · Dhjetor 2026

## Përmbledhje

Ky projekt zgjidh problemin «Mine the Belt» nga gara Space Optimisation Competition (SpOC) e Agjencisë Evropiane të Hapësirës (ESA, 2022) [1]. Një anije duhet të vizitojë asteroide me radhë dhe të minojë tre materiale, me qëllim që materiali më i paktë në fund të jetë sa më i madh. Zgjidhja ndërtohet me kërkim me tufë (*beam search*): rruga zgjatet hap pas hapi dhe në çdo interval kohor ruhen vetëm rrugët më premtuese. Për t'i krahasuar rrugët e pjesshme përdoret një funksion vlerësimi i bazuar në parimin e mbushjes me ujë (*water-filling*). Ky funksion nuk e dënon një rrugë që për momentin ka mbledhur shumë nga një material dhe pak nga një tjetër, nëse ka ende kohë për ta balancuar. Zgjidhja më e mirë arrin vlerën −10.8248, më të mirë se fituesi i garës (−10.663) dhe se rezultati më i mirë aktual në platformën e garës (−10.7).

## 1. Problemi

### 1.1 Përshkrimi

- Në një brez rreth yllit TRAPPIST-1 ndodhen 10 000 asteroide. Çdo asteroid ka një masë (deri në 1) dhe një lloj: materiali 0, 1, 2 ose karburant.
- Anija niset nga një asteroid i zgjedhur lirisht në ditën 0, me rezervuar plot (1 njësi karburanti). Asteroidi i nisjes nuk minohet.
- Kalimi nga një asteroid te tjetri llogaritet si transfer Lambert, pra si orbita që lidh dy pozicione brenda një kohe fluturimi të caktuar. Ai kushton karburant: 1 njësi karburanti = 10 km/s ndryshim shpejtësie (Δv).
- Në çdo asteroid anija minon 1/30 njësi mase në ditë dhe qëndron më së shumti 60 ditë. Masa e minuar nga asteroidet e karburantit shkon në rezervuar, i cili mban më së shumti 1 njësi.
- Çdo asteroid vizitohet vetëm një herë, dhe çdo mbërritje duhet të ndodhë deri në ditën 1827 (5 vjet). Meqë kufizohet vetëm mbërritja, minimi i asteroidit të fundit mund të vazhdojë pas kësaj dite, pra ai jep gjithë masën e tij.

### 1.2 Formulimi

Le të jenë <i>M</i><sub>0</sub>, <i>M</i><sub>1</sub> dhe <i>M</i><sub>2</sub> masat e mbledhura nga tre materialet. Vlera që minimizohet është

<p align="center"><i>f</i> = −min(<i>M</i><sub>0</sub>, <i>M</i><sub>1</sub>, <i>M</i><sub>2</sub>)</p>

Pra, rezultati varet vetëm nga materiali më i paktë, dhe zgjidhja e mirë duhet të jetë njëkohësisht efikase (të mbledhë shumë) dhe e balancuar (të mbledhë afërsisht njësoj nga secili material). Rregullat dhe vlerësimi zyrtar janë në skedarin `udp.py` të ESA-s.

### 1.3 Të dhënat

*Tabela 1. Llojet e asteroideve. Gjysmëboshti i madh i orbitës është largësia mesatare e asteroidit nga ylli.*

| Lloji | Numri | Gjysmëboshti i madh mesatar (AU) | Asteroide me masë > 0.8 |
|---|---|---|---|
| Materiali 1 | 306 | 0.164 | 56 |
| Materiali 0 | 4192 | 0.178 | 952 |
| Karburanti | 998 | 0.201 | 202 |
| Materiali 2 | 4504 | 0.224 | 982 |

Dy vëzhgime janë të rëndësishme. Së pari, materiali 1 është shumë i rrallë, prandaj mbledhja e tij kërkon më shumë transfere se e materialeve të tjera. Së dyti, llojet janë të ndara në hapësirë: materialet 0 dhe 1 ndodhen kryesisht në zonën e brendshme, materiali 2 në atë të jashtme, dhe kalimi ndërmjet zonave kushton 2–3 km/s. Prandaj është më efikase që një material të mblidhet në një bllok transferesh brenda të njëjtës zonë, sesa të ndërrohet materiali në çdo hap.

## 2. Ideja e zgjidhjes

Numri i rrugëve të mundshme rritet në mënyrë eksponenciale me numrin e hapave, prandaj ato nuk mund të provohen të gjitha. Kërkimi me tufë [6] e ndërton rrugën hap pas hapi dhe në çdo shkallë ruan vetëm *B* rrugët e pjesshme më premtuese (në këtë projekt *B* = 40). Shkallët këtu janë intervale kohore me gjerësi *w* ditë, të quajtura koshe.

*Algoritmi 1. Kërkimi me tufë mbi koshe kohore.*

```
Hyrja: asteroidi i nisjes, gjerësia e tufës B, gjerësia e koshit w (ditë)
1. Gjendja fillestare: asteroidi i nisjes, dita 0, rezervuari plot.
2. Për çdo kosh kohor, nga më i hershmi te më i vonshmi:
   a) rendit gjendjet e koshit sipas vlerësimit V (seksioni 3.3);
   b) mbaj B gjendjet më të mira, pa dublikata;
   c) për secilën gjendje gjenero transferet e mundshme (seksioni 3.2)
      dhe vendos gjendjet e reja në koshat e mëvonshëm.
3. Gjendjeve më të mira u shto transferet përfundimtare (seksioni 3.4).
4. Kthe zgjidhjen me vlerën më të mirë sipas udp.fitness.
```

Pjesa më e rëndësishme e metodës është vlerësimi *V*, sepse ai vendos cilat rrugë mbahen dhe cilat hidhen. Vlerësimi i bazuar thjesht në materialin më të paktë do t'i hidhte rrugët që mbledhin materialet në blloqe, pikërisht strategjinë më efikase. Vlerësimi me mbushje me ujë (seksioni 3.3) e shmang këtë problem.

## 3. Metoda

### 3.1 Gjendja dhe koshat kohorë

Një gjendje është një rrugë e pjesshme: asteroidet e vizituara, kohët e mbërritjes dhe të minimit, karburanti i mbetur dhe masat e mbledhura <i>c</i> = (<i>c</i><sub>0</sub>, <i>c</i><sub>1</sub>, <i>c</i><sub>2</sub>). Gjendja vendoset në koshin me numër

<p align="center"><i>b</i> = ⌊ (<i>t</i><sub>nisjes</sub> + <i>δ</i>) / <i>w</i> ⌋</p>

ku <i>t</i><sub>nisjes</sub> është dita kur anija mbaron minimin dhe është gati të niset, *w* është gjerësia e koshit, <i>δ</i> një zhvendosje opsionale e kufijve (zakonisht 0), dhe ⌊ ⌋ tregon pjesën e plotë. Kështu krahasohen vetëm gjendje që janë gati për nisje në kohë të përafërt.

### 3.2 Gjenerimi i transfereve

Nga çdo gjendje mund të shkohet teorikisht te 10 000 asteroide, me shumë kohë fluturimi të mundshme. Për ta mbajtur llogaritjen të shpejtë, transferet gjenerohen në tri faza, nga më e përafërta te më e sakta:

1. *Përzgjedhja.* Me një vlerësim të shpejtë të Δv, nga largësia ndërmjet pozicioneve, zgjidhen rreth 400 asteroidet më të afërta që nuk janë vizituar, plus disa nga çdo lloj dhe nga materiali më i paktë. Asteroidet shumë të vogla përjashtohen.
2. *Vlerësimi i përafërt.* Për çdo kandidat provohen 14 kombinime (2 kohë pritjeje × 7 kohë fluturimi) me një zgjidhës të vektorizuar të problemit të Lambert-it, që llogarit njëkohësisht mijëra transfere. Ruhen 60 kandidatët që japin vlerësimin *V* më të lartë.
3. *Rafinimi.* Për këta 60 provohen 15 kombinime rreth zgjidhjes së përafërt dhe zgjidhet ai me kosto më të vogël *J* = ditë + 60 · karburant. Pra, një njësi karburanti vlerësohet sa 60 ditë.

Asteroidet e materialeve minohen plotësisht, ndërsa te asteroidet e karburantit minohet derisa të mbushet rezervuari. Pas një transferi drejt një materiali duhet të mbeten të paktën 0.15 njësi karburanti, që anija të mos ngecë.

### 3.3 Vlerësimi me mbushje me ujë

Për një gjendje llogariten fillimisht ditët e mbetura *R* dhe sa material mund të mblidhet ende:

<p align="center"><i>Q</i> = (<i>R</i> + 60 · <i>F</i>) / 60</p>

ku *F* është karburanti i dobishëm (ai që mund të shpenzohet në kohën e mbetur). Numri 60 në emërues është kostoja mesatare, në ditë, e një njësie materiali, përfshirë fluturimin dhe furnizimin me karburant.

Pastaj pyetet: nëse këto *Q* njësi do të shpërndaheshin në mënyrën më të mirë, deri në çfarë niveli *L* mund të ngriheshin të tre materialet? Niveli *L* zgjidh ekuacionin

<p align="center"><i>w</i><sub>0</sub> · max(0, <i>L</i> − <i>c</i><sub>0</sub>) + <i>w</i><sub>1</sub> · max(0, <i>L</i> − <i>c</i><sub>1</sub>) + <i>w</i><sub>2</sub> · max(0, <i>L</i> − <i>c</i><sub>2</sub>) = <i>Q</i>,<br>ku (<i>w</i><sub>0</sub>, <i>w</i><sub>1</sub>, <i>w</i><sub>2</sub>) = (1, 1.5, 1)</p>

Emri vjen nga një analogji: tre enë me funde në lartësi <i>c</i><sub>0</sub>, <i>c</i><sub>1</sub> dhe <i>c</i><sub>2</sub> mbushen me sasinë *Q* ujë; uji mbush së pari enën më të ulët dhe niveli i përbashkët që arrihet është *L* [5]. Pesha 1.5 për materialin 1 shpreh faktin që ai është më i rrallë, pra më i kushtueshëm. Vlerësimi i gjendjes është *V* = *L*, ku në llogaritje shtohen edhe 0.6 njësi te materiali që përfiton më shumë, si vlerë e pritshme e asteroidit të fundit (që minohet falas).

*Shembull (me peshat (1, 1, 1) për thjeshtësi).* Dy gjendje kanë mbledhur gjithsej 27 njësi: gjendja A ka <i>c</i> = (10, 8, 9), e pabalancuar, dhe gjendja B ka <i>c</i> = (9, 9, 9), e balancuar.

| | Shumë kohë e mbetur (<i>Q</i> = 20) | Afër fundit (<i>Q</i> = 1) |
|---|---|---|
| Gjendja A (10, 8, 9) | <i>L</i> = 15.67 | <i>L</i> = 9.00 |
| Gjendja B (9, 9, 9) | <i>L</i> = 15.67 | <i>L</i> = 9.33 |

Kur ka ende shumë kohë, të dy gjendjet vlerësohen njësoj, sepse A ka kohë ta balancojë veten. Afër fundit gjendja e balancuar vlerësohet më lart, sepse nuk ka më kohë për ta korrigjuar çekuilibrin. Një vlerësim i bazuar vetëm në materialin më të paktë do ta kishte dënuar gjendjen A gjatë gjithë misionit (8 kundrejt 9). Kjo veti lejon strategjinë me blloqe të seksionit 1.3: një material mblidhet me transfere të lira brenda së njëjtës zonë, dhe balancimi bëhet më vonë.

Para zgjedhjes së *B* gjendjeve, vlerësimit i zbritet një term i vogël që varet nga sa të lira janë transferet e ardhshme drejt materialit më të paktë.

### 3.4 Fundi i misionit

Gjatë kërkimit ruhen gjendjet me materialin më të paktë më të madh (gjendjet elitare). Secilës prej tyre i shtohen deri në katër transfere përfundimtare, ku çdo transfer zgjidhet që të rrisë sa më shumë materialin më të paktë. Të gjitha zgjidhjet kontrollohen me funksionin zyrtar `udp.fitness`, i cili përdor bibliotekën pykep dhe algoritmin e Izzo-s për problemin e Lambert-it [4].

### 3.5 Implementimi

I gjithë algoritmi ndodhet në skedarin `beam_search.py`, i shkruar në Python me NumPy. Gjendjet e një koshi zgjerohen paralelisht në disa procese. Për të njëjtat parametra rezultati është gjithmonë i njëjtë, pavarësisht nga numri i proceseve dhe nga kompjuteri. Zgjidhja ruhet te `best.json` vetëm kur është më e mirë se ajo që ka skedari, dhe skripti `make_submission.py` e kthen atë në formatin e platformës së garës.

## 4. Rezultatet

### 4.1 Pesë zgjidhjet më të mira

*Tabela 2. Pesë zgjidhjet më të mira. Kolona «Transfere» jep numrin e asteroideve të materialeve dhe të karburantit.*

| Nr. | Vlera | Nisja | Koshi (ditë) | Transfere | Σ Δv (km/s) | <i>M</i><sub>0</sub> / <i>M</i><sub>1</sub> / <i>M</i><sub>2</sub> |
|---|---|---|---|---|---|---|
| 1 | −10.8248 | 8092 | 8 | 40 + 13 | 111.5 | 10.887 / 10.825 / 11.176 |
| 2 | −10.6055 | 8237 | 12 | 37 + 13 | 112.4 | 10.864 / 10.732 / 10.605 |
| 3 | −10.5959 | 2578 | 8 | 39 + 12 | 102.3 | 10.600 / 10.596 / 10.673 |
| 4 | −10.5751 | 2551 | 8 | 40 + 14 | 110.3 | 10.826 / 10.772 / 10.575 |
| 5 | −10.5696 | 1254 | 8 | 40 + 13 | 108.1 | 10.570 / 10.576 / 11.037 |

Secila zgjidhje riprodhohet saktësisht me komandën përkatëse (rreth 2 minuta për komandë me 4 procese). Zgjidhja nr. 1 është ajo që ndodhet në `best.json` dhe në `submission_upload.json`.

Zgjidhja 1 (−10.8248):

```
python beam_search.py --start-id 8092 --beam 40 --bw 8 --out zgjidhja_1.json
```

Zgjidhja 2 (−10.6055):

```
python beam_search.py --start-id 8237 --beam 40 --bw 12 --out zgjidhja_2.json
```

Zgjidhja 3 (−10.5959):

```
python beam_search.py --start-id 2578 --beam 40 --bw 8 --out zgjidhja_3.json
```

Zgjidhja 4 (−10.5751):

```
python beam_search.py --start-id 2551 --beam 40 --bw 8 --out zgjidhja_4.json
```

Zgjidhja 5 (−10.5696):

```
python beam_search.py --start-id 1254 --beam 40 --bw 8 --out zgjidhja_5.json
```

### 4.2 Krahasimi me rezultatet e tjera

*Tabela 3. Krahasimi (vlera më negative është më e mirë).*

| Zgjidhja | Vlera |
|---|---|
| Ky projekt | −10.8248 |
| Rezultati më i mirë aktual në platformën e garës | −10.7 |
| SpOC 2022, vendi i parë (CS Group) [1, 3] | −10.663 |
| SpOC 2022, vendi i dytë (IIIA-CSIC) [2] | −10.103 |
| Algoritmi bazë i projektit, `baseline.py` (*greedy*: në çdo hap asteroidi me raportin më të mirë vlerë/kosto) | −0.6 deri −1.9 |

### 4.3 Analiza e zgjidhjes më të mirë

Zgjidhja më e mirë viziton 53 asteroide: 40 materiale dhe 13 karburante. Deri në mbërritjen te asteroidi i fundit (dita 1826), 961 ditë shkojnë për minimin e materialeve, 306 për minimin e karburantit dhe 560 për fluturim; asteroidi i fundit minohet edhe 26 ditë pas kësaj. Mesatarisht një transfer kushton 2.10 km/s. Materialet 0 dhe 1 mblidhen kryesisht në gjysmën e parë të misionit dhe materiali 2, në zonën e jashtme, në gjysmën e dytë. Pjerrësia mediane e orbitave të asteroideve të vizituara është 1.64°, ndërsa mesatarja e të gjitha asteroideve është 5.0°; asteroidet me orbita të rrafshëta janë më të lira për t'u arritur.

Zgjidhja nuk është plotësisht e balancuar: materiali 2 e tejkalon materialin më të paktë me 0.35 njësi. Një shpërndarje e barabartë e së njëjtës masë totale do të jepte rreth −10.96, gjë që tregon se ka ende hapësirë për përmirësim.

## 5. Analiza eksperimentale

Rezultati i një nisjeje luhatet shumë nga një asteroid nisjeje te tjetri, prandaj çdo ndryshim u krahasua mbi të njëjtat nisje, me dhe pa ndryshimin.

*Tabela 4. Ndikimi i zgjedhjeve kryesore.*

| Zgjedhja | Krahasimi | Rezultati |
|---|---|---|
| Vlerësimi me mbushje me ujë | kundrejt vlerësimit të mëparshëm (kombinim i materialit më të paktë dhe mesatares), 8 nisje, <i>B</i> = 8 | mesatarja nga −8.54 në −9.79 |
| Pesha e materialit 1 | <i>w</i><sub>1</sub> = 1; 1.25; 1.5; 1.75; 2 (8 nisje) | −8.58; −9.60; **−9.79**; −9.73; −9.56 |
| Gjerësia e tufës | <i>B</i> = 8 dhe 40 (6 nisje), 120 (3 nisje) | −9.83; −10.07; pa përmirësim të qartë me 120 |
| Vlera e karburantit në rafinim | 60 kundrejt 40 ditë për njësi (4 nisje) | −10.20 kundrejt −10.14 |
| Gjerësia e koshit | 8 kundrejt 12 ditë (94 dhe rreth 330 nisje) | mesatarja −10.22 kundrejt −10.15 |

Gjetja më e papritur ka të bëjë me koshat. Nga e njëjta nisje 8092, koshat 4 dhe 8 ditë japin të njëjtën zgjidhje (−10.8248), ndërsa koshat 6 dhe 12 ditë japin −10.48 deri −10.53. Të gjitha këto rrugë kanë të njëjtat 13 transfere të para, deri në ditën 431, dhe ndahen pas saj. Pra, rezultati varet nga vendi ku bien kufijtë e koshave, sepse ata përcaktojnë cilat gjendje konkurrojnë me njëra-tjetrën. Kjo shpjegon pse rezultatet e nisjeve të ndryshme kanë devijim standard rreth 0.20, dhe pse strategjia më e mirë është provimi i shumë nisjeve, jo zgjerimi i tufës.

Disa ide të tjera nuk sollën përmirësim: rindërtimi i segmenteve ndërmjet dy ndalesave të karburantit, bashkimi i pjesëve të rrugëve të ndryshme (122 kombinime), rinisja e kërkimit nga pika të ndërmjetme të rrugës, kufizimi i numrit të gjendjeve me të njëjtin prind dhe përdorimi vetëm i asteroideve më të rënda. Zgjidhja −10.8248 duket kështu një optimum lokal i fortë për këtë metodë.

## 6. Përfundime

Projekti tregon se për problemin «Mine the Belt» një kërkim me tufë arrin rezultate shumë të mira kur gjendjet vlerësohen sipas nivelit që mund të arrihet në fund, jo sipas gjendjes aktuale. Vlerësimi me mbushje me ujë ishte përmirësimi më i madh, sepse lejon mbledhjen e materialeve në blloqe. Zgjidhja më e mirë (−10.8248) e kalon rezultatin fitues të SpOC 2022 (−10.663).

Metoda ka edhe kufizime. Vlerësimi është heuristik dhe nuk garanton zgjidhjen optimale, kohët e pritjes dhe të fluturimit zgjidhen nga një rrjetë e kufizuar vlerash, dhe rezultati është i ndjeshëm ndaj ndarjes kohore. Hapa të mundshëm për të ardhmen janë një vlerësim i mësuar nga të dhënat e kërkimit dhe një optimizim më i saktë i fundit të misionit.

## Shtojca A. Struktura e projektit dhe përdorimi

| Skedari | Përmbajtja |
|---|---|
| `beam_search.py` | Algoritmi kryesor (kërkimi me tufë). |
| `baseline.py` | Algoritmi bazë *greedy*, me të cilin filloi projekti; përdoret për krahasim (Tabela 3). |
| `test_local.py` | Kontroll i instalimit: `udp.py`, pykep dhe të dhënat. |
| `make_submission.py` | Kthen `best.json` në skedarin për platformë, `submission_upload.json`. |
| `udp.py` | Përkufizimi zyrtar i problemit nga ESA. Nuk ndryshohet. |
| `data/spoc/mining/candidates.txt` | Të dhënat e 10 000 asteroideve. |
| `best.json` | Zgjidhja më e mirë (−10.8248). |
| `submission_upload.json` | E njëjta zgjidhje në formatin e platformës, gati për ngarkim. |

Kërkesat: Python 3.8 ose më i ri, NumPy dhe pykep (`conda install -c conda-forge pykep`). Komandat ekzekutohen brenda folderit të projektit. Kontrolli i instalimit:

```
python test_local.py
```

Kërkim me shumë nisje të rastësishme (asteroidet e nisjes zgjidhen me radhë nga materialet 0, 1 dhe 2):

```
python beam_search.py --starts 150 --seed 51
```

E njëjta seri me kufij të tjerë koshash jep rrugë të tjera (seksioni 5):

```
python beam_search.py --starts 150 --seed 51 --boff 4
```

Pa `--out`, zgjidhja ruhet te `best.json`, por vetëm nëse është më e mirë se ajo që ka skedari. Skedari për platformë përgatitet pastaj me:

```
python make_submission.py
```

Algoritmi bazë, për krahasim (zgjidhjen e ruan te `solution.json`):

```
python baseline.py --runs 3 --seed 0
```

Çdo proces i `beam_search.py` përdor rreth 0.5 GB RAM, dhe ekzekutimi mund të ndërpritet në çdo kohë me Ctrl+C.

*Tabela A1. Opsionet e `beam_search.py`.*

| Opsioni | Vlera e paracaktuar | Kuptimi |
|---|---|---|
| `--start-id` | – | Asteroidi i nisjes |
| `--starts`, `--seed` | 1, 0 | Numri i nisjeve të rastësishme dhe fara e rastësisë |
| `--beam` | 40 | Gjerësia e tufës *B* |
| `--bw` | 8 | Gjerësia e koshit kohor (ditë) |
| `--boff` | 0 | Zhvendosja e kufijve të koshave (ditë) |
| `--jobs` | 4 | Numri i proceseve paralele |
| `--out` | `best.json` | Skedari i zgjidhjes |

Parametrat e tjerë të metodës (60 ditë për njësi materiali dhe karburanti, pesha 1.5 e materialit 1, bonusi 0.6 i asteroidit të fundit, rezerva 0.15 e karburantit, numri i kandidatëve në çdo fazë) janë konstante në fillim të `beam_search.py`.

## Referencat

1. ESA Advanced Concepts Team. *SpOC – Belt Mining*. Prezantim në workshop-in SpOC, 2022. https://indico.esa.int/event/426/contributions/7129/attachments/4736/7224/SpOC%20-%20Belt%20Mining.pdf
2. Alien Colony Optimizers (IIIA-CSIC). *Mine the Belt*. Prezantim në workshop-in SpOC, 2022. https://indico.esa.int/event/426/contributions/7125/attachments/4729/7217/AlienColonyOptimizers_Mine_the_Belt.pdf
3. ESA Advanced Concepts Team. *SpOC 2022 winners announcement*, 4 korrik 2022. https://www.esa.int/gsp/ACT/news/2022-07-04-SpOC-winners-announcement/
4. D. Izzo. Revisiting Lambert's problem. *Celestial Mechanics and Dynamical Astronomy*, 121(1):1–15, 2015.
5. T. M. Cover, J. A. Thomas. *Elements of Information Theory*, 2nd ed. Wiley, 2006.
6. B. T. Lowerre. *The HARPY Speech Recognition System*. Disertacion doktorature, Carnegie Mellon University, 1976.

# Optimizimi i misionit «Mine the Belt» me kërkim me tufë dhe funksion vlerësimi me mbushje me ujë

Erion Meshi

Dhjetor 2026

## Përmbledhje

Ky punim trajton problemin «Mine the Belt» të garës Space Optimisation Competition (SpOC), të organizuar nga Advanced Concepts Team i Agjencisë Evropiane të Hapësirës (ESA) në vitin 2022. Detyra është të ndërtohet një rrugë nëpër një brez prej 10 000 asteroidesh, brenda 1827 ditëve, e tillë që të maksimizohet masa minimale e minuar ndër tre materiale. Propozohet një kërkim me tufë (*beam search*) mbi koshe kohore, në të cilin transferet e mundshme gjenerohen në tri faza me zgjidhje të vektorizuara të problemit të Lambert-it, ndërsa gjendjet e pjesshme vlerësohen me një funksion të bazuar në parimin e mbushjes me ujë (*water-filling*). Ky funksion nuk e penalizon çekuilibrin e përkohshëm ndërmjet materialeve kur koha e mbetur mjafton për ta korrigjuar, dhe kështu bën të mundura strategjitë me blloqe materialesh. Zgjidhja më e mirë e gjetur ka vlerë objektivi −10.8248, më të mirë se rezultati fitues i garës (−10.663) dhe se rezultati më i mirë aktual në platformën e garës (−10.7). Analiza eksperimentale tregon gjithashtu se rezultati i kërkimit varet fort nga ndarja e boshtit kohor në koshe, çka shpjegon variancën e madhe ndërmjet nisjeve të ndryshme.

## 1. Hyrje

Në problemin «Mine the Belt» [1] një anije udhëton nga një asteroid te tjetri dhe minon në secilin prej tyre një nga tre materialet ose karburant. Problemi bashkon një komponent kombinatorik (zgjedhja dhe renditja e asteroideve) me vendime të vazhdueshme (kohët e mbërritjes dhe të minimit), nën kufizimin e karburantit. Meqë objektivi është masa minimale ndër tre materialet, zgjidhja duhet të jetë edhe efikase, edhe e balancuar.

Kontributet e këtij punimi janë:

1. një funksion vlerësimi i gjendjeve që e kthen kohën dhe karburantin e mbetur në sasi të pritshme materiali dhe e shpërndan këtë sasi në mënyrë optimale ndër materialet (seksioni 3.3);
2. një procedurë zgjerimi në tri faza, e cila e mban të ulët koston llogaritëse të çdo hapi të kërkimit (seksioni 3.2);
3. një studim eksperimental i parametrave, i gjerësisë së tufës, i ndarjes kohore dhe i disa metodave të kërkimit lokal (seksioni 4).

## 2. Formulimi i problemit

Le të jetë $\mathcal{A} = \{0, \dots, 9999\}$ bashkësia e asteroideve. Çdo asteroid $a$ ka elemente orbitale kepleriane rreth yllit TRAPPIST-1, masë $\mu_a \in (0, 1]$ dhe lloj $m(a) \in \{0, 1, 2, 3\}$, ku llojet 0, 1 dhe 2 janë materiale dhe lloji 3 është karburant. Një zgjidhje është një varg asteroidesh të ndryshëm $(a_0, a_1, \dots, a_n)$ me kohë mbërritjeje $t_i$ dhe kohë qëndrimi (minimi) $\tau_i$. Anija niset nga $a_0$ në $t_0 = 0$ me rezervuar plot. Asteroidi i nisjes nuk minohet.

Transferi $i$ niset në kohën $t_{i-1} + \tau_{i-1}$ dhe mbërrin në $t_i$, me kohë fluturimi të paktën 0.1 ditë. Ai llogaritet si zgjidhje e problemit të Lambert-it pa rrotullime shtesë, dhe kostoja e tij është

$$\Delta v_i = \lVert \mathbf{v}_{a_{i-1}} - \mathbf{v}_1 \rVert + \lVert \mathbf{v}_{a_i} - \mathbf{v}_2 \rVert, \tag{1}$$

ku $\mathbf{v}_1$ dhe $\mathbf{v}_2$ janë shpejtësitë e harkut të Lambert-it në nisje dhe në mbërritje. Një njësi karburanti i përgjigjet 10 km/s, dhe rezervuari mban më së shumti një njësi:

$$F_0 = 1, \qquad F_i = \min\left(1,\; F_{i-1} - \frac{\Delta v_i}{10^4} + g_i\right), \qquad F_{i-1} - \frac{\Delta v_i}{10^4} \ge 0, \tag{2}$$

ku $g_i = \min(\mu_{a_i}, \tau_i/30)$ nëse $m(a_i) = 3$ dhe $g_i = 0$ në rastet e tjera. Shpejtësia e minimit është 1/30 njësi mase në ditë. Masa e mbledhur e materialit $k$ është

$$M_k = \sum_{i \ge 1,\; m(a_i) = k} \min\left(\mu_{a_i}, \frac{\tau_i}{30}\right), \qquad k \in \{0, 1, 2\}. \tag{3}$$

Kufizimet janë $t_i \le 1827$, $0 \le \tau_i \le 60$ dhe $t_i \ge t_{i-1} + \tau_{i-1} + 0.1$. Objektivi që minimizohet është

$$f = -\min(M_0, M_1, M_2). \tag{4}$$

Meqë dritarja kohore kufizon vetëm kohët e mbërritjes, minimi i asteroidit të fundit mund të vazhdojë pas ditës 1827, prandaj ky asteroid jep gjithë masën e tij. Rregullat dhe vlerësimi zyrtar gjenden në skedarin `udp.py` të ESA-s.

Tabela 1 përmbledh të dhënat. Llojet e asteroideve janë të ndara sipas gjysmëboshtit të madh $a$: materialet 0 dhe 1 ndodhen kryesisht në zonën e brendshme, materiali 2 në zonën e jashtme, ndërsa karburanti është i shpërndarë. Kalimi ndërmjet dy zonave kushton 2–3 km/s. Asteroidet me pjerrësi orbitale të vogël kanë më shumë fqinjë të arritshëm me kosto të ulët.

*Tabela 1. Karakteristikat e të dhënave.*

| Lloji | Numri | $a$ mesatar (AU) | Asteroide me masë > 0.8 |
|---|---|---|---|
| Materiali 1 | 306 | 0.164 | 56 |
| Materiali 0 | 4192 | 0.178 | 952 |
| Karburanti (3) | 998 | 0.201 | 202 |
| Materiali 2 | 4504 | 0.224 | 982 |

## 3. Metoda

### 3.1 Kërkimi me tufë mbi koshe kohore

Kërkimi me tufë [6] e eksploron hapësirën e zgjidhjeve shkallë pas shkalle dhe në çdo shkallë ruan vetëm një numër të kufizuar gjendjesh premtuese. Këtu shkallët janë intervale kohore. Një gjendje $s$ është një zinxhir i pjesshëm: asteroidet e vizituara, kohët $t_i$ dhe $\tau_i$, karburanti $F$ dhe masat e mbledhura $c = (c_0, c_1, c_2)$. Gjendjet grupohen sipas kohës kur janë gati për nisje:

$$b(s) = \left\lfloor \frac{t + \tau + \delta}{w} \right\rfloor, \tag{5}$$

ku $t$ dhe $\tau$ janë koha e mbërritjes dhe e minimit në asteroidin e fundit, $w$ është gjerësia e koshit (`--bw`) dhe $\delta$ një zhvendosje e kufijve (`--boff`). Koshat përpunohen sipas kohës. Në secilin kosh ruhen $B$ gjendjet me vlerësim më të lartë (seksioni 3.3), pasi hiqen dublikatat (i njëjti asteroid i fundit, me mbërritje në të njëjtin interval 5-ditor). Çdo gjendje e ruajtur zgjerohet, dhe gjendjet pasardhëse vendosen në koshat e mëvonshëm. Kërkimi përfundon kur asnjë gjendje nuk mund të bëjë më transfer brenda dritares.

### 3.2 Gjenerimi i transfereve

Zgjerimi i një gjendjeje bëhet në tri faza:

1. *Përzgjedhja e kandidatëve.* Një vlerësim i përafërt i $\Delta v$, i nxjerrë nga largësia ndërmjet pozicioneve në një rrjetë kohore të parallogaritur, përzgjedh rreth 400 asteroidet më të afërta të pavizituara. Atyre u shtohen 50 kandidatë për çdo lloj, 100 nga materiali më i paktë deri në atë moment dhe, kur $F < 0.5$, 100 asteroide karburanti. Përjashtohen asteroidet me masë nën 0.30 (llojet 0 dhe 2), 0.15 (lloji 1) dhe 0.40 (karburanti).
2. *Vlerësimi i përafërt.* Për çdo kandidat provohen 2 kohë pritjeje (0 dhe 10 ditë) dhe 7 kohë fluturimi (3 deri 52 ditë) me një zgjidhës të vektorizuar të problemit të Lambert-it me variabla universale. Kombinimet që shkelin kufizimin e karburantit refuzohen; pas një transferi drejt një asteroidi materiali duhet të mbeten të paktën 0.15 njësi. Çdo kandidat vlerësohet me funksionin e seksionit 3.3 për gjendjen që do të krijonte, dhe ruhen 60 kandidatët më të mirë.
3. *Rafinimi.* Për secilin prej tyre provohen 15 kombinime rreth zgjidhjes së përafërt (pritja ±5 ditë, koha e fluturimit e shumëzuar me 0.75 deri 1.35) dhe zgjidhet kombinimi me koston më të vogël sipas ekuacionit (6).

Kostoja e një transferi në fazën e rafinimit është

$$J = \Delta t + \lambda \, \frac{\Delta v}{10^4}, \tag{6}$$

ku $\Delta t$ është koha e pritjes dhe e fluturimit, ndërsa $\lambda = 60$ ditë është vlera e një njësie karburanti. Asteroidet e materialeve minohen plotësisht ($\tau = 30\mu$), ndërsa te asteroidet e karburantit minohet derisa të mbushet rezervuari.

### 3.3 Funksioni i vlerësimit me mbushje me ujë

Për një gjendje me masa të mbledhura $c$, kohë mbërritjeje $t$, kohë minimi $\tau$ dhe karburant $F$, përkufizohen

$$R = \max(0,\, T - t - \tau), \qquad \phi = \min(F,\, \beta R), \qquad Q = \frac{R + \eta\, \phi}{\kappa}, \tag{7}$$

ku $T = 1827$. Madhësia $Q$ vlerëson sa njësi materiali mund të mblidhen ende. Parametri $\kappa = 60$ është numri i ditëve të misionit për një njësi materiali (fluturim, minim dhe furnizim me karburant), $\eta = 60$ është vlera në ditë e një njësie karburanti, ndërsa $\beta = 0.006$ e kufizon karburantin e dobishëm, sepse karburanti që mbetet në fund nuk ka vlerë. Niveli $L$ është zgjidhja e ekuacionit

$$\sum_{k=0}^{2} w_k \max(0,\, L - c_k) = Q, \qquad w = (1,\, w_1,\, 1), \tag{8}$$

pra niveli i përbashkët deri në të cilin mund të ngrihen të tre materialet nëse $Q$ shpërndahet në mënyrë optimale, si në problemin klasik të mbushjes me ujë [5]. Pesha $w_1 = 1.5$ e bën më të kushtueshëm materialin 1, i cili ka vetëm 306 asteroide. Meqë ana e majtë e ekuacionit (8) është pjesë-pjesë lineare në $L$, $L$ llogaritet drejtpërdrejt pasi renditen vlerat $c_k$. Për asteroidin e fundit, që minohet pa kufizim kohor, shtohet një bonus $b = 0.6$ te materiali ku ai e ngre më shumë nivelin:

$$V(s) = \max_{k} L(c + b\, e_k). \tag{9}$$

Gjendjet në një kosh renditen sipas $V(s) - \gamma\, \ell(s)/10^4$, ku $\ell(s)$ është mesatarja e $\Delta v$ të vlerësuar (m/s) drejt tre asteroideve më të lira të pavizituara të materialit më të paktë, ose të karburantit kur $F < 0.3$, dhe $\gamma = 0.5$.

Kur mbetet shumë kohë, $L \approx (c_0 + c_1 + c_2 + Q)/3$, prandaj një gjendje e pabalancuar nuk penalizohet nëse ka kohë ta balancojë. Afër fundit të misionit $Q \to 0$ dhe $L$ kthehet në minimumin e materialeve, plus bonusin e asteroidit të fundit. Si pasojë, kërkimi prodhon strategji me blloqe: një material mblidhet me transfere të lira brenda të njëjtës zonë orbitale, dhe balancimi bëhet më vonë. Funksioni i mëparshëm (`--wf 0`), një kombinim i peshuar i minimumit dhe i mesatares me terma për kohën dhe karburantin, e penalizonte çekuilibrin gjatë gjithë misionit.

Ky funksion u motivua nga një analizë e 96 gjendjeve të ndërmjetme, secila prej të cilave u vazhdua me kërkim me tufë deri në fund. Funksioni i mëparshëm e parashikonte dobët rezultatin përfundimtar (koeficienti i korrelacionit 0.23), ndërsa një vazhdim *greedy* 300-ditor e parashikonte më mirë (0.42). Në ditën 500, masa e materialit më të paktë kishte korrelacion nga −0.58 deri 0.00 me rezultatin përfundimtar, ndërsa masa e materialit më të madh nga +0.29 deri +0.59. Pra, balancimi i parakohshëm ishte i dëmshëm.

### 3.4 Fundi i misionit

Gjatë kërkimit ruhen dy lista me nga 20 gjendje elitare: sipas minimumit aktual të materialeve dhe sipas vlerës $\min(c_{(2)},\, c_{(1)} + b)$, ku $c_{(1)} \le c_{(2)}$ janë dy masat më të vogla. Çdo gjendjeje elitare i shtohen në mënyrë *greedy* deri në katër transfere përfundimtare, secili prej të cilëve maksimizon rritjen e minimumit. Të gjitha zgjidhjet verifikohen me `udp.fitness`, i cili i llogarit transferet me zgjidhësin e problemit të Lambert-it të bibliotekës pykep, të bazuar në algoritmin e Izzo-s [4].

### 3.5 Implementimi

Zgjidhësi është shkruar në Python me NumPy. Zgjidhësi i vektorizuar i problemit të Lambert-it përdoret në fazat e vlerësimit dhe të rafinimit, ndërsa pykep përdoret për verifikimin përfundimtar. Gjendjet e një koshi zgjerohen paralelisht me `multiprocessing`. Për parametra të dhënë, rezultati është determinist dhe nuk varet nga numri i proceseve. Skedari i rezultatit mbishkruhet vetëm kur zgjidhja e re është më e mirë, dhe shkrimi mbrohet me një skedar kyçjeje; prandaj disa procese mund të shkruajnë në të njëjtin skedar njëkohësisht.

## 4. Eksperimentet dhe rezultatet

Nëse nuk thuhet ndryshe, gjerësia e tufës është $B = 40$ dhe parametrat janë ata të Shtojcës B. Një nisje zgjat 1.5 deri 5 minuta me 2 deri 4 procese.

### 4.1 Rezultatet kryesore

Tabela 2 paraqet pesë zgjidhjet më të mira. Secila prej tyre riprodhohet saktësisht nga komanda përkatëse më poshtë; të gjitha u kontrolluan me versionin aktual të kodit.

*Tabela 2. Pesë zgjidhjet më të mira.*

| Nr. | Objektivi | Nisja | $w$ (ditë) | Transfere (materiale + karburant) | $\sum \Delta v$ (km/s) | $M_0$ / $M_1$ / $M_2$ |
|---|---|---|---|---|---|---|
| 1 | −10.8248 | 8092 | 8 | 53 (40 + 13) | 111.5 | 10.887 / 10.825 / 11.176 |
| 2 | −10.6055 | 8237 | 12 | 50 (37 + 13) | 112.4 | 10.864 / 10.732 / 10.605 |
| 3 | −10.5959 | 2578 | 8 | 51 (39 + 12) | 102.3 | 10.600 / 10.596 / 10.673 |
| 4 | −10.5751 | 2551 | 8 | 54 (40 + 14) | 110.3 | 10.826 / 10.772 / 10.575 |
| 5 | −10.5696 | 1254 | 8 | 53 (40 + 13) | 108.1 | 10.570 / 10.576 / 11.037 |

Komandat që i riprodhojnë (secila e ruan zgjidhjen në skedarin e vet; `best.json` përmban zgjidhjen nr. 1):

Zgjidhja 1, objektivi −10.8248:

```
python beam_search.py --beam 40 --start-id 8092 --bw 8 --rounds 0 --jobs 4 --out zgjidhja_8092.json
```

Zgjidhja 2, objektivi −10.6055:

```
python beam_search.py --beam 40 --start-id 8237 --rounds 0 --jobs 4 --out zgjidhja_8237.json
```

Zgjidhja 3, objektivi −10.5959:

```
python beam_search.py --beam 40 --start-id 2578 --bw 8 --rounds 0 --jobs 4 --out zgjidhja_2578.json
```

Zgjidhja 4, objektivi −10.5751:

```
python beam_search.py --beam 40 --start-id 2551 --bw 8 --rounds 0 --jobs 4 --out zgjidhja_2551.json
```

Zgjidhja 5, objektivi −10.5696:

```
python beam_search.py --beam 40 --start-id 1254 --bw 8 --rounds 0 --jobs 4 --out zgjidhja_1254.json
```

*Tabela 3. Krahasimi me rezultatet e tjera.*

| Metoda | Objektivi |
|---|---|
| Ky punim | −10.8248 |
| Rezultati më i mirë aktual në platformën e garës | −10.7 |
| SpOC 2022, vendi i parë (CS Group) [1, 3] | −10.663 |
| SpOC 2022, vendi i dytë (IIIA-CSIC) [2] | −10.103 |
| Algoritmi *greedy* bazë (`baseline.py`) | −0.6 deri −1.9 |

### 4.2 Analiza e zgjidhjes më të mirë

Tabela 4 krahason ndarjen e kohës dhe të karburantit në zgjidhjen më të mirë me dy zgjidhje të mëparshme. Zgjidhja më e mirë përdor më pak $\Delta v$ për transfer (2.10 km/s) dhe vetëm 13 ndalesa karburanti, prandaj i mbeten 987 ditë për minimin e materialeve. Materialet 0 dhe 1 mblidhen kryesisht në pjesën e parë të misionit, ndërsa materiali 2, në zonën e jashtme, në pjesën e dytë. Në zinxhirin më të mirë, 80% e asteroideve kanë gjysmëbosht të madh ndërmjet 0.173 dhe 0.208 AU (mediana 0.191 AU), dhe pjerrësia e tyre mediane është 1.64°, ndërsa pjerrësia mesatare e të gjitha asteroideve është 5.0°.

*Tabela 4. Ndarja e kohës në tri zgjidhje.*

| | Funksioni i mëparshëm (−10.1910) | Mbushje me ujë, $w_1 = 1$ (−10.2160) | Mbushje me ujë, $w = 8$ (−10.8248) |
|---|---|---|---|
| Transfere (materiale + karburant) | 54 (40 + 14) | 54 (38 + 16) | 53 (40 + 13) |
| Minim i materialeve / i karburantit (ditë) | 933 / 331 | 936 / 363 | 987 / 306 |
| Fluturim (ditë) | 580 | 536 | 560 |
| $\sum \Delta v$ (km/s), mesatarja për transfer | 119.7 (2.22) | 130.2 (2.41) | 111.5 (2.10) |
| Masa mesatare e asteroideve të materialeve | 0.777 | 0.821 | 0.822 |
| $M_0$ / $M_1$ / $M_2$ | 10.657 / 10.245 / 10.191 | 10.643 / 10.343 / 10.216 | 10.887 / 10.825 / 11.176 |
| Renditja e materialeve | e përzier | blloqe: 2 → 0 → 1 | 0 dhe 1, pastaj 2 |

### 4.3 Ndikimi i komponentëve

Meqë rezultati i një nisjeje luhatet shumë, krahasimet u bënë në çifte: e njëjta nisje me dhe pa ndryshimin përkatës.

*Tabela 5. Ndikimi i komponentëve kryesorë.*

| Ndryshimi | Testi | Rezultati |
|---|---|---|
| Mbushje me ujë ($w_1 = 1$) kundrejt funksionit të mëparshëm | nisja 5882 | −10.216 me $B = 6$, kundrejt −9.58 me $B = 6$ dhe −10.191 me $B = 250$ |
| Pesha $w_1$ | 8 nisje, $B = 8$ | $w_1 = 1$: −8.58; 1.25: −9.60; 1.5: −9.79; 1.75: −9.73; 2: −9.56; funksioni i mëparshëm: −8.54 |
| Gjerësia e tufës | 6 nisje | $B = 8$: −9.83; $B = 40$: −10.07; $B = 120$ (3 nisje): pa përmirësim të qartë |
| $\lambda = 60$ kundrejt $\lambda = 40$ | 4 nisje | −10.204 kundrejt −10.141 |
| Më shumë kandidatë (400 / 60 kundrejt 200 / 30) | 4 nisje, $B = 30$ | +0.24 mesatarisht, asnjë nisje më keq |
| Bonusi i asteroidit të fundit dhe elitat e dyfishta | 15 zinxhirë | +0.13 mesatarisht, asnjë më keq |
| Gjerësia e koshave $w = 8$ dhe $w = 16$ (në vend të 12) | 8 nisje | $w = 8$: +0.34 te nisja 8092, +0.02 te 2551, i njëjti rezultat te 3 nisje, më keq te 3 nisje; $w = 16$: pothuajse gjithmonë më keq |
| Rezerva e karburantit 0.10 (në vend të 0.15) | 4 nisje | luhatje e madhe: +0.31 te nisja 1500, −0.42 te nisja 3106 |
| Parametra të rastësishëm për çdo nisje | 53 nisje | mesatarja e njëjtë (−10.156) |

### 4.4 Ndjeshmëria ndaj ndarjes kohore

Rreth 330 nisje me $w = 12$ dhanë mesatarisht −10.15, me devijim standard 0.20. Me $w = 8$, 94 nisje dhanë mesatarisht −10.22 (më e mira −10.596), dhe 20 nisje të tjera me zhvendosje të rastësishme $\delta$ dhanë mesatarisht −10.23. Te nisja 8092, gjerësitë $w = 4, 5, 8$ japin të njëjtën zgjidhje (−10.8248), ndërsa $w = 6, 9, 12$ japin −10.5265 (me $w = 12$ dhe $B = 40$: −10.48). Të gjithë zinxhirët e kësaj nisjeje kanë të njëjtat 13 transfere të para, deri në ditën 431, dhe ndahen pas saj. Rezultati varet pra nga kufijtë e koshave, të cilët përcaktojnë se cilat gjendje konkurrojnë me njëra-tjetrën, dhe jo nga gjerësia e tufës. Zhvendosja $\delta$ ofron kështu një mënyrë të lirë për të përftuar zgjidhje të ndryshme nga e njëjta nisje.

### 4.5 Metoda që nuk dhanë përmirësim

*Tabela 6. Metodat e kërkimit lokal dhe variantet e tjera.*

| Metoda | Rezultati |
|---|---|
| Rindërtim i segmentit ndërmjet dy ndalesave të karburantit me kërkim me tufë | 1 përmirësim (nisja 2551: −10.5534 → −10.5751); asnjë te 6 zinxhirë të tjerë dhe te zinxhiri −10.8248 (25 segmente) |
| Bashkim zinxhirësh: fillimi i njërit, një segment i ri dhe fundi i tjetrit | asnjë përmirësim në 122 kandidatë |
| Rinisje e kërkimit nga pika të ndërmjetme të zinxhirit më të mirë | me parametrat bazë riprodhohet −10.8248; me parametra të ndryshuar −10.12 deri −10.75 |
| Kufizim i numrit të pasardhësve të një gjendjeje në një kosh (`--pcap 3`) | −10.12 (4 nisje) kundrejt −10.29 pa kufizim (6 nisje) |
| Vlerësim me vazhdim *greedy* 300-ditor (me funksionin e mëparshëm) | +0.51 me të njëjtën gjerësi tufe; me të njëjtën kohë llogaritjeje, tufa e zakonshme me $B = 150$ është 0.37 më e mirë |
| Ri-optimizim i kohëve për një varg të fiksuar asteroidesh (programim dinamik) | rreth 5 ditë fitim; zinxhiri kufizohet nga karburanti |
| Vetëm asteroide më të rënda (masa minimale 0.5) | më keq në 3 nga 3 zinxhirë |

## 5. Diskutim

Komponenti vendimtar i metodës është funksioni i vlerësimit me mbushje me ujë: me të njëjtën gjerësi tufe ai e përmirëson mesataren me më shumë se një njësi (Tabela 5), dhe me $B = 6$ jep rezultat më të mirë se funksioni i mëparshëm me $B = 250$. Përmirësimet e mëvonshme erdhën nga rregullimi i peshës $w_1$, i vlerës $\lambda$ dhe i gjerësisë së koshave.

Rezultatet e nisjeve të ndryshme kanë devijim standard rreth 0.20. Kjo ndryshueshmëri vjen kryesisht nga vendimet e hershme dhe nga kufijtë e koshave kohore. Për këtë arsye, strategjia më efikase është numri i madh i nisjeve dhe jo zgjerimi i tufës. Zgjidhja −10.8248 duket një optimum lokal i fortë për këtë metodë: as rindërtimi i segmenteve, as rinisjet dhe as bashkimi i zinxhirëve nuk e përmirësuan.

Metoda ka disa kufizime. Funksioni i vlerësimit është heuristik dhe nuk jep garanci optimaliteti, ndërsa kohët e pritjes dhe të fluturimit zgjidhen nga rrjeta diskrete. Edhe zgjidhja më e mirë nuk është plotësisht e balancuar: materiali 2 e tejkalon minimumin me 0.35 njësi, dhe një shpërndarje e barabartë e së njëjtës masë totale do të jepte rreth −10.96. Drejtime të mundshme për punë të mëtejshme janë një funksion vlerësimi i mësuar nga të dhënat e kërkimit, zgjedhja adaptive e kufijve të koshave dhe një optimizim i saktë i pjesës përfundimtare të misionit.

## 6. Përfundime

Në këtë punim u paraqit një kërkim me tufë mbi koshe kohore për problemin «Mine the Belt», me gjenerim transferesh në tri faza dhe me një funksion vlerësimi të bazuar në mbushjen me ujë. Zgjidhja më e mirë arrin −10.8248, më mirë se rezultati fitues i SpOC 2022 (−10.663) dhe se rezultati më i mirë aktual në platformë (−10.7). Eksperimentet treguan se funksioni i vlerësimit është komponenti më i rëndësishëm i metodës dhe se, për shkak të ndjeshmërisë ndaj ndarjes kohore, numri i nisjeve ka më shumë ndikim se gjerësia e tufës.

## Shtojca A. Struktura e projektit dhe përdorimi

*Tabela A1. Skedarët e projektit.*

| Skedari | Përmbajtja |
|---|---|
| `beam_search.py` | Zgjidhësi (kërkimi me tufë). |
| `udp.py` | Përkufizimi zyrtar i problemit nga ESA (funksioni i vlerësimit dhe rregullat). Nuk duhet ndryshuar. |
| `data/spoc/mining/candidates.txt` | Të dhënat e asteroideve. |
| `make_submission.py` | Kthen `best.json` në skedarin për platformë, `submission_upload.json`. |
| `best.json` | Zgjidhja më e mirë (−10.8248). |
| `submission_upload.json` | Skedari që dorëzohet në platformë. |
| `test_local.py` | Kontroll i shpejtë i instalimit (`udp.py`, pykep dhe të dhënat). |
| `baseline.py` | Algoritmi *greedy* bazë, i ruajtur për krahasim. |

Kërkesat janë Python 3.8 ose më i ri, NumPy dhe pykep (`conda install -c conda-forge pykep`). Komandat ekzekutohen në folderin e projektit, sepse `udp.py` i lexon të dhënat nga rruga relative `data/spoc/mining/candidates.txt`. Kontrolli i instalimit:

```
python test_local.py
```

Kërkim me shumë nisje (startet zgjidhen me radhë nga materialet 0, 1 dhe 2):

```
python beam_search.py --beam 40 --starts 150 --stratified --seed 51 --jobs 4 --rounds 0 --bw 8 --out best.json
```

E njëjta seri nisjesh me kufij të tjerë koshash jep zinxhirë të tjerë (seksioni 4.4):

```
python beam_search.py --beam 40 --starts 150 --stratified --seed 51 --jobs 4 --rounds 0 --bw 8 --boff 4 --out best.json
```

Përmirësimi i një zgjidhjeje ekzistuese: çdo raund e rinis kërkimin nga një pikë e rastësishme e zinxhirit (30–90% e gjatësisë së tij), me parametra pak të ndryshuar, dhe e pranon rezultatin vetëm nëse është më i mirë:

```
python beam_search.py --resume best.json --rbeam 40 --cut-lo 0.3 --cut-hi 0.9 --rounds 60 --jobs 4 --out best.json
```

Përgatitja e skedarit për platformë:

```
python make_submission.py
```

Skedari i dhënë me `--out` ndryshohet vetëm kur gjendet zgjidhje më e mirë, prandaj disa procese mund të punojnë njëkohësisht me të njëjtin skedar. Ekzekutimi mund të ndërpritet në çdo kohë me Ctrl+C; çdo përmirësim ruhet menjëherë. Çdo proces përdor rreth 0.5 GB RAM.

## Shtojca B. Parametrat

*Tabela B1. Parametrat kryesorë të `beam_search.py`.*

| Parametri | Vlera e paracaktuar | Kuptimi |
|---|---|---|
| `--beam` | 6 | Gjerësia e tufës $B$ (në eksperimente: 40) |
| `--starts`, `--start-id`, `--stratified`, `--seed` | 1, –, –, 0 | Numri i nisjeve, nisja e caktuar, nisje me radhë sipas materialit, fara e rastësisë |
| `--jobs` | 4 | Numri i proceseve paralele |
| `--bw` | 12 | Gjerësia e koshit kohor $w$ (ditë); në eksperimente zakonisht 8 |
| `--boff` | 0 | Zhvendosja e kufijve të koshave $\delta$ (ditë, nga 0 deri $w$) |
| `--wf` | 1 | 1: mbushje me ujë; 0: funksioni i mëparshëm |
| `--kappa`, `--eta` | 60, 60 | $\kappa$ dhe $\eta$ në ekuacionin (7) |
| `--burn` | 0.006 | $\beta$ në ekuacionin (7) |
| `--w1` | 1.5 | Pesha e materialit 1 në ekuacionin (8) |
| `--fbonus` | 0.6 | Bonusi $b$ i asteroidit të fundit, ekuacioni (9) |
| `--gamma` | 0.5 | Pesha $\gamma$ e vlerësimit të transfereve të ardhshme |
| `--lam` | 60 | $\lambda$ në ekuacionin (6) |
| `--reserve` | 0.15 | Karburanti minimal pas një transferi drejt një materiali |
| `--screen`, `--screen-pm`, `--topm` | 400, 50, 60 | Numri i kandidatëve në fazat e zgjerimit |
| `--pcap` | 0 | Numri maksimal i pasardhësve të një gjendjeje në një kosh (0: pa kufi) |
| `--rounds`, `--rbeam`, `--cut-lo`, `--cut-hi` | 3, 0, 0.3, 0.9 | Raundet e përmirësimit, gjerësia e tyre (0: $2B$) dhe pika e rinisjes |
| `--resume`, `--out`, `--hours` | –, `best.json`, 0 | Zgjidhja nga e cila vazhdohet, skedari i rezultatit, kufiri kohor |

Lista e plotë e parametrave: `python beam_search.py --help`.

## Referencat

1. ESA Advanced Concepts Team. *SpOC – Belt Mining*. Prezantim në workshop-in SpOC, 2022. https://indico.esa.int/event/426/contributions/7129/attachments/4736/7224/SpOC%20-%20Belt%20Mining.pdf
2. Alien Colony Optimizers (IIIA-CSIC). *Mine the Belt*. Prezantim në workshop-in SpOC, 2022. https://indico.esa.int/event/426/contributions/7125/attachments/4729/7217/AlienColonyOptimizers_Mine_the_Belt.pdf
3. ESA Advanced Concepts Team. *SpOC 2022 winners announcement*, 4 korrik 2022. https://www.esa.int/gsp/ACT/news/2022-07-04-SpOC-winners-announcement/
4. D. Izzo. Revisiting Lambert's problem. *Celestial Mechanics and Dynamical Astronomy*, 121(1):1–15, 2015.
5. T. M. Cover, J. A. Thomas. *Elements of Information Theory*, 2nd ed. Wiley, 2006.
6. B. T. Lowerre. *The HARPY Speech Recognition System*. Disertacion doktorature, Carnegie Mellon University, 1976.

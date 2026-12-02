# Mine the Belt – Beam Search (ESA SpOC)

Zgjidhje për problemin **"Mine the Belt"** të ESA-s (Space Optimisation Competition, SpOC 2022): një anije duhet të minojë sa më shumë nga **tre materiale** në një brez me 10 000 asteroide, brenda 1827 ditëve, dhe rezultati është materiali që ka **më pak** masë.

Autori: **Erion Meshi**

---

## Rezultati

| | Objektivi |
|---|---|
| **Zgjidhja më e mirë e këtij projekti** (`best.json`: starti 8240, beam 40, parazgjedhjet) | **−10.5313** |
| Starti 1500, beam 120 (parazgjedhjet) | −10.4747 |
| Starti 1500, beam 40, `--reserve 0.10 --lam 40` | −10.4664 |
| Starti 1500, beam 40, `--lam 60` | −10.4588 |
| Starti 4542, beam 40, `--lam 60` | −10.3148 |
| Starti 6771, beam 120 | −10.2705 |
| Key "mbushje me ujë", starti 4542, beam 40 (+ 10 raunde: −10.2563) | −10.2338 |
| Key "mbushje me ujë" me `w1 1`, starti 5882, beam 6 | −10.2160 |
| Key-i i vjetër, starti 5882, beam 250 | −10.1910 |
| SpOC 2022, vendi i 1-rë (CS Group) | −10.663 |
| SpOC 2022, vendi i 2-të (IIIA-CSIC) | −10.103 |
| Lideri aktual në platformë | −10.7 |

Objektivi është `−min(masa e materialit 0, 1, 2)`; **sa më negativ, aq më mirë**. Zgjidhja −10.5313 do të kishte dalë e dyta në garën zyrtare të vitit 2022, 0.13 pas fituesit.

---

## Problemi shkurt

- **10 000 asteroide** rreth yllit TRAPPIST-1. Çdo asteroid ka një masë (≤ 1) dhe një lloj: material **0**, **1**, **2** ose **karburant (3)**.
- Anija fillon te një asteroid i zgjedhur lirisht, në kohën 0, me rezervuarin plot (1 njësi karburanti).
- Lëvizja nga një asteroid te tjetri bëhet me **transfer Lambert** (pa rrotullime shtesë). Kostoja është ΔV: **1 njësi karburanti = 10 km/s**.
- Në çdo asteroid anija minon me shpejtësi **1/30 masë në ditë**, pra një asteroid me masë 1 minohet plotësisht për 30 ditë. Koha në asteroid (minim + pritje) është **≤ 60 ditë**.
- Te asteroidet e karburantit, masa e minuar shkon në rezervuar (maksimumi 1).
- Çdo asteroid vizitohet **vetëm një herë**. Asteroidi i nisjes **nuk minohet**.
- Mbërritja te çdo asteroid duhet të jetë **≤ dita 1827**. Minimi i asteroidit të fundit **lejohet të vazhdojë pas ditës 1827**, pra është falas.
- Rregullat zyrtare dhe vlerësimi janë te `udp.py` (skedari i ESA-s).

### Çfarë mësuam për të dhënat

Materialet janë të ndara sipas largësisë nga ylli (gjysmëboshti i madh *a*):

| Lloji | Numri | *a* mesatare | Asteroide me masë > 0.8 |
|---|---|---|---|
| Materiali 1 (i rrallë) | 306 | 0.164 AU | 56 |
| Materiali 0 | 4192 | 0.178 AU | 952 |
| Karburanti (3) | 998 | 0.201 AU (i shpërndarë) | 202 |
| Materiali 2 | 4504 | 0.224 AU | 982 |

- Kalimi nga zona e brendshme (materialet 0/1) në atë të jashtme (materiali 2) kushton 2–3 km/s. Zgjidhjet e mira qëndrojnë kryesisht aty ku mbivendosen zonat: te zinxhiri më i mirë, 80% e asteroideve kanë *a* midis 0.159 dhe 0.212 AU (mediana 0.195).
- Asteroidet me **pjerrësi orbitale të vogël** kanë shumë më tepër fqinjë të lirë për transfer. Zinxhiri më i mirë ka pjerrësi mediane 1.67°, kundrejt 5° mesatarisht.
- Nuk ka "familje" asteroidesh me orbita pothuajse identike; shpërndarja e fqinjëve është si e rastësishme.

### Ku shkon koha te zgjidhjet më të mira

| | Key i vjetër (−10.1910) | "Mbushje me ujë", `w1 1` (−10.2160) | "Mbushje me ujë", `w1 1.5`, `lam 60` (−10.5313) |
|---|---|---|---|
| Hope (material + karburant) | 54 (40 + 14) | 54 (38 + 16) | 51 (39 + 12) |
| Minim materialesh / karburanti | 933 / 331 ditë | 936 / 363 ditë | 957 / 289 ditë |
| Fluturim | 580 ditë | 536 ditë | 573 ditë |
| ΔV gjithsej (mesatarisht për hop) | 119.7 km/s (2.22) | 130.2 km/s (2.41) | 104.8 km/s (2.05) |
| Masa mesatare e asteroideve të materialit | 0.777 | 0.821 | 0.818 |
| Masat përfundimtare (0 / 1 / 2) | 10.657 / 10.245 / 10.191 | 10.643 / 10.343 / 10.216 | 10.546 / 10.531 / 10.810 |
| Renditja e materialeve | e përzier gjatë gjithë misionit | **blloqe**: 2 → 0 → 1 | 0 dhe 1 bashkë, pastaj 2 |

Zinxhirët e rinj mbledhin materialet në blloqe: një material pas tjetrit, me ndalesa karburanti në mes. Zinxhiri më i mirë (−10.5313) përdor shumë më pak ΔV (2.05 km/s për hop) dhe vetëm 12 ndalesa karburanti, ndaj i mbeten 957 ditë për minim materialesh. Me `w1 1.5` materiali 1 (i rrallë) mblidhet herët, kur ka ende shumë kohë, dhe materiali 2 (zona e jashtme) në fund.

---

## Struktura e projektit

| Skedari | Çfarë bën |
|---|---|
| `beam_search.py` | **Zgjidhësi kryesor** (beam search). Gjeneron zgjidhje dhe i ruan te `best.json`. |
| `make_submission.py` | Kthen `best.json` në `submission_upload.json`, skedarin që ngarkohet në platformë. |
| `udp.py` | Përkufizimi zyrtar i problemit nga ESA (fitness, rregullat). **Mos e ndrysho.** |
| `test_local.py` | Kontroll i shpejtë që `udp.py`, pykep dhe të dhënat funksionojnë. |
| `baseline.py` | Qasja e parë, një algoritëm i thjeshtë *greedy*. Jep vetëm −0.6 deri −1.9; mbahet për krahasim. |
| `best.json` | Zgjidhja më e mirë deri tani (vektori i vendimeve). |
| `submission_upload.json` | Skedari për ngarkim (rigjenerohet me `make_submission.py`). |
| `data/spoc/mining/candidates.txt` | Të dhënat e asteroideve. |
| `Testimet/` | Rezultate të vjetra (`s*.json`, `t*.json`, `u*.json`), `beam_search_vjeter.py` (versioni para ndryshimit të fundit) dhe `beam_rollout.py` (beam eksperimental me rollout, shih më poshtë). |

---

## Instalimi

- **Python 3.8** ose më i ri
- **numpy**
- **pykep**: `conda install -c conda-forge pykep` (me pip zakonisht nuk instalohet)

Të gjitha komandat ekzekutohen **brenda folderit të projektit**, sepse `udp.py` i lexon të dhënat nga rruga relative `data/spoc/mining/candidates.txt`.

Kontrolli i parë:

```
python test_local.py
```

---

## Përdorimi

### 1. Starte të reja (mënyra kryesore)

```
python beam_search.py --beam 40 --starts 30 --stratified --seed 31 --jobs 4 --rounds 0 --out best.json
```

Me key-n "mbushje me ujë" mjafton një beam i vogël: në 6 starte, beam 8 jep mesatarisht −9.83 dhe beam 40 −10.07, ndërsa beam 120 nuk sjell më shumë. Key-i i vjetër donte beam 150–250. Prandaj koha shpenzohet më mirë te **shumë starte** me `--beam 40`: një start zgjat rreth 1–2 minuta.

Me dy dritare njëkohësisht (fara të ndryshme, njëra me `--reserve 0.10`) provohen më shumë variante; të dyja shkruajnë pa rrezik në të njëjtin `best.json`:

```
python beam_search.py --beam 40 --starts 30 --stratified --seed 51 --jobs 4 --rounds 0 --out best.json
```

```
python beam_search.py --beam 40 --starts 30 --stratified --seed 52 --jobs 4 --rounds 0 --reserve 0.10 --out best.json
```

### 2. Një start i caktuar

```
python beam_search.py --beam 40 --start-id 8240 --rounds 0 --jobs 4 --out best.json
```

Kjo rikrijon −10.5313 me parazgjedhjet (u kontrollua: i njëjti rezultat, deri në shifrën e fundit, në dy kompjutera).

Raundi 0 është **determinist**: i njëjti start me të njëjtat parametra jep gjithmonë të njëjtin rezultat.

### 3. Përmirësim i një zgjidhjeje ekzistuese

```
python beam_search.py --resume best.json --rbeam 40 --cut-lo 0.3 --cut-hi 0.9 --rounds 60 --jobs 4 --out best.json
```

Çdo raund merr një pikë të rastësishme të zinxhirit (30–90% e tij) dhe e rindërton pjesën pas saj me beam 40 dhe parametra pak të ndryshuar. Te starti 4542: −10.2338 → −10.2563 pas 10 raundeve.

### 4. Skedari për platformë

```
python make_submission.py
```

Pa argumente lexon `best.json` dhe shkruan `submission_upload.json`. Me `--in`, `--out` dhe `--name` mund të ndryshohen.

### Shënime

- `--out best.json` **ndryshohet vetëm kur gjendet zgjidhje më e mirë** se ajo që ka skedari. Ndaj disa dritare mund të shkruajnë në të njëjtin skedar njëkohësisht pa rrezik.
- Vrapimi mund të ndalet me **Ctrl+C** në çdo kohë; çdo përmirësim ruhet menjëherë.
- Çdo proces (`--jobs`) përdor rreth **0.5 GB RAM**.

---

## Si funksionon algoritmi

**Gjendja** është një zinxhir i pjesshëm: asteroidet e vizituara, kohët e mbërritjes dhe të minimit, karburanti dhe masat e mbledhura.

1. **Koshat kohorë.** Gjendjet grupohen sipas kohës kur janë gati për nisje (`--bw 12` ditë). Në çdo kosh mbahen vetëm **B** gjendjet më të mira (`--beam`), pa dublikata (i njëjti asteroid në kohë të afërt).
2. **Zgjerimi i një gjendjeje** (hopet e mundshme) bëhet në tri faza:
   - `candidates`: vlerësim shumë i shpejtë i ΔV nga distanca e pozicioneve (`pos_proxy`) zgjedh ~400 asteroide;
   - `screen`: Lambert i vektorizuar për shumë kombinime (pritje, kohë fluturimi) njëkohësisht; mbahen 60 më të mirët;
   - `refine`: kërkim më i imët i (pritje, kohë fluturimi), duke minimizuar `ditë + lam × karburant`.
   Asteroidet e materialeve minohen plotësisht (30 × masa ditë); te karburanti mbushet rezervuari.
3. **Vlera e një gjendjeje (`key`), "mbushja me ujë" (`--wf 1`, parazgjedhje).** Pyetja është: *në çfarë niveli mund t'i çojmë të tria materialet në fund?*
   - Koha që mbetet dhe karburanti kthehen në sa njësi materiali mund të mblidhen ende:
     `Q = (ditët e mbetura + eta × karburanti) / kappa`.
   - Niveli `L` gjendet si ujë që mbush enë me funde në lartësi të ndryshme: `Σ w_m · max(0, L − c_m) = Q`, ku `c_m` janë masat e mbledhura dhe `w_1` (materiali 1, i rrallë) mund të jetë > 1.
   - Asteroidi i fundit (minim falas pas ditës 1827) i shton `fbonus` materialit ku e ngre më shumë nivelin.
   - `key = L`, dhe para zgjedhjes korrigjohet me `− gamma·lookahead` (sa të lirë janë hopet e ardhshme).

   Pse funksionon: kur ka ende shumë kohë, `L` ≈ (shuma e materialeve + Q) / 3, pra një gjendje e pabalancuar **nuk dënohet** nëse ka kohë ta balancojë. Anija mbledh një material në bllok (hope brenda të njëjtit brez orbital) dhe balancon vonë. Afër fundit `L` kthehet vetvetiu në minimumin (plus asteroidin e fundit falas). Key-i i vjetër (`--wf 0`: `α(t)·min + (1 − α(t))·mesatarja − lt·koha + lf·karburanti`) e dënonte çdo çekuilibër me një peshë arbitrare α(t).
4. **Fundi i misionit (`fbonus`).** Minimi i asteroidit të fundit është falas, prandaj elitat renditen edhe sipas `min(c₂, c₁ + fbonus)`, ku c₁ ≤ c₂ janë dy masat më të vogla: një material mund të mbetet pak mbrapa, sepse e plotëson asteroidi i fundit.
5. **Elitat dhe finalja.** Ruhen dy lista elitash: sipas minimumit aktual dhe sipas minimumit pas një asteroidi të fundit falas. Për to `finale()` shton deri në 4 hope të fundit. Çdo zgjidhje kontrollohet me `udp.fitness`.
6. **Raundet.** Nga zinxhiri më i mirë merret një pikë e rastësishme (`--cut-lo`…`--cut-hi`) dhe beam-i rinis që andej me parametra pak të ndryshuar. Zgjidhja pranohet vetëm nëse përmirësohet.

---

## Parametrat kryesorë

| Flamuri | Parazgjedhja | Kuptimi |
|---|---|---|
| `--beam` | 6 | Gjerësia e beam-it në raundin 0 (me key-n e ri: 40) |
| `--starts` | 1 | Sa starte të reja |
| `--start-id` | – | Asteroidi i nisjes (përndryshe i rastësishëm) |
| `--stratified` | – | Startet nga materialet 0, 1, 2 me radhë |
| `--seed` | 0 | Fara e rastësisë (startet, raundet) |
| `--jobs` | 4 | Procese paralele |
| `--rounds` | 3 | Sa raunde përmirësimi |
| `--rbeam` | 0 (= 2 × beam) | Beam-i i raundeve |
| `--cut-lo`, `--cut-hi` | 0.3, 0.9 | Ku priten raundet (pjesa e zinxhirit) |
| `--resume` | – | Vazhdo nga një zgjidhje `.json` (vetëm raunde) |
| `--hours` | 0 | Mos nis raunde të reja pas kaq orësh (0 = pa kufi) |
| `--out` | `best.json` | Ku ruhet zgjidhja (vetëm nëse është më e mirë) |
| `--wf` | 1 | 1 = key "mbushje me ujë"; 0 = key-i i vjetër |
| `--kappa` | 60 | [wf] Ditë misioni për 1 njësi materiali (fluturim + minim + karburant) |
| `--eta` | 60 | [wf] Ditë ekuivalente për 1 njësi karburanti |
| `--w1` | 1.5 | [wf] Sa më e shtrenjtë është një njësi e materialit 1 (i rrallë) |
| `--gamma` | 0.5 | Pesha e lookahead-it |
| `--fbonus` | 0.6 | Masa e pritur nga asteroidi i fundit falas |
| `--screen`, `--topm`, `--screen-pm` | 400, 60, 50 | Sa kandidatë vlerësohen për çdo hop |
| `--lam` | 60 | Këmbimi ditë ↔ karburant në rafinimin e (pritje, kohë fluturimi); 60 = si `eta` |
| `--lt`, `--lf`, `--alpha`, `--alpha-pow`, `--fhorizon` | 0.004, 0.3, 0.1, 3, 250 | Vetëm për key-n e vjetër (`--wf 0`) |
| `--reserve` | 0.15 | Karburanti minimal pas një hopi drejt materiali |

Të gjitha flamujt: `python beam_search.py --help`.

---

## Çfarë u provua

Testet janë bërë në çift (i njëjti start ose zinxhir, me dhe pa ndryshimin), sepse rezultati i një starti luhatet shumë (±0.3 ose më shumë).

| Ideja | Rezultati | Në kod? |
|---|---|---|
| **Key "mbushje me ujë"** (`--wf 1`) | starti 5882: −10.216 me beam 6 (key-i i vjetër: −9.58 me beam 6, −10.191 me beam 250) | **Po** (parazgjedhje) |
| Gjerësia me key-n e ri (`w1 1.5`) | 6 starte: beam 8 mesatarisht −9.83, beam 40 −10.07. Beam 120 në 3 starte: −10.231 / −9.929 / **−10.270** kundrejt −10.234 / −10.161 / −10.101 me beam 40, pra pa fitim të qartë | `--beam 40` |
| `--lam 60` (rafinimi e çmon karburantin si key-i) | 4 starte, beam 40: mesatarisht −10.204 kundrejt −10.141 me `lam 40`; −10.315 te starti 4542 | **Po** (parazgjedhje) |
| `--reserve 0.10` (në vend të 0.15) | 4 starte: −10.466 te starti 1500 (+0.31), por −9.651 te starti 3106 (−0.42); mesatarisht −10.105. Luhatje e madhe, i dobishëm si variant në një dritare më vete | Si opsion |
| Më shumë kandidatë (`screen 600`, `topm 90`) | pothuajse i njëjti rezultat (−10.146 kundrejt −10.141), 20% më i ngadaltë | Jo |
| Rrjetë më e imët e kohëve të fluturimit | −10.064 kundrejt −10.141 | Jo |
| Raundet me key-n e ri (`--rbeam 40`) | zinxhiri −10.2338 (starti 4542) → −10.2563 pas 10 raundeve; por 40 raunde mbi −10.2705 (starti 6771) dhe 25 mbi −10.4664 (starti 1500) nuk gjetën asgjë | Po, por fitimi është i vogël |
| Starti 8240 (beam 40) me parametra të ndryshëm | parazgjedhjet −10.531; `lam 40` −10.241; `reserve 0.10` −10.452; `reserve 0.10` + `lam 40` −10.000 | – |
| Starte të rastësishme (beam 40, key-i i ri) | 30 starte: mesatarisht −10.17, maksimumi −10.31; 20 starte "si 1500" (materiali 1, pjerrësi > 8°): mesatarisht −10.16, maksimumi −10.41. Çdo start jep afërsisht −10.16 ± 0.15, pra rezultati më i mirë vjen nga shumë starte | – |
| 16 kombinime parametrash te starti 1500 | nga −9.82 deri −10.46; asnjë mbi −10.4664 | – |
| Beam 120 te starti 1500 (`reserve 0.10`, `lam 40`) | −10.368, më keq se beam 40 (−10.466) | Jo |
| Pesha e materialit 1 `w1` (8 starte, beam 8) | mesatarisht: `w1 1` −8.58, `w1 1.25` −9.60, **`w1 1.5` −9.79**, `w1 1.75` −9.73, `w1 2` −9.56; key-i i vjetër −8.54. Me `w1 1.5` starti më i keq jep −9.48, me key-n e vjetër −7.99 | **Po** (`w1 = 1.5`) |
| Parametrat e tjerë rreth `w1 1.5` (8 starte, beam 8) | `kappa 66` −9.72, `kappa 70` −9.76, `gamma 0` −9.67, `fbonus 0.8` −9.74, `w1 1.75` + `kappa 70` −9.43; asnjë më mirë se parazgjedhja (−9.79) | Jo |
| `kappa` 50 / 72 dhe `eta` 40 / 90 (me `w1 1`) | −7.82 / −9.37 dhe −8.42 / −8.39 (kundrejt −8.58) | Jo |
| Më shumë kandidatë për hop (400 / 60 në vend të 200 / 30) | +0.24 mesatarisht (beam 30, 4 starte), asnjë start më keq | **Po** (parazgjedhje) |
| Asteroidi i fundit falas (`fbonus`, elitat e dyfishta) | +0.13 mesatarisht në 15 zinxhirë, asnjë më keq; te starti 5882 i njëjti rezultat | **Po** |
| Beam shumë i gjerë (1200) | vetëm −9.77, beam më i gjerë sjell pak | Jo |
| Kufi diversiteti në beam | mesatarisht pak më keq | Jo |
| Parametra të rastësishëm për çdo start | −0.27 mesatarisht | Jo |
| Kërkim lokal "splice" (segment i ri i bashkuar me bishtin e vjetër) | 0 përmirësime; dështon gjithmonë nga karburanti | Jo |
| Vetëm asteroide më të rënda (`mmin 0.5`) | më keq në 3/3 zinxhirë | Jo |
| Vlerë tjetër e karburantit (`lam 55`) | mesatarisht −0.11 | Jo |
| Ri-optimizimi i kohëve të një zinxhiri të fiksuar (programim dinamik mbi kohët) | fiton vetëm ~5 ditë: zinxhiri kufizohet nga karburanti, jo nga koha | Jo |
| Plan me zona i imponuar me dorë (një zonë materiali pas tjetrës) | nuk u provua veçmas; key-i "mbushje me ujë" i krijon vetë blloqet kur ia vlen | – |
| **Beam i ri me rollout** (`Testimet/beam_rollout.py`): çdo gjendje gjykohet duke e vazhduar 300 ditë me greedy | me të njëjtën gjerësi +0.51 (3/3 starte); me të njëjtën **kohë** beam-i i zakonshëm 150 del 0.37 më mirë; te starti 5882: −9.384 kundrejt −10.191 | Jo (eksperimental) |
| Beam 1000 te starti 5882 | −10.145, më keq se beam 250 (−10.191) dhe 5.6 herë më i ngadaltë | Jo |
| "Specializim" i hershëm në `key` me një bonus të thjeshtë (para key-t "mbushje me ujë") | −6.7 kundrejt −9.3 | Jo |

**Analiza e parashikimit.** Për 96 gjendje në mes të misionit u mat rezultati përfundimtar i vërtetë (duke e vazhduar secilën me beam deri në fund). Formula `key` e vjetër e parashikon dobët (korrelacioni +0.23), një rollout 300-ditor më mirë (+0.42). Megjithatë, kur rollout-i futet në beam, koha e tij shpenzohet më mirë duke e bërë beam-in më të gjerë. E njëjta analizë tregoi se te dita 500 gjendjet **më të balancuara** përfundonin **më keq**: korrelacioni i materialit më të paket me rezultatin ishte −0.58 deri 0.00, ndërsa i materialit më të madh +0.29 deri +0.59. Kjo çoi te key-i "mbushje me ujë", i cili nuk e dënon çekuilibrin kur ka kohë për ta rregulluar.

**Përfundimi:** ndryshimi më i madh erdhi nga **key-i "mbushje me ujë"**. Me beam 8, mesatarja e 8 starteve u ngrit nga −8.54 (key-i i vjetër) në −9.79, dhe me beam 40–120 u gjetën −10.234 dhe −10.270, më mirë se gjithçka me key-n e vjetër (−10.191 me beam 250). Me key-n e vjetër gjerësia ndihmonte deri rreth 150–250 (starti 7000: −8.46 me beam 20, −9.90 me beam 150) dhe raundet ngecnin shpejt; me key-n e ri mjafton beam 40, dhe raundet përsëri gjejnë përmirësime. Pas kësaj, dy rregullime të vogla e çuan rezultatin më tej: `--lam 60` (−10.315 te starti 4542) dhe `--reserve 0.10` (**−10.466** te starti 1500). Me key-n e ri, startet e reja në kompjuterin e autorit dhanë **−10.5313** (starti 8240). Mënyra më efikase tani: **shumë starte me `--beam 40`** (në dy dritare me variante të ndryshme). Lideri (−10.7) është rreth 0.17 larg.

---

## Burimet

- [SpOC – Mine the Belt, prezantimi dhe rezultatet zyrtare (ESA, 2022)](https://indico.esa.int/event/426/contributions/7129/attachments/4736/7224/SpOC%20-%20Belt%20Mining.pdf)
- [IIIA-CSIC – metoda e vendit të 2-të](https://indico.esa.int/event/426/contributions/7125/attachments/4729/7217/AlienColonyOptimizers_Mine_the_Belt.pdf)
- [Programi i workshop-it SpOC 2022](https://indico.esa.int/event/426/timetable/)
- [Shpallja e fituesve të SpOC 2022](https://www.esa.int/gsp/ACT/news/2022-07-04-SpOC-winners-announcement/)

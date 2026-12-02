# OptoFEA — 2B optoelektronik sonlu eleman simülatörü

Tarayıcıda çalışan bir arayüzle 2 boyutlu yarıiletken / optoelektronik aygıt modelleme aracı.
Bölgeleri elle çizersiniz, malzeme ve katkı (doping) profillerini atarsınız, elektrot ve sınır
koşullarını verirsiniz; program ışık yayılımını, ışık ve gerilim altındaki elektriksel davranışı ve
ısı dağılımını sonlu elemanlar yöntemiyle hesaplar.

Malzeme katsayıları elle girilmek zorunda değildir: her malzeme için **k-uzayında yoğun madde alan
teorisi** (Green fonksiyonları, öz-enerjiler, Kubo bağıntısı) mobiliteyi, Seebeck katsayısını, bant
aralığını, bant daralmasını, ısıl iletkenliği ve ısı kapasitesini sıcaklık ve katkıya bağlı olarak
hesaplar. **r-uzayındaki** makroskobik denklemler (Poisson, süreklilik, ısı denklemi, optik) bu
tabloları yerel T(r), N(r) ile kullanır; ısıl çözüm sıcaklık haritasını günceller ve iki taraf
yakınsayana dek birbirini besler.

## Ekran görüntüleri

**k-uzayı analizi (Si, N = 10¹⁹ cm⁻³):** bant yapısı, etkileşimli durum yoğunluğu, mekanizma başına
saçılma hızları, spektral fonksiyon A(k,ε), μ(T), Caughey–Thomas karşılaştırmalı μ(N), S(T), κ_L(T), Eg(T).

![k-uzayı analizi](docs/img/kuzayi_analizi.png)

**Elektro-ısıl öz-uyum (SOI üzerinde n-Si direnç, 5 V):** sıcaklık haritası; altta öz-uyumlu ve
izotermal I-V eğrileri.

![SOI öz-ısınma](docs/img/soi_oz_isinma.png)

**Si MSM fotodedektör:** optik üretim hızı (log ölçek) ve akım vektörleri; aydınlık/karanlık I-V.

![MSM fotodedektör](docs/img/msm_fotodedektor.png)

**AlGaAs/GaAs çift heteroyapı LED:** aktif katmanda ışınımsal rekombinasyon; elektrik, ısıl ve
k↔r döngüsü özet kartları.

![AlGaAs/GaAs LED](docs/img/algaas_led.png)

## Kurulum ve çalıştırma

Gereken: Python 3.10+.

```powershell
cd OptoFEA
python -m pip install -r requirements.txt
python app.py
```

Tarayıcı kendiliğinden `http://127.0.0.1:8765` adresini açar. Windows'ta `start.bat` dosyasına çift
tıklamak da yeterlidir. Seçenekler: `python app.py --port 9000 --no-browser`.

## Kullanım

1. **Çizim** — Sol araç çubuğu: Dikdörtgen (R), Çokgen (P), Elips (E), Serbest el (F), Sınır
   çizgisi (B), Kesit çizgisi (K). Seç aracıyla (V) nesneleri taşıyabilir, köşeleri sürükleyebilir,
   Ctrl+D ile çoğaltabilir, Delete ile silebilirsiniz. Tekerlek yakınlaştırır, orta tuş / Boşluk+sürükle
   kaydırır, `0` görünümü sığdırır, `G` ızgaraya yakalamayı açar/kapatır.
2. **Özellikler** (sağ panel) — Seçili bölgenin malzemesi, katkı profilleri (düzgün, Gauss, erfc,
   doğrusal; verici/alıcı), metal bölgeler için elektrot adı, gerilimi ve kontak türü (omik/Schottky),
   yerel ağ boyutu ve hacimsel ısı kaynağı. Listede üstteki bölge alttakini örter.
3. **Simülasyon ayarları** — Simülasyon alanı, ağ, optik (Beer–Lambert ışın izleme veya Helmholtz dalga
   çözümü; tek dalga boyu veya AM1.5G spektrumu; düzlem dalga veya Gauss ışını), elektrik (SRH /
   ışınımsal / Auger, katkıya bağlı mobilite, I-V taraması), ısıl analiz (kararlı veya geçici;
   kenarlar için sabit sıcaklık, konveksiyon, ısı akısı veya yalıtım) ve **Alan teorisi ve k↔r
   bağlaşımı** (malzeme tepki modeli, BGN, termoelektrik, soğurma kenarı kayması; öz-uyum döngüsü
   iterasyon/tolerans/gevşetme; I-V'nin öz-uyumlu, donmuş-T veya izotermal taranması).
4. **Malzemeler** penceresi — *Makroskobik* sekmesi (girilen değer 300 K sabitlemesi olur),
   *Mikroskobik* sekmesi (etkin kütleler, vadiler, deformasyon potansiyelleri, fonon/örgü verileri,
   AHC) ve *k-uzayı analizi* sekmesi: bant yapısı, serbest/etkileşimli durum yoğunluğu, mekanizma
   başına saçılma hızları, spektral fonksiyon A(k,ε), μ(T), μ(N) (Caughey–Thomas ile karşılaştırmalı),
   S(T), κ_L(T), Eg(T), BGN(N), Nc,v(T), c_p(T), B(T), fonon dağılımı ve fonon saçılma hızları.
5. **Ağ oluştur** ile üçgen ağı görün; **▶ Simüle et** (Ctrl+Enter) ile çalıştırın.
6. **Sonuçlar** — Alan haritaları (potansiyel, taşıyıcılar, bant kenarları, akım yoğunluğu, elektrik
   alanı, üretim/rekombinasyon, optik |E|², sıcaklık, yerel μn/μp, Eg, BGN, Seebeck, κ, Peltier ısısı …),
   akım/alan vektörleri, I-V eğrileri (aydınlık/karanlık; Jsc, Voc, FF, η ya da fotodedektör
   duyarlılığı; öz-ısınma Tmax(V) ve izotermal karşılaştırma), kesit grafikleri (bant diyagramı dahil),
   optik soğurma spektrumu, ısıl zaman serisi ve k↔r öz-uyum yakınsaması.

Projeler `.json` olarak kaydedilir/açılır; son çalışma tarayıcıda otomatik saklanır.
**Örnekler** menüsünde Si güneş hücresi, GaAs p-i-n fotodiyot, AlGaAs/GaAs LED, Si MSM fotodedektör ve
mikro ısıtıcı projeleri bulunur.

## Fizik modeli (özet)

| Bölüm | Yöntem |
|---|---|
| Ağ | Triangle (kısıtlı Delaunay), katkı gradyanına göre uyarlamalı inceltme |
| Optik | Beer–Lambert: düşey ışınlar, Fresnel geçişi, Snell yol düzeltmesi. Helmholtz: TE (Ez) P1-FEM, dalga boyuna göre ayrı ağ, soğurucu/simetrik yan sınırlar; R+T+A dengesi raporlanır |
| Elektrik | Sürüklenme-difüzyon (Poisson + elektron/boşluk süreklilik), Scharfetter–Gummel akıları, tam bağlaşık Newton, gerilim ve ışık şiddetinde uyarlamalı süreklilik, heteroeklemler (elektron ilgisi / bant aralığı farkı), omik ve Schottky kontaklar |
| Isı | Isı denklemi P1-FEM, kararlı (κ(T) için Picard) veya yarı-örtük geri Euler geçici çözüm. Kaynak: Joule ısısı (−J·∇φ), rekombinasyon ısısı, Peltier/Thomson ısısı (−T J·∇S, kontaklarda kapanır), optik soğurma (enerji korunumlu; güç dengesi günlükte) |
| k-uzayı (elektron) | Kane parabolik olmayan çok vadili bantlar; G(k,ε) = [ε − ξ_k − Σ(ε)]⁻¹, öz-uyumlu Born (SCBA) öz-enerjisi: akustik DP, optik/vadiler-arası DP (Fermi–Bose faktörleri), Fröhlich (taşınım çekirdeği + tepe düzeltmesi), sonlu-T Lindhard (RPA) ile perdelenmiş iyonize safsızlık (Born ötesi tam T-matris: perdelenmiş Coulomb için kısmi dalga faz kaymaları, değişken faz yöntemi → σ_tr/σ_tr^Born(k a*, q_s a*) düzeltmesi), alaşım, kısa menzilli düzensizlik, Seto tane sınırı. Etkileşimli DOS (Lorentz katlama), Kubo–Greenwood iletkenliği (merdiven tepe düzeltmesi Λ = Γ_qp/Γ_tr), Onsager L₀,L₁,L₂ → μ, S, Lorenz sayısı |
| k-uzayı (çok cisim) | Statik perdelenmiş değiş-tokuş + plazmon-kutuplu Coulomb deliği (COHSEX) → katkıya bağlı bant daralması; Allen–Heine–Cardona Bose–Einstein Eg(T); parabolik olmayan Nc,v(T); van Roosbroeck–Shockley B(T) |
| k-uzayı (fonon) | Born–von Kármán LA + 2TA; Umklapp, izotop/katkı nokta kusuru, sınır ve elektron-fonon (Lindhard kabarcığı) öz-enerjileri → κ_L(T,N) (Callaway/Klemens); Debye c_p(T); amorf: Cahill–Pohl; metal: Bloch–Grüneisen + Wiedemann–Franz |
| k↔r bağlaşımı | Tablolar (T: 200–800 K, N: 10¹³–10²¹ cm⁻³) bir kez hesaplanır, diskte önbelleklenir (`.cache/`), çift doğrusal (T, log N) aradeğerleme. Elektrik(T) → ısı → ısıl(κ(T,N)) → T döngüsü, gevşetmeli Picard, T-sürekliliği; optik soğurma kenarı Eg(T) ile yeniden çözülür. 300 K kalibrasyonu: `tools/calibrate_ft.py` deformasyon potansiyellerini ve Grüneisen γ'yı veritabanı μ ve κ değerlerine oturtur |

Birimler: geometri µm, katkı cm⁻³, akımlar birim derinlik başına (A/cm, 2B model). y ekseni derinlik
yönünde aşağıyı gösterir; ışık alanın üst kenarından girer.

## Dosya yapısı

```
app.py                 sunucuyu başlatır
backend/
  server.py            HTTP sunucu + JSON API
  simulation.py        iş akışı (ağ → optik → elektrik → ısıl), sonuç rasterleştirme
  mesher.py, fem.py    ağ üretimi ve P1 eleman işlemleri
  optics.py            Beer–Lambert ve Helmholtz çözücüleri, AM1.5G
  electrical.py        sürüklenme-difüzyon çözücüsü (yerel T(r) ile katsayılar, Peltier/Thomson ısısı)
  thermal.py           ısı denklemi çözücüsü (κ(T,N), c_p(T))
  fieldtheory.py       k-uzayı alan teorisi motoru (SCBA, Kubo, COHSEX, fonon öz-enerjisi), tablolar ve önbellek
  tmatrix.py           safsızlık saçılması için kısmi dalga T-matris oranı (tablo: tmatrix_R.npz)
  response.py          r-uzayı ↔ k-uzayı arayüzü (300 K sabitleme kuralı, alan teorisi / veritabanı modelleri)
  ft_calibration.json  300 K kalibrasyon çıktısı
  materials.py         malzeme veritabanı (Si, GaAs, AlGaAs, InP, InGaAs, GaN, Ge, CdTe, perovskit, oksitler, metaller) + mikroskobik veri
  doping.py, geometry.py
tools/make_examples.py örnek projeleri üretir
tools/calibrate_ft.py  alan teorisi parametrelerini 300 K veritabanı değerlerine kalibre eder
web/                   arayüz (HTML/CSS/JS, derleme gerekmez)
  examples/            örnek projeler (tools/make_examples.py ile üretilir)
```

## Sınırlar

2B düzlemsel model (derinlik yönünde sonsuz), TE kutuplanmalı optik, tünelleme yok. Elektro-ısıl
geri besleme yalnızca kararlı ısıl çözümde öz-uyumludur (geçici çözümde κ(T), c_p(T) güncellenir,
elektrik başlangıç sıcaklığındadır). Alan teorisi tek-parçacık + SCBA düzeyindedir. Safsızlık
saçılmasındaki T-matris düzeltmesi Si'de 10¹⁹–10²⁰ cm⁻³ mobilitesini Caughey–Thomas'ın ~%20 yakınına getirir
(Born'da ~2×); 10¹⁷–10¹⁸ cm⁻³ aralığında μ hâlâ 1.2–1.7× büyük kalabilir (iyon çifti/plazmon
saçılması yok). Tablolar katkı = çoğunluk taşıyıcısı varsayımıyla (çekici merkez) kurulur; azınlık
taşıyıcıları da aynı μ(N)'yi kullanır (itici merkezlerden saçılma ayrı modellenmez). Sıcak taşıyıcı (alan-bağımlı mobilite) ve eksiton etkileri yok; tablolar
200–800 K dışında sınırda sabitlenir. Sonuçlar öğretim ve ön tasarım amaçlıdır.

## Lisans

MIT Lisansı: ayrıntılar için [LICENSE](LICENSE) dosyasına bakın.

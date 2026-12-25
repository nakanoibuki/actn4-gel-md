# α-Actinin-4（ACTN4）変異に関する研究調査レポート

- **作成日**: 2026-12-25
- **対象**: α-アクチニン-4（*ACTN4*）の病原性・機能変異（K255E, T259I, S262P, W59R, QTAA 等）に関する遺伝学・構造生物学・レオロジー・メカノバイオロジー研究の整理、および本 MD シミュレーションへの示唆

---

## 1. エグゼクティブサマリー

α-アクチニン-4（**ACTN4**）は、F-アクチンを架橋して細胞骨格ネットワークを形成する逆平行ホモ二量体タンパク質である。2000 年に家族性の巣状分節性糸球体硬化症（**FSGS**）の原因遺伝子として同定されて以来、ACTN4 変異の研究は以下の 4 段階で大きく進展してきた。

1. **遺伝学・生化学（2000–2008）**: 病原性点変異（K255E, T259I, S262P, W59R 等）は N 末端アクチン結合ドメイン（**ABD**: CH1–CH2 タンデム構造）の境界面に集中し、機能欠損ではなく**アクチン親和性の異常上昇（機能獲得型）**と $\text{Ca}^{2+}$ 制御の喪失を引き起こす [1–4]。
2. **ゲルレオロジー・細胞力学（2011–2018）**: K255E 変異は再構成アクチンゲルの緩和周波数 $\omega_r$ を約 1/20 に低下させて初期弾性率 $G_0$ を高める一方、**破断応力 $\sigma_B$ を約 1/5 に低下（脆性化）**させる [5]。細胞内では細胞質流動性と運動能を低下させつつ収縮牽引力を増大させ [6]、腎糸球体ポドサイトを周期伸展に対して脆弱・剥離しやすくする [7]。
3. **翻訳後修飾と治療的示唆（2019–2023）**: Y4/Y31 のリン酸化模倣（Y4/31E）は K255E 等の過剰結合を抑制し得る一方 [8]、高血糖や TGF-$\beta$ による S159 リン酸化は遺伝変異と同様の過剰親和性・ポドサイト脆弱性を後天的に誘発する [9]。新規変異（p.M240T 等）の病原性評価にはショウジョウバエ腎細胞モデルも活用されている [11]。
4. **キャッチボンド機構と Cryo-EM・MD 解明（2022–2026）**: 野生型（WT）ACTN4 は張力下で結合寿命が延びる**キャッチボンド（catch bond）**であり、無負荷時の素早い解離・再配分（dissociation-on-demand）によって応力集中を防ぎ強靭なネットワークを作る [10]。一方 K255E は CH1–CH2 境界面の制御を壊して常に強結合（open）状態に固定されることで**スリップボンド化**し [10, 12]、局所応力を逃がせず脆性破断に至ることが Cryo-EM と分子動力学（MD）により原子レベルで裏付けられた [12]。

---

## 2. ACTN4 の分子構造と主要変異一覧

ACTN4 は N 末端から **アクチン結合ドメイン（ABD: CH1 ドメイン＋CH2 ドメイン）**、中央の 4 つのスペクトリン様リピート（ロッドドメイン）、C 末端のカルモジュリン様 EF-hand ドメイン（$\text{Ca}^{2+}$ 結合部位）から構成され、逆平行二量体として両端の ABD で 2 本の F-アクチンを架橋する [1, 3, 4]。

| 変異体 | 位置・分類 | 生化学・構造上の変化 | ゲル／細胞レベルの表現型 | 主な文献 |
| --- | --- | --- | --- | --- |
| **WT**（野生型） | — | 無負荷時は CH1–CH2 が閉じた（closed）弱結合優位。張力で開く**キャッチボンド** | 適度な $\omega_r$（0.6 Hz）、強い応力硬化（$K'\propto\sigma^{3/2}$）、高い破断応力 $\sigma_B \approx 8\text{ Pa}$ | [3, 5, 10, 12] |
| **K255E**（マウス K256E） | CH2 / CH1–CH2 界面（病原性 FSGS） | 塩橋破壊により開裂障壁低下 → 常時強結合（open）に固定。親和性約 6 倍上昇、$\text{Ca}^{2+}$ 非感受性、**スリップボンド化** | $\omega_r \approx 0.03\text{ Hz}$ へ低下・$G_0$ 上昇だが **$\sigma_B \approx 1.5\text{ Pa}$ へ脆性化**。細胞運動半減・牽引力増大・伸展不適応 | [1–7, 10, 12] |
| **T259I / S262P / W59R** | ABD（CH1–CH2 界面・病原性 FSGS） | ABD 局所構造の不安定化により F-アクチンへ過剰親和性獲得 | 細胞内不溶性アクチン凝集体形成、ポドサイト足突起消失・FSGS 発症 | [1, 2, 8] |
| **QTAA** | ABS1 欠損（人為的機能解析変異） | 閉じた構造を保ちつつ隠れた結合サイト ABS1 を不活化（$K_d$ 上昇） | $\omega_r \approx 5\text{ Hz}$ へ上昇、$G_0 \approx 3.7\text{ Pa}$、**応力硬化を完全に喪失**（$\sigma_B \approx 0.67\text{ Pa}$） | [5] |
| **K255E / QTAA** | 二重変異（open 構造＋ABS1 欠損） | 親和性・$\omega_r$（0.5 Hz）は WT 水準へ回復するが、太いバンドルを形成 | 線形緩和は WT に近いが、**非線形応力硬化を完全に喪失**（$\sigma_B \approx 2.1\text{ Pa}$） | [5] |
| **Y4/31E** | N 末端チロシンリン酸化模倣 | リン酸化状態模倣により F-アクチン結合親和性を下方調節 | K255E / T259I / S262P の過剰結合・凝集を抑制（治療標的の手掛かり） | [8] |
| **S159 リン酸化** | 翻訳後修飾（高血糖・TGF-$\beta$ 誘導） | リン酸化により F-アクチン結合親和性が異常上昇 | 遺伝変異がなくてもポドサイトの機械的脆弱性・蛋白尿性糸球体硬化を誘発 | [9] |
| **p.M240T** | ABD 新規臨床変異 | 細胞骨格再編成異常・局在異常 | ショウジョウバエ腎細胞（nephrocyte）モデルで病原性を実証 | [11] |

---

## 3. 主要研究トピックの詳細

### 3.1 遺伝性 FSGS の発見と機能獲得型メカニズム（2000–2008）
Kaplan ら（2000）は常染色体優性 FSGS 家系の解析から *ACTN4* 変異（K255E, T259I, S262P）を同定した [1]。続く Weins ら（2005, 2007）および Lee ら（2008）の結晶構造解析により、これらの変異が ABD 内部の CH1–CH2 境界面の相互作用を乱して「隠れたアクチン結合部位（ABS1）」を露出させ、F-アクチン親和性を大幅に高めると同時に $\text{Ca}^{2+}$ による負の制御を無効化することが明らかになった [2–4]。

### 3.2 非線形粘弾性と「高親和なのに脆い」逆説（2011–2018）
Yao ら（2011）は応力制御レオメータによる線形周波数掃引と微分予応力測定（$K'(\sigma_0) = |\delta\sigma_0/\delta\gamma_0|\cos\phi$）を用い、WT・K255E・QTAA・二重変異体の力学特性を定量比較した [5]。
- **線形粘弾性**: 損失弾性率 $G''(\omega)$ の局所最大周波数 $\omega_r$（架橋解離速度に対応）は、WT（0.6 Hz）→ K255E（0.03 Hz）で 20 分の 1 に低下し、ABS1 を潰した QTAA では 5 Hz へ上昇した [5]。
- **非線形弾性と脆性**: WT と K255E は臨界応力 $\sigma_C$ 以上でアフィン・エントロピー理論に整合する $K' \propto \sigma^{3/2}$ の応力硬化を示す一方、ABS1 を欠く QTAA と二重変異体は破断まで完全に線形のまま硬化しない [5]。さらに驚くべきことに、結合親和性が高いはずの K255E は破断応力 $\sigma_B$ が WT（8 Pa）より大幅に低い 1.5 Pa で破断した [5]。

細胞レベルでは、Ehrlicher ら（2015）が K255E 発現細胞で細胞質内微粒子揺らぎの低下（凍結化）と移動速度半減、同時に最大約 3 倍の収縮牽引力増大を示し [6]、Feng ら（2018）は糸球体拍動を模した周期伸展下で K255E ポドサイトのアクチン骨格が空間的に過相関した応力集中を起こして不可逆破壊・剥離することを実証した [7]。

### 3.3 キャッチボンド機構と Cryo-EM・MD による原子レベル解明（2022–2026）
「なぜ結合の強い K255E の方がネットワークとして脆いのか」という 10 年越しの逆説は、Mulla・Koenderink ら（2022）の *Nature Materials* 論文（*"Weak catch bonds make strong networks"*）によって本質的に解明された [10]。
- **WT = 弱いキャッチボンド**: 無負荷状態では解離しやすいため、応力のかかっていない部位から素早く外れて高張力部位へ移動・再結合し（**dissociation-on-demand**）、局所的な亀裂の進展を防ぐ。さらに高張力下では強結合状態へ遷移して荷重を支えるため、マクロに強靭なネットワークになる [10]。
- **K255E = 強いスリップボンド**: 無負荷時から強結合状態に固定されているため、架橋剤が初期位置に閉じ込められて応力再配分ができず、局所応力集中により低いマクロ応力で脆性破断する [10]。

さらに Chin・Hocky・Alushin ら（2026）は高分解能 Cryo-EM と分子動力学（MD）シミュレーションを統合し、F-アクチン結合時の ABD（CH1–CH2）の力依存構造エネルギー地形を原子分解能で可視化した [12]。WT では CH2 による立体・アロステリック制御下で弱結合状態と強結合状態が力に応じて遷移する一方、K255E は CH1–CH2 間の拘束を失い強結合状態のみを占有することが直接示された [12]。

### 3.4 リン酸化制御と後天性腎疾患への展開（2019–2023）
- **リン酸化による機能救済**: Shao ら（2019）は N 末端チロシン（Y4 / Y31）のリン酸化模倣変異（Y4/31E）が、K255E・T259I・S262P による F-アクチンへの過剰結合と細胞内凝集を抑制し得ることを報告した [8]。
- **後天性疾患との接点**: Feng ら（2020）は高血糖や TGF-$\beta$ 刺激により誘導される **S159 リン酸化**が、遺伝変異と同様に ACTN4 の親和性を過剰に高めてポドサイトの機械的脆弱性と糸球体硬化を引き起こすことを示し、糖尿病性腎症など一般的な蛋白尿性腎疾患との共通機構を提示した [9]。
- **新規変異の高速機能解析**: Odenthal ら（2023）はショウジョウバエ腎細胞（nephrocyte）を用いた評価系を構築し、新規臨床変異 p.M240T の病原性と細胞骨格異常を *in vivo* で検証した [11]。

---

## 4. 本粗視化 MD シミュレーションへの示唆と幾何モデル定量監査（本質的課題）

本プロジェクト（[actn4_gel_md](../README.md)）の現行 19 ビーズ架橋剤モデル（[init.c](../src/init.c), [config.h](../include/config.h), [potentials.h](../include/potentials.h)）について、最新文献と照合した上で 3D 剛体ポテンシャル計算および実 MD 軌跡（`N=150, A=150, C=450, e=12, k=100, T=60`, 後半 11 フレーム）のミクロ定量監査を実施した（解析スクリプト: [audit_cl_geometry.py](../scripts/audit_cl_geometry.py)）。

### 4.1 現行幾何モデルの定量監査結果（`WY6` vs `H6` vs `WY4`）

| 指標 | `WY6` (`-F 0 -B 0`) | `H6` (`-F 1 -B 0`) | `WY4` (`-F 0 -B 1`) |
| --- | :---: | :---: | :---: |
| 接合角 $\theta(2\text{-}3\text{-}4 / 14\text{-}15\text{-}16)$ | $117.9^\circ \pm 6.0^\circ$ | $173.4^\circ \pm 3.5^\circ$ | $117.7^\circ \pm 5.9^\circ$ |
| 中央サイト `3, 15` の結合率（$r < 1.5\sigma$） | **31.4% / 31.7%** | **32.3% / 33.8%** | 1.7% / 1.5%（不活性） |
| 外側サイト `0, 6, 12, 18` の結合率 | 62.9–68.8% | 66.4–67.1% | 63.2–68.6% |
| 中央サイト接触のうち面外（$\|z_{\text{loc}}\|>0.5$） | **92.6%** | 74.6% | 89.3% |
| 片端で**同一フィラメント**に同時結合するサイト数（1 / 2 / 3 点） | 49.5% / **34.7%** / 2.8% | 62.1% / 2.7% / **21.8%** | 67.8% / 18.7% / 0.0% |
| 片端が **2 本以上**の別フィラメントを把持する割合 | **46.4%** | **46.5%** | **44.9%** |
| 架橋剤 1 分子が **3 本以上**のフィラメントを束ねる割合 | **56.8%** | **50.2%** | **56.6%** |
| フレーム間の結合持続率（`e=12`） | **100.0%** | **100.0%** | **98.9%** |
| 直線アクチンへの剛体最小結合エネルギー（`e=12`） | **-45.38**（`0, 6` のみ） | **-34.04**（`0, 3, 6`） | — |

### 4.2 判明した 4 つの本質的幾何課題（要再設計論点）

元コードの `WY_FORM`（$120^\circ$ V 字溝で中央サイト `3, 15` が先端 `0, 6` より $1.5\sigma$ 奥に位置）と `H_FORM`（全サイトが $180^\circ$ 一直線に露出）は、構想上は Cryo-EM で確立された **CH1–CH2 の開閉による ABS1 遮蔽・露出** [3, 5, 12] に対応する。しかし定量監査の結果、現行モデルでは変異の幾何的効果が正しく反映されていないことが以下の 4 点で確定した。

1. **面外（$\pm z$ 方向）からの遮蔽漏れ**: `WY_FORM` は $z=0$ の 2D 平面構造のため、$xy$ 平面内しか中央サイト `3, 15` を遮蔽できない。実 MD では中央サイトへの接触の **92.6%** が $\pm z$ 方向から回り込んでおり、結果として中央サイトの結合率は `WY6`（31.5%）と `H6`（33.0%）で実質同一になっている。
2. **1 サイトの複数モノマー同時吸着と「親和性の逆転」**: アクチン粒子間隔 $1.0\sigma$ に対し引力カットオフが $r_c = 1.5\sigma > \sqrt{2}\sigma$ のため、1 サイトが隣接するアクチン粒子 **平均 2.4 個**に同時吸着する（単一サイトで $-20\text{〜}-24\,k_BT$）。しかも `WY_FORM` は先端 `0, 6` が突き出て非結合ビーズ `1,2,4,5` の WCA 反発を避けられるため、直線アクチンへの剛体最小エネルギーが **`WY_FORM (-45.38)` > `H_FORM (-34.04)`** と本来の意図（WT 閉 < K255E 開）から**逆転**している。加えて `e=12` では単一サイトのみで持続率 **100.0%**（完全不解離）に飽和し、同一フィラメント 2 点 vs 3 点結合の差がマクロ弾性率 $G'$ に現れない。
3. **多価ハブ化（二価性の喪失）**: 端部スパンが $5.2\text{〜}6.0\sigma$ と広く、等方的な引力サイトが離れて配置されているため、**片端の 46% が 2 本以上**、**1 分子の 50–57% が 3 本以上**の別アクチンを束ねる多価ハブになっている（実際の ACTN4 は両端各 1 本を結ぶ二価架橋剤）。
4. **張力による開構造遷移（キャッチボンド）の力学的逆転・固定化**: 分岐角 3 組すべてにアクチンと同じ $k_\theta = 100$ が入るため開裂障壁が $0.375\,k_\theta = 37.5\,k_BT$ となり、$\theta = 117.9^\circ \pm 6.0^\circ$ に完全固定される。さらに現在の `Y` 字（先端が幹から外側へ張り出す配置）では、幹を引っ張る軸方向張力は腕を $180^\circ$ へ開くのではなく**逆に V 字をすぼめる（閉じる）方向**にモーメントが働く。

### 4.3 今後の改修方針オプション（保留・次フェーズ検討案）

本課題は本質的なモデル設計論点として一旦保留し、次フェーズで以下のいずれかの方針を検討する。

- **方針 A（現行 19 ビーズの最小改修：静的コンフォメーション差の正常化）**: 引力カットオフを $r_c = 1.35\sigma$（$<\sqrt{2}\sigma$）へ絞り「1 サイト 1 モノマー結合」化＋非飽和 $e$ 領域で評価、中央 ABS1（強）と外側 ABS2/3（弱）で親和性を分離して逆転を解消、さらに中央サイトへ面内方向性（パッチ）または立体遮蔽を入れて $\pm z$ 回り込み漏れを遮断する。
- **方針 B（幾何的キャッチボンド＋二価性の本格再設計）**: 片端の ABD をコンパクトな **非対称折りたたみヒンジ（CH1–CH2 ヘアピン型）** に再設計し、無負荷時は 3D 遮蔽＋弱結合（WT）、軸張力で力学的に開いて ABS1 露出（キャッチボンド創発）、開構造固定（K255E＝スリップボンド）、ABS1 不活化（QTAA）を統一表現する。同時に端部縮小で多価ハブ化を解消し、Mulla ら（2022）[10] に基づく有限強度破断と組み合わせて $\sigma_B^{\text{K255E}} < \sigma_B^{\text{WT}}$ の再現を目指す。

---

## 5. 参考文献（検証済み DOI / PubMed リンク）

1. **Kaplan, J. M., et al. (2000).** Mutations in *ACTN4*, encoding α-actinin-4, cause familial focal segmental glomerulosclerosis. *Nature Genetics*, 24(3), 251–256.  
   - DOI: [https://doi.org/10.1038/73456](https://doi.org/10.1038/73456) | PubMed: [PMID 10700177](https://pubmed.ncbi.nlm.nih.gov/10700177/)
2. **Weins, A., Kenlan, P., Herbert, S., Le, T. C., Villegas, I., Kaplan, B. S., Appel, G. B., & Pollak, M. R. (2005).** Mutational and biological analysis of α-actinin-4 in focal segmental glomerulosclerosis. *Journal of the American Society of Nephrology (JASN)*, 16(12), 3694–3701.  
   - DOI: [https://doi.org/10.1681/ASN.2005070706](https://doi.org/10.1681/ASN.2005070706) | PubMed: [PMID 16251236](https://pubmed.ncbi.nlm.nih.gov/16251236/)
3. **Weins, A., Schlondorff, J. S., Nakamura, F., Denker, B. M., Hartwig, J. H., Stossel, T. P., & Pollak, M. R. (2007).** Disease-associated mutant α-actinin-4 reveals a mechanism for regulating its F-actin-binding affinity. *Proceedings of the National Academy of Sciences (PNAS)*, 104(41), 16080–16085.  
   - DOI: [https://doi.org/10.1073/pnas.0702451104](https://doi.org/10.1073/pnas.0702451104) | PubMed: [PMID 17901210](https://pubmed.ncbi.nlm.nih.gov/17901210/)
4. **Lee, S. H., Weins, A., Hayes, D. B., Pollak, M. R., & Dominguez, R. (2008).** Crystal structure of the actin-binding domain of α-actinin-4 Lys255Glu mutant implicated in focal segmental glomerulosclerosis. *Journal of Molecular Biology*, 376(2), 317–324.  
   - DOI: [https://doi.org/10.1016/j.jmb.2007.11.084](https://doi.org/10.1016/j.jmb.2007.11.084) | PubMed: [PMID 18164029](https://pubmed.ncbi.nlm.nih.gov/18164029/)
5. **Yao, N. Y., Becker, D. J., Broedersz, C. P., Depken, M., MacKintosh, F. C., Pollak, M. R., & Weitz, D. A. (2011).** Nonlinear viscoelasticity of actin transiently cross-linked with mutant α-actinin-4. *Journal of Molecular Biology*, 411(5), 1062–1071.  
   - DOI: [https://doi.org/10.1016/j.jmb.2011.06.049](https://doi.org/10.1016/j.jmb.2011.06.049) | PubMed: [PMID 21762701](https://pubmed.ncbi.nlm.nih.gov/21762701/)
6. **Ehrlicher, A. J., Krishnan, R., Guo, M., Bidan, C. M., Weitz, D. A., & Pollak, M. R. (2015).** Alpha-actinin binding kinetics modulate cellular dynamics and force generation. *Proceedings of the National Academy of Sciences (PNAS)*, 112(21), 6619–6624.  
   - DOI: [https://doi.org/10.1073/pnas.1505652112](https://doi.org/10.1073/pnas.1505652112) | PubMed: [PMID 25918384](https://pubmed.ncbi.nlm.nih.gov/25918384/)
7. **Feng, D., Notbohm, J., Benjamin, A., He, S., Wang, M., Ang, L. H., Bantawa, M., Bouzid, M., Del Gado, E., Krishnan, R., & Pollak, M. R. (2018).** Disease-causing mutation in α-actinin-4 promotes podocyte detachment through maladaptation to periodic stretch. *Proceedings of the National Academy of Sciences (PNAS)*, 115(7), 1517–1522.  
   - DOI: [https://doi.org/10.1073/pnas.1717870115](https://doi.org/10.1073/pnas.1717870115) | PubMed: [PMID 29382756](https://pubmed.ncbi.nlm.nih.gov/29382756/)
8. **Shao, H., Wingert, B., Weins, A., Pollak, M. R., Camacho, C., & Wells, A. (2019).** Focal segmental glomerulosclerosis ACTN4 mutants binding to actin: regulation by phosphomimetic mutations. *Scientific Reports*, 9, 15517.  
   - DOI: [https://doi.org/10.1038/s41598-019-51825-2](https://doi.org/10.1038/s41598-019-51825-2) | PubMed: [PMID 31664084](https://pubmed.ncbi.nlm.nih.gov/31664084/)
9. **Feng, D., et al. (2020).** Phosphorylation of ACTN4 leads to podocyte vulnerability and proteinuric glomerulosclerosis. *Journal of the American Society of Nephrology (JASN)*, 31(7), 1479–1495.  
   - DOI: [https://doi.org/10.1681/ASN.2019101032](https://doi.org/10.1681/ASN.2019101032) | PubMed: [PMID 32540856](https://pubmed.ncbi.nlm.nih.gov/32540856/)
10. **Mulla, Y., Avellaneda, M. J., Roland, A., Baldauf, L., Jung, W., Kim, T., Tans, S. J., & Koenderink, G. H. (2022).** Weak catch bonds make strong networks. *Nature Materials*, 21(9), 1019–1023.  
    - DOI: [https://doi.org/10.1038/s41563-022-01288-0](https://doi.org/10.1038/s41563-022-01288-0) | PubMed: [PMID 36008604](https://pubmed.ncbi.nlm.nih.gov/36008604/)
11. **Odenthal, J., Dittrich, S., Ludwig, V., et al. (2023).** Modeling of ACTN4-based podocytopathy using *Drosophila* nephrocytes. *Kidney International Reports*, 8(2), 317–329.  
    - DOI: [https://doi.org/10.1016/j.ekir.2022.10.024](https://doi.org/10.1016/j.ekir.2022.10.024) | PubMed: [PMID 36815115](https://pubmed.ncbi.nlm.nih.gov/36815115/)
12. **Chin, A. C., Mukadum, F., Reynolds, M. J., Hocky, G. M., & Alushin, G. M. (2026).** Force-modulated structural landscape of the catch bonding F-actin crosslinker α-actinin-4. *bioRxiv* preprint.  
    - DOI: [https://doi.org/10.64898/2026.03.04.709699](https://doi.org/10.64898/2026.03.04.709699) | PubMed: [PMID 41867833](https://pubmed.ncbi.nlm.nih.gov/41867833/) | PMC: [PMC13001351](https://pmc.ncbi.nlm.nih.gov/articles/PMC13001351/)

# Actin + α-Actinin-4 Gel Viscoelasticity MD Simulation (`actn4-gel-md`)

アクチンフィラメントと一過性架橋剤 α-アクチニン-4（ACTN4）からなる半屈曲性ポリマーネットワークの線形・非線形粘弾性を調べる粗視化分子動力学（C11 + OpenMP + SLLOD / BAOAB Langevin / Lees-Edwards せん断境界条件）シミュレーションです。

## ディレクトリ構成

```text
actn4-gel-md/
├── Makefile                 # 厳格警告 (-Wall -Wextra -Wstrict-prototypes -Wshadow)、-MMD 自動依存、debug/test 対応
├── README.md                # 本ドキュメント
├── ISSUES.md                # 既知の課題・改善履歴・今後の発展テーマ
├── include/                 # 責務別モジュラーヘッダ (vect3d, config, state, pbc, potentials, forces, integrator, init, protocol, display, lce)
├── src/                     # 単一責務 C11 ソース (main, config, init, pbc, potentials, forces, integrator, protocol, display, analysis)
├── lib/                     # 外部静的ライブラリ (liblce.a)
├── scripts/                 # バッチ実行・可視化・幾何監査スクリプト (run_all_sims.sh, render_video.py, audit_cl_geometry.py, legacy/)
├── docs/                    # 参考文献 PDF および ACTN4 変異研究調査・幾何監査レポート (MD / PDF)
├── tests/                   # 自動テストスイート (test_unit.c, test_analysis.py, test_regression.py)
└── build/                   # 中間オブジェクト・依存ファイル (.gitignore 対象)
```

## ビルドとテスト

```bash
make                # ./polsys と ./analysis をビルド（警告ゼロ、ヘッダ依存自動追跡）
make NO_X11=1       # X11 なしのヘッドレス環境向けビルド
make debug          # AddressSanitizer + UndefinedBehaviorSanitizer 有効ビルド (./polsysdbg)
make test           # C 単体テスト + 解析厳密解テスト + 回帰・決定性テストを一括実行
make re             # クリーンリビルド
```

## `./polsys` オプション一覧

不正なオプション（例: `./polsys -h`）を渡すと `Usage:` が表示されます。

| オプション | 引数 | デフォルト | 内容 |
| --- | --- | ---: | --- |
| `-k` | `k_theta` | `100.0` | WLC 曲げ剛性 $k_\theta$（直線平衡角 $\theta_0 = \pi$ に対し $U = k_\theta(1+\cos\theta)$、持続長 $l_p \approx k_\theta \sigma$） |
| `-e` | `eps_cl` | `10.0` | 架橋結合エネルギー $\varepsilon_{\text{crosslink}}$ |
| `-s` | `seed` | `4711` | 乱数シード（`xoshiro256**` によるポリマー独立乱数、全モードでスレッド数非依存・ビット一致再現） |
| `-S` | `shear_strain_0` | `0.1` | 基準予ひずみ $\gamma_0$（`-m 1`: ランプ最終ひずみ $\gamma_{\max}$、`-m 2`: 高速予ひずみ量、`-m 3`: 目標定常予応力 $\sigma_0$） |
| `-f` | `freq` | `0.01` | 振動せん断の周波数 $f$（周期 $T = 1/f$） |
| `-a` | `amp` | `0.05` | 振動振幅（`-m 0,2`: ひずみ振幅 $\gamma_{\text{amp}}$、`-m 3`: 振動応力振幅 $\delta\sigma_0$） |
| `-T` | `t_tot` | `1000.0` | 総シミュレーション時間（前半半分が緩和・後半半分が測定） |
| `-t` | `dt` | `0.01` | 時間刻み幅 $\Delta t$（強親和性・大ひずみ・応力制御では `0.005` を推奨） |
| `-L` | `boxL` | `100.0` | シミュレーションボックスの一辺の長さ |
| `-A` | `N_actin` | `200` | アクチンフィラメント本数（動的確保・上限なし） |
| `-N` | `N_mon_actin` | `50` | アクチン 1 本あたりのモノマー数（`>= 3`、動的確保・上限なし） |
| `-C` | `N_cl` | `100` | 架橋剤分子数（1 分子 19 モノマー、動的確保・上限なし） |
| `-m` | `mode` | `0` | `0`: 4 段階緩和→振動 / `1`: 無せん断緩和→一定速度ランプせん断 / `2`: 無せん断緩和→高速予ひずみ→微小振動ひずみ / `3`: **完全応力制御**（定常予応力 $\sigma_0$ ＋微小振動応力 $\delta\sigma_0\sin\omega t$、Yao et al. 2011 Fig. 3 相当） |
| `-W` | `plate_inertia` | `0.2` | モード 3（`-m 3`）の仮想レオメータプレート慣性 $W$（$W\ddot\gamma = \sigma_{\text{target}}(t) - \sigma_{xy}(t)$） |
| `-I` | `integrator` | `1` | `1`: SLLOD + BAOAB Langevin 積分器（推奨・デフォルト） / `0`: 従来の Velocity Verlet |
| `-F` | `cl_form` | `1` | 架橋剤形状：`1` = `H_FORM`（デフォルト） / `0` = `WY_FORM` |
| `-B` | `site_preset` | `0` | 架橋剤の結合サイト設定：`0` = 全 6 サイト `{0,3,6,12,15,18}`、`1` = 外側 4 サイト `{0,6,12,18}`、`2` = 中央 2 サイト `{3,15}`、`3` = 外側 2 サイト `{0,12}` |
| `-D` | `disp_int` | `10` | X11 リアルタイム描画の更新ステップ間隔（`-n` 未指定時のみ有効） |
| `-o` | `traj_file` | なし | トラジェクトリ出力ファイル（`.xyz` なら XYZ テキスト形式、それ以外は軽量 `TRJ1` バイナリ形式） |
| `-O` | `traj_int` | `100` | トラジェクトリ出力のステップ間隔（`-o` 指定時のみ有効） |
| `-n` | なし | 描画 ON | X11 描画を OFF にして高速実行（バッチ実行時は必須推奨） |
| `-R` | なし | リスタート有効 | `restart.dat` の読み込み・保存をスキップ（常に `t = 0` から新規実行） |

## よく使う実行例

```bash
# 1. デフォルト条件を描画なしで高速実行し、G' / G" を解析
./polsys -n && ./analysis

# 2. 伸長フィラメント（低体積分率・低排除体積）での弾性ゲル測定（N=150, L=100, phi_A ≈ 1.18%）
./polsys -n -R -L 100 -A 150 -N 150 -C 450 -k 100 -e 12 -S 0.0 -f 0.03 -a 0.05 -T 200 && ./analysis

# 3. 予応力一定 + 微分弾性率測定（モード 3、完全応力制御・論文 Fig. 3 プロトコル）
./polsys -n -R -m 3 -W 0.2 -t 0.005 -L 100 -A 150 -N 150 -C 450 -k 50 -e 15 -S 0.12 -f 0.06 -a 0.018 -T 105 && ./analysis

# 4. JSON 形式で解析結果を取得（バッチ・スクリプト連携向け）
./analysis stress.txt --trim 0.2 --json

# 5. トラジェクトリを出力して GIF / WebP 動画を生成（または .xyz で OVITO / VMD 再生）
./polsys -n -R -L 100 -A 150 -N 150 -C 450 -k 100 -e 12 -S 0.0 -f 0.03 -a 0.1 -T 120 -o traj.bin -O 100
python3 scripts/render_video.py traj.bin --out simulation.gif --webp simulation.webp

# 6. 架橋剤幾何・結合ミクロ統計の定量監査
python3 scripts/audit_cl_geometry.py H6:traj.bin
```

## 出力ファイルと解析

- `stress.txt`: プロダクション区間（`t >= t_tot / 2`）の時刻・せん断ひずみ・応力テンソル全 9 成分・`sin(ωt)`・`cos(ωt)` を CSV 出力します。
- `./analysis [stress.txt] [--trim <frac>] [--json]`: 初期過渡（デフォルト先頭 20%）を除いた整数周期分に対し、定常成分と線形応力緩和ドリフト／クリープを同時除去する 4 パラメータ最小二乗調和フィットを実行します。
  - モード 0（`-m 0`）: 貯蔵弾性率 $G'$・損失弾性率 $G''$・位相差 $\phi$ を出力。
  - モード 2（`-m 2`）: 予ひずみ下の平均予応力 $\sigma_0$・応力ドリフト $d\sigma_0/dt$・**微分貯蔵弾性率 $K'(\sigma_0) = |\delta\sigma_0/\delta\gamma_0|\cos\phi$**・微分損失弾性率 $K''(\sigma_0)$ を出力。
  - モード 3（`-m 3`）: 応力 $\sigma_{xy}(t)$ と応答ひずみ $\gamma(t)$ の**両方**に線形ドリフト／クリープ除去付き 4 パラメータフィットを行い、複素比 $K^*(\sigma_0) = \delta\sigma^*/\delta\gamma^*$ から $K'(\sigma_0), K''(\sigma_0), \phi, \dot\gamma_{\text{creep}}$ および破断判定を出力。
  - モード 1（`-m 1`）: ピーク応力と最大接線勾配 $(d\sigma_{xy}/d\gamma)_{\max}$ のサマリーを出力。
- `restart.dat`: `-R` 未指定時、緩和終了時点（`t = t_tot / 2`）の状態を軽量バイナリ形式（`POLSYS02`、実粒子数分のみ保存・約 1 MB）で保存し、次回実行時に途中から再開します。

## 調査レポート・参考文献

- [docs/actn4_mutations_report.md](docs/actn4_mutations_report.md) / [docs/actn4_mutations_report.pdf](docs/actn4_mutations_report.pdf): ACTN4 変異（WT, K255E, QTAA 等）の 2000–2026 年研究レビュー（検証済み 12 文献リンク付き）および現行 19 ビーズ幾何モデルの定量監査・本質的課題のまとめ。
- [docs/actinin4.pdf](docs/actinin4.pdf): 参照論文（Yao et al., *J. Mol. Biol.* 411, 1062–1071, 2011）。

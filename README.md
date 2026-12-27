# VUS Structural Evidence Workbench

> 把“能跑通的脚本”升级为有校验、有边界、可追溯的 VUS 科研工作台。**仅供基础科研与实验优先级排序，不构成临床诊断、治疗建议或 ACMG/AMP 自动分类。**

这是按需求文档搭建的可运行工程原型：公开数据库检索与标准化 → 序列/结构精准映射 → 真实突变体局部弛豫 → 静态特征/置信度门控 → 可解释评分 → 离线交互式 3D 报告，并带 CLI、Web 控制台、批量特征提取与基因分组校准脚本。

![Web 控制台](demo_outputs/web_home_final.png)

![TP53 R175H 真实离线报告](demo_outputs/tp53_r175h_report_top.png)

## P4 生信原型脱敏演示

按 P4 要求准备的“1 张四步架构图 + 1 页公开数据脱敏报告截图”，带 PNG（高分辨率）与单页 PDF，源文件在 [`docs/p4/`](docs/p4/)：

| 交付物 | 图片 | PDF | 说明 |
| --- | --- | --- | --- |
| 四步架构图 | [`01_四步架构图.png`](docs/p4/01_四步架构图.png) | [`01_四步架构图.pdf`](docs/p4/01_四步架构图.pdf) | 多库接口 → 结构映射 → 特征提取 → 报告；16:9，3840×2160 |
| 脱敏报告截图 | [`02_公开数据原型测试_脱敏报告截图.png`](docs/p4/02_公开数据原型测试_脱敏报告截图.png) | [`02_公开数据原型测试_脱敏报告截图.pdf`](docs/p4/02_公开数据原型测试_脱敏报告截图.pdf) | 1 页 A4 横向；TP53 p.Arg175His 公开 ClinVar 经典变异；显著标注 **公开数据原型测试**；真实 3D 视图实机截图 |

![P4 四步架构图](docs/p4/01_四步架构图.png)

![公开数据原型测试脱敏报告截图](docs/p4/02_公开数据原型测试_脱敏报告截图.png)

交付说明与逐项对照见 [`docs/p4/P4_交付说明.md`](docs/p4/P4_交付说明.md)。报告截图只使用 ClinVar / UniProt / AlphaFold DB / RCSB PDB / PDBe SIFTS 的公开数据与结构读数，不含任何患者或个人信息；**不是临床诊断，不自动给出 ACMG/AMP 分类**。

## 已实现什么

| 层级 | 实现 |
| --- | --- |
| 输入标准化 | `GENE p.Arg175His` / `GENE R175H`、`--rsid`、`--hgvs`（Ensembl VEP，要求 MANE Select 且 GRCh38）；同一 rsID 映射到多个 canonical 蛋白变化时**明确拒绝猜选** |
| 跨库检索 | UniProt Swiss-Prot（序列、功能位点、版本）、MyVariant（ClinVar/gnomAD/AlphaMissense/REVEL 参考）、ClinVar E-utilities esummary/elink（variant-level 生殖系分类、复核星级、文献） |
| 网络可靠性 | requests-cache SQLite、按 host 限速、仅对 408/425/429/5xx 有限指数退避、原子下载、版本化模型文件名 |
| 结构映射 | AlphaFold DB API（按目标位点/长度选模型分片）、全局双序列比对、结构编号映射、插入码记录、WT 残基**熔断**；不一致/落缺口立即中止。可选 `--pdb-id`：独立调 RCSB PDB + PDBe SIFTS，对实验结构做同一位点的交叉校验（不替代 AF 主结构/pLDDT） |
| 真实突变体 | PDBFixer 1.12 模板突变 + 补重原子/加氢；OpenMM/AMBER14 OBC2 **8 Å 局部约束能量最小化**；重新读入坐标校验目标残基确为突变型；绝不以 WT 冒充 mutant |
| 静态特征 | pLDDT 目标/5 Å CA 邻域均值、PAE 界面线索、Shrake–Rupley RSA、WT vs Mut 位阻基线（排除肽键邻接/二硫键）、显式供体-H-受体氢键几何、盐桥、可选的 ΔΔG 回调 |
| 门控评分 | pLDDT < 50 或缺失、或几何未弛豫时**不输出概率**；通过门控才计算 logit、逐特征 log-odds 贡献、阈值分层和研究用分数；无权重时不伪造分数 |
| 报告 | 单文件离线 HTML（内嵌 3Dmol.js 3.0.0，无 CDN），含 3D 视图、特征卡片、证据标签、位阻明细、氢键丢失/新增、功能区域、数据血缘、公式/阈值与限制声明；JSON 摘要同步落盘 |
| 双入口 | Typer CLI（`vus-analyze`）+ FastAPI Web 控制台（`vus-web`）共享同一 `VUSPipeline` |
| 批量/校准 | `vus-analyze batch` 逐行隔离、特征矩阵 + 错误 CSV；ClinVar benchmark 构建脚本；基因分组 `StratifiedGroupKFold` 校准脚本，导出纯 Python 推理权重 YAML、OOF 预测、ROC/PR/校准图与指标 |
| Tier 2 MD（可选/探索） | 惰性导入 OpenMM + MDTraj：WT/Mut 分别显式溶剂化（TIP3P, 0.15 M NaCl）、最小化、NVT/NPT、短时生产；局部 Cα RMSD/RMSF、目标关联动态氢键均值/occupancy；**仅在显式请求/灰区触发时运行，默认不跑** |

## 快速开始

当前工作区已经准备好 `.venv/` 和已安装的最终包。在本目录（`vus-analyzer`）打开 PowerShell：

```powershell
# 真实 TP53 R175H：检索 → 映射 → 局部弛豫真实突变体 → 特征 → 离线报告
.\.venv\Scripts\vus-analyze.exe analyze TP53 R175H --md-mode relax

# 同时交叉校验 RCSB PDB 2OCJ（X-ray 2.05 Å，Chain A:175，SIFTS P04637 94–312）
.\.venv\Scripts\vus-analyze.exe analyze TP53 R175H --md-mode relax --pdb-id 2OCJ

# 指定输出工作目录（报告会写到 <work-dir>/reports/）
.\.venv\Scripts\vus-analyze.exe analyze TP53 R175H --work-dir data

# 同一个变异的 MANE c.HGVS / 单字符串形式
.\.venv\Scripts\vus-analyze.exe analyze --hgvs "NM_000546.6:c.524G>A" --md-mode none --no-html
.\.venv\Scripts\vus-analyze.exe analyze "TP53 R175H"

# rs28934578 在该数据快照中会映射到 R175H 与 R175L 两个 canonical 变化 —— 这是预期拒绝行为
.\.venv\Scripts\vus-analyze.exe analyze rs28934578
```

> `--md-mode`：
> - `relax`（默认，推荐）：真实突变体 + 8 Å 局部约束最小化；可复现、可用于门控评分。
> - `none`：快速突变模板，不做最小化；报告明确标注“几何未弛豫，不出校准分”，避免把模板位阻伪影当结论。
> - `auto`：先做局部最小化与（若有权重）校准评分；若分数落入灰区或无权重时氢键损失 ≥ 2，则建议/尝试 Tier 2 MD。
> - `full`：强制请求 Tier 2 显式溶剂 MD；CPU 上 5 ns 对 393 aa 蛋白可能需要数天，先看清代价。

全新环境安装（无需 conda；OpenMM 已在核心依赖中，PDBFixer 源码随包；Tier 2 轨迹分析另装 MDTraj）：

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install .
.\.venv\Scripts\python.exe -m pip install "mdtraj>=1.9"   # 仅 Tier 2 需要
.\.venv\Scripts\python.exe -m pip install pytest httpx    # 跑测试时
```

依赖锁定快照见 [`requirements-lock.txt`](requirements-lock.txt)。当前主机上的 `pip install -e .` 曾在 setuptools editable wheel 收尾报 `WinError 3`；本项目使用普通 wheel 安装验证，不影响 CLI/Web 运行（记录见反馈报告）。

## Web 控制台

```powershell
$env:VUS_WEB_WORK_DIR = "data/web"
.\.venv\Scripts\vus-web.exe --host 127.0.0.1 --port 8765
# 浏览器打开 http://127.0.0.1:8765
```

- `GET /` 单页工作台（中文界面，无外部前端依赖）；
- `POST /api/analyze`（form: `variant`, `md_mode`, `prod_ns`）→ `202` + job id；
- `GET /api/jobs/{id}` 轮询阶段/结果；`GET /api/jobs/{id}/summary` 下载 JSON；
- `GET /report/{id}` 打开离线 HTML 报告；`GET /api/health` 查看可选依赖状态。
- 任务状态与 job 结果在进程内存中，服务重启后失效；报告和摘要文件仍留在 `work_dir/reports`。

可配置环境变量：`VUS_WEB_WORK_DIR`、`VUS_WEIGHTS_YAML`、`VUS_THRESHOLDS_YAML`。权重文件格式为 `configs/calibrated_weights.yaml`，由校准脚本导出。

## 批量与权重校准

```powershell
# 1) 官方 ClinVar variant_summary.txt.gz（约 460 MB）→ 清洗/去重/每基因封顶/平衡样本
python scripts/build_clinvar_benchmark.py --download --total-per-class 500
# -> data/benchmark/clinvar_missense_bench.csv  + *_metadata.json（源、过滤、随机种子）

# 2) 逐行批量提取真实弛豫突变体特征（默认 relax；失败行进入 features_matrix_errors.csv）
vus-analyze batch data/benchmark/clinvar_missense_bench.csv `
  --out data/benchmark/features_matrix.csv --md-mode relax --limit 100

# 3) 按 gene 分组的交叉验证 + 校准 + 权重 YAML
python scripts/calibrate_weights.py `
  --features data/benchmark/features_matrix.csv `
  --out-yaml configs/calibrated_weights.yaml `
  --report-dir data/reports/calibration

# 4) 权重自动加载到单变异分析（默认读取 configs/calibrated_weights.yaml）
vus-analyze analyze TP53 R175H --work-dir data
```

科学/工程约束：

- 校准默认**排除 `geometry_relaxed=false` 的行**（可用 `--allow-unrelaxed` 仅作探索；导出的评分器仍会在推理时拒绝未弛豫几何）。批量要做校准请用 `relax`。
- `StratifiedGroupKFold(group=gene)` 并断言同一基因不会同时出现在训练与验证；`--n-splits` 应小于独立基因数。
- 可选特征（ΔΔG、RSA）只有在观测比例 ≥ 50%（`--allowed-missing-fraction`）时才进入拟合；不会因为一列全 NaN 而报错或错位导出权重。
- 导出 YAML 可在没有 scikit-learn 的推理环境加载；`plddt_target`、`plddt_local_mean`、`log_clash_count`、`max_clash_overlap`、`hbond_loss`、`ddg_gated`、`buriedness` 是同一套预处理定义。
- 校准脚本只做**研究用结构扰动相对分数**，不自动映射 ACMG/PP3/BP4；阈值在 OOF 上选择，存在乐观偏倚，必须独立外部验证。

## 配置

[`configs/thresholds.yaml`](configs/thresholds.yaml) 集中管理：

- pLDDT 门控 50 / 高置信 70；RSA 0.2；位阻重叠 0.4 Å、搜索 5 Å；氢键 D–A ≤ 3.5 Å、角度 ≥ 120°；PAE 接触 8 Å、序列间隔 12、界面/不确定阈值 15/25；
- 局部最小化半径 8 Å、最多 350 步、约束强度 100000 kJ/mol/nm²、OBC2 截断 1.2 nm；
- MD 默认值（仅显式 `full/auto` 触发）：boxShape dodecahedron、padding 0.8 nm、TIP3P、0.15 M NaCl、300 K、2 fs、NVT 2 ps/NPT 5 ps、最多 500 步最小化、8 线程。

`--weights` 不存在时：只输出原始特征/规则标签与“未校准”提示，**不输出概率**。`--no-html` 只写 JSON 摘要。

## 目录结构

```text
vus-analyzer/
├── pyproject.toml / requirements-lock.txt
├── configs/thresholds.yaml
├── src/vus_analyzer/
│   ├── schemas.py, config.py, parsing.py, errors.py
│   ├── retrieval/{client,aggregator}.py
│   ├── mapping/{alphafold,aligner,pdb}.py
│   ├── features/{mutagenesis,static_geom}.py
│   ├── scoring/rules.py
│   ├── md_bridge/{prep,analyzer}.py
│   ├── reporting/{generator.py,templates/,assets/3Dmol-min.js}
│   ├── pipeline.py, batch.py, cli.py, web.py
├── src/pdbfixer/                  # 随包 PDBFixer 1.12.0 (MIT) + 原始许可/README
├── scripts/{build_clinvar_benchmark,calibrate_weights}.py
├── tests/                         # 75 unit/integration + 2 live (联网/OpenMM)
├── examples/batch_demo.csv
├── docs/FEEDBACK_REPORT.md        # 问题/修复/测试证据/限制的完整中文反馈
├── demo_outputs/                  # 真实运行产物 + 截图；不含患者数据
└── docs/p4/                       # P4 四步架构图、单页公开数据脱敏报告截图及源 HTML
```

## 测试

```powershell
# 默认：不联网、不跑重型 live/slow（75 passed）
.\.venv\Scripts\python.exe -m pytest -q

# 真实联网 + 真实 OpenMM 的端到端（约 30–50 秒；2 passed）
.\.venv\Scripts\python.exe -m pytest -m live -q tests\test_live_tp53.py
```

`tests/test_live_tp53.py` 会真实调用 UniProt/MyVariant/ClinVar/Ensembl/AlphaFold、构建 R175H 突变体并渲染离线报告；未配置联网时请跳过 live marker。

## 演示产物（`demo_outputs/`）

- [`tp53_r175h_report.html`](demo_outputs/tp53_r175h/reports/TP53_R175H_report.html) — 真实离线交互式报告（自包含 3Dmol，可双击打开，无网络依赖）；
- [`tp53_r175h_summary.json`](demo_outputs/tp53_r175h/reports/TP53_R175H_summary.json) — 同次运行的结构化摘要、数据血缘、坐标/阈值/日志路径；
- [`tp53_r175h_cli.log`](demo_outputs/tp53_r175h_cli.log)、[`tp53_r175h_fast_cli.log`](demo_outputs/tp53_r175h_fast_cli.log) — 弛豫+PDB 2OCJ 交叉校验 vs 快速模式的真实 CLI 输出；
- [`tp53_r175h_report_top.png`](demo_outputs/tp53_r175h_report_top.png)、[`web_home_final.png`](demo_outputs/web_home_final.png) — 最终无头 Chrome 渲染截图；
- [`batch_demo/features_matrix.csv`](demo_outputs/batch_demo/features_matrix.csv) + [`features_matrix_errors.csv`](demo_outputs/batch_demo/features_matrix_errors.csv) — 1 成功 / 1 错误隔离；
- [`hgvs_check_cli.log`](demo_outputs/hgvs_check_cli.log) — MANE c.HGVS 真实归一化；
- [`rsid_check_cli.log`](demo_outputs/rsid_check_cli.log) — rsID 多重映射拒绝；
- [`web_http_test.log`](demo_outputs/web_http_test.log) + [`web_job_result.json`](demo_outputs/web_job_result.json) — 真实 FastAPI 服务健康/提交/轮询/报告下载；
- [`md_smoke/`](demo_outputs/md_smoke/) — **仅技术冒烟**的显式溶剂 MD 轨迹指标（0.5 ps 级，不能作生物学解读）；
- [`synthetic_calibration_smoke/`](demo_outputs/synthetic_calibration_smoke/) — **随机合成数据**的校准脚本烟测图/指标（非真实性能证据）。

## 明确未完成 / 不在本原型范围

1. **实验 PDB/SIFTS 目前是可选交叉校验，不是自动优先选模**：`--pdb-id 2OCJ` 会独立调用 RCSB PDB 元数据/CIF 和 PDBe SIFTS，用同一套序列比对 + WT 熔断验证实验结构同一残基；主结构/pLDDT/评分仍来自 AlphaFold DB。尚未实现自动挑选最佳 PDB、PDB 作为主结构建模、配体/金属/多链/OXT/二硫键的完整处理。SIFTS 区间只作候选范围，具体残基号由比对确认。
2. **ΔΔG 默认不可用**：仅保留 `PipelineOptions.ddg_predictor` 回调挂钩；没有打包 FoldX/ThermoMPNN/DDGun。报告显示 N/A 并说明“不是 0，不能据此判良性”。
3. **ClinVar 权重校准尚未用真实弛豫特征跑完**：只验证了合成数据上的完整脚本/推理闭环。仓库**不附带**真实训练权重；没有 `configs/calibrated_weights.yaml` 时不会伪造概率。
4. **Tier 2 MD 仅单重复、极短技术冒烟**；5 ns 在 CPU 上不现实（测到的 226k 原子体系约 50 s/350 步；总 10.6 分钟只跑完每个体系 0.0005 ns 生产段）。需要 GPU、更长平衡、重复与独立验证。
5. **质子化/His 互变异构**采用 PDBFixer pH 7.4 内置规则，未接 PROPKA 等；氢位置是模型假设，不是实验事实。
6. **临床解释边界**：研究用结构分数不是临床概率；AlphaMissense/REVEL 若为多转录本数组本平台取最大值，仅作参考，不进入评分/门控；ClinVar 缺失、gnomAD 缺失、ΔΔG N/A 都不是良性证据。

完整的过程、问题清单和数字见 [`docs/FEEDBACK_REPORT.md`](docs/FEEDBACK_REPORT.md)。P4 的两页交付物与逐项说明见 [`docs/p4/`](docs/p4/)。

## 第三方与许可

- 3Dmol.js 3.0.0（BSD-3-Clause），随包内嵌于 `src/vus_analyzer/reporting/assets/3Dmol-min.js`，许可说明随资源保存。
- PDBFixer 1.12.0（MIT），随包源码在 `src/pdbfixer/`，保留 `LICENSE.pdbfixer.txt`/`README.pdbfixer.md`。
- OpenMM、BioPython、FastAPI、scikit-learn 等依赖各自遵循其许可；见 `requirements-lock.txt` 与安装包元数据。

---

**Research use only.** 本工具不是医疗器械，不用于诊断、治疗、生育决策，不替代有资质人员的 ACMG/AMP 判读与实验验证。

# VUS 结构证据工作台：搭建、测试与问题反馈报告

日期：2026-12-27（Asia/Shanghai）  
项目目录：`vus-analyzer/`  
定位：**仅供基础科研与实验优先级排序的原型，不是临床诊断/ACMG 自动分类器。**

---

## 1. 结论摘要

已按输入需求文档把原本“能跑通的脚本”落实为一个可运行的科研工作台，而不是只把文档里的代码片段拼起来：

- 实现了 UniProt / MyVariant / ClinVar E-utilities / Ensembl VEP / AlphaFold DB 的真实检索与标准化，带 SQLite 缓存、按 host 限速、有限退避和原子下载；
- 实现了序列–结构比对映射与 WT 残基熔断；
- 实现了**真实突变体**构建（PDBFixer 模板突变 + 加氢）与 OpenMM/AMBER14 OBC2 **8 Å 局部约束最小化**，并重新读入坐标校验突变残基；
- 实现了 pLDDT、PAE 线索、Shrake–Rupley RSA、WT/Mut 位阻基线、显式氢几何氢键、盐桥等静态特征；
- 实现了 pLDDT/几何质量门控、log-odds 可解释评分、单文件离线 HTML 报告（内嵌 3Dmol.js 真实渲染）；
- 实现了 Typer CLI、FastAPI Web 控制台、批量特征提取与错误隔离；
- 实现了 ClinVar 基准清洗脚本、按基因分组的交叉验证校准脚本与可移植权重 YAML；
- 实现了可选 Tier 2 显式溶剂短时 MD 的 OpenMM + MDTraj 通路（不是默认模式，只做了技术冒烟）。

**最终自动化验证：**

| 验证 | 结果 |
| --- | --- |
| 默认非 live 测试套件 | **75 passed**（0 failed） |
| 真实联网 + OpenMM live 测试 | **2 passed**（TP53 R175H 端到端 + PDB 2OCJ 交叉校验；rsID 歧义 + MANE c.HGVS） |
| 最终 CLI 真实 TP53 R175H | 退出码 0；生成 1,188,192-byte 离线 HTML + 25,559-byte JSON 摘要（含 PDB 2OCJ 交叉校验） |
| 最终真实 HTTP Web 任务 | `202 → done`，44.2 s；报告与摘要均 HTTP 200；Chrome 无头渲染成功（3Dmol 视图有实际结构） |
| 快速未弛豫模式 | 退出码 0；明确降级（6 对/1.02 Å 模板位阻伪影 vs 弛豫后 1 对/0.40 Å），拒绝以该模式输出校准概率 |
| rsID 歧义（真实接口） | 退出码 1，明确报出 `TP53 p.Arg175Leu`、`TP53 p.Arg175His` 两个 canonical 候选，不静默取第一条 |
| MANE c.HGVS（真实接口） | 成功归一化 `NM_000546.6:c.524G>A → TP53 p.Arg175His` |
| 批量演示（真实） | 成功 1 条；错误 1 条进入 `*_errors.csv`，未污染特征矩阵 |
| 显式溶剂 MD 技术冒烟 | WT/Mut 各 0.0005 ns、10 帧；OpenMM + DCD + MDTraj 分析跑通；总 633.3 s；**不能作生物结论** |
| 校准脚本 | 随机合成数据上完成分组 OOF → ROC/PR/校准图 → YAML → 推理门控；**非真实性能证据** |

**重要边界：** 没有加载校准权重时，平台只展示原始特征和规则标签，**不输出风险概率**；没有真实 ClinVar 训练好的权重随仓库发布。RCSB PDB + PDBe SIFTS 已作为可选交叉校验接入；自动优先选 PDB 作为主结构/建模分支、默认 ΔΔG 预测器、真实 5 ns 级 MD 尚未完成，详见 §6。

---

## 2. 从需求文档到实际工程：发现的缺陷与处理

以下问题来自对输入需求文档的静态审计，以及搭建/测试中对真实接口的观察。表中“处理”均为当前代码/测试中的实际行为；未完成项在 §6 明说。

| 编号 | 严重度 | 原设计/代码的问题 | 会造成什么后果 | 本平台的处理/验证 |
| --- | --- | --- | --- | --- |
| F-01 | **P0 科学错误** | `pipeline.run` 默认 `pre_relax_mutator=None`；随后 `StaticFeatureExtractor.extract(mapped)` 没有 `mut_structure_path` 时直接回退用 `mapped.structure_path`（WT 坐标）算“突变体特征”。`SidechainMutator.mutate` 只是 `faspr -i -o` 占位，不传突变信息，无真实实现。 | 不报错却把 WT 位阻/氢键当 mutant；报告模板甚至称“突变体侧链重排模型”。典型静默错误。 | `extract` 现在**强制**要求真实突变坐标；不存在则抛 `MutagenesisError`。真实构建后重新读入 PDB 校验目标残基名为 mutant；在 `tests/test_static_geom.py` 中有“调用 extract(None) 必须报错”的回归测试；用 R175H 实测：模板未弛豫 6 对冲突 → 局部弛豫后 1 对。 |
| F-02 | **P0 无法运行** | `pipeline` 引用 `md_bridge.prep.OpenMMBridge`、`md_bridge.analyzer.TrajectoryAnalyzer`，文档没有提供这两个模块；默认 `MDMode.AUTO` 一旦触发（或 `relax/full`）即 `ModuleNotFoundError`。 | 文档中的主流程默认路径实际不可运行。 | 新增 `md_bridge/{prep,analyzer}.py`：局部约束最小化、显式溶剂 MD、DCD 生产、MDTraj 局部 RMSD/RMSF 与目标关联氢键 occupancy。默认改为 `relax`；`auto` 的 MD 失败在 `auto` 下被记录为“建议但未执行”，`full` 缺依赖才显式报错。 |
| F-03 | **P0 数据错配** | 文档强调 rsID/c.HGVS，但代码没有实现；`fetch_clinvar_gnomad` 仅用蛋白 HGVS 通配查 `hits[0]`，无 canonical 标志筛选。真实调用 `rs28934578` 的 MyVariant 返回 3 条记录，其中可解析出 **TP53 R175H 与 R175L 两个 canonical 蛋白变化**（外加无 ClinVar 块记录）。 | 任取第一条会静默给错变异或错等位注释。 | 实现 `resolve_rsid`：遍历记录，只接受能精确落到 UniProt canonical、WT 与序列相符的候选；>1 个不同蛋白变化抛 `AmbiguousVariantError`（回归测试用真实形态数据）。c.HGVS 走 VEP `mane=1`，要求唯一 `mane_select`、GRCh38、错义且 canonical WT 校验通过。 |
| F-04 | **P0 临床注释偏倚** | 原 `fetch_clinvar_gnomad` 取 MyVariant hit 的 `rcv[0]`，不分 germline/somatic、不分星级；实测 TP53 R175H 的 RCV 列表中既有 somatic 的 0 星提交，也有 expert-panel 提交。 | 可能把低等级/体细胞提交展示为总体分类，或漏掉提交冲突。 | 检索 ClinVar `esummary` 的 variant-level `germline_classification` 为主，回退到 MyVariant RCV 时按星级+germline 排序；解析 review stars，标注冲突；关联 PMID 走 `elink`。实测 R175H 显示 Pathogenic、`reviewed by expert panel`、★★★☆、Li-Fraumeni syndrome。 |
| F-05 | **P0 方法学误标** | `_count_polar_hbonds` 只数目标残基到邻居重原子 N/O/S 的距离 ≤3.5 Å；无供体/受体、无氢、无角度，却命名为“氢键”并给出 `hbond_delta`。 | 把普通极性接触/排斥几何称为氢键，破坏机制结论不可靠。 | PDBFixer 加氢后实现供体–H–受体几何：D–A ≤3.5 Å 且角 ≥120°；输出 `hbond_method`/`hbond_geometry_valid`；无显式 H 时只称 `heavy_atom_polar_contact_proxy` 并标 `geometry_valid=false`。输出 `hbond_lost`/`hbond_gained` 明细。 |
| F-06 | **P1 统计误读** | `alignment_identity = matched_len / len(canonical)`，`matched_len` 实际是“有比对列”的长度（包括 mismatch 和 gap 覆盖），不是 identity；也没有单独 coverage。 | 序列一致度被高估，无法识别低同源/isoform 风险。 | 逐比对列统计精确匹配：`identity = exact_matches / paired_aligned_columns`，另报 `coverage = canonical_aligned / canonical_len`；<95% 给警示；目标落入 gap 直接失败。 |
| F-07 | **P1 门控失效** | 文档要求 pLDDT<50 结构性特征降权；原 `CalibratedStructureScorer` 仅在 `risk_tier` 文案里区分，仍返回数值概率；管道未传 `geometry_relaxed` 给评分器。 | 无序/未弛豫区域也会得到一个看似精确的“风险概率”。 | 门控失败时 `structural_risk_score=None`、`logit=None`、不填贡献；门控条件包括 pLDDT 缺失、pLDDT<50、`require_relaxed_geometry` 且快速模板模式。报告与 Web 都把门控原因写出来。 |
| F-08 | **P1 几何伪影** | 位阻只减自身/相邻骨架，参考实现会漏掉或错算；`abs(nb_res_id-target_id)==1` 在编号缺失/插入时不可靠。我们的初版仅排除跨残基 C–N，实际把相邻骨架 1–3 对（C(i)…CA(i+1)、CA(i)…C(i−1) 等）误判为冲突。 | 真实 TP53 R175H 首次统计出现 7–8 对“冲突”，全是正常肽平面原子间距；二硫键 SG–SG 也会被算成巨大重叠。 | 按链内残基顺序判断，排除相邻残基骨架对及 CYS SG–SG <2.5 Å；**同时计算 WT 基线**，报告 Δ；明细保留。修复后 WT=0；弛豫 R175H 仅 1 对边界冲突（CE1…HIS193 O，2.82 Å，重叠 0.40 Å），需按阈值敏感性解读而非绝对结论。 |
| F-09 | **P1 未实现却展示** | `StaticFeatureReport` 有 `rsa`，报告模板展示 RSA，但 `StaticFeatureExtractor` 没有计算；ΔΔG 也没有默认预测器。 | 报告长期显示 N/A / 该区块不出现，容易把“没算”误解为“无风险”。 | 内置 Shrake–Rupley（Biopython，1.4 Å 探针、100 点、Tien 最大 ASA）算 RSA；RSA 缺失/ΔΔG 缺失都明确写 N/A 及原因；ΔΔG 保留可选回调接口，不伪造 0。 |
| F-10 | **P1 校准崩溃/错位** | 参考 `calibrate_weights.py` 无条件构造 `ddg_gated`、`buriedness`；批量输出中这些列全为空时 `SimpleImputer` 会删掉全空特征，随后按 `feature_names` zip `coef_/statistics_` 可能长度不一致或权重错位。无最小基因/类别数检查；未要求弛豫特征。 | 校准脚本在无 ΔΔG（默认就是无）或小数据上直接报错，或者悄悄导错权重。 | 可选特征只有观测比例 ≥(1−allowed_missing_fraction) 才进入；明确记录 optional 状态；单类/基因数不足/缺列给出可操作错误；按 `geometry_relaxed` 过滤（显式 `--allow-unrelaxed` 才保留，仅探索）；导出 meta 记录特征名、门控、来源哈希、种子、OOF 指标与阈值。合成数据测试通过；未用真实数据训练。 |
| F-11 | **P1 基准数据集偏倚** | 原 benchmark 去重时对同一蛋白变化默认保留第一条；若 ClinVar 不同提交给出相反标签，会静默选一个。未限制 germline/体细胞来源；抽样使用 `groupby.apply`，在 pandas 新版本有弃用/行为变化；无数据集版本/哈希元信息。 | 标签污染、体细胞热点混入、结果不可追溯。 | 新脚本区分：同一 protein change 若标签冲突则全部丢弃并入元数据；默认 germline；按 `VariationID`/蛋白变化去重；每基因每类封顶后再平衡；不用 `groupby.apply`；输出 `*_metadata.json`（样本数、过滤集合、部分 SHA256、种子）。真实表头已验证含 `#AlleleID` 列，读取用 `lstrip('#')` 兼容。合成 ClinVar 表测试通过。 |
| F-12 | **P1 模型选择/缓存** | 原 `AlphaFoldFetcher` 固定 `meta_list[0]`，不检查是否覆盖目标位点；文件名 `AF-{acc}.cif` 不带版本，模型升级后会拿旧文件；下载部分写文件，`dest.stat().st_size>0` 会把半截文件当可用。 | 大蛋白分片/多条目时选错模型；陈旧模型；损坏模型被随后解析失败。 | 按 `target_pos` 选择覆盖且最长跨度的条目，检查 `uniprotStart/End`；文件名含 entry/版本；校验 mmCIF `data_` 前缀和 PAE JSON 可解析；下载先写短名临时文件再原子替换。测试覆盖分片选择、错 CIF、版本升级。 |
| F-13 | **P1 重试/下载** | 原 tenacity 默认对任何异常重试（含 400/404），无退避上限；没有按 host 限速；`requests-cache`/streaming 配置未限制缓存状态码。 | 对永久错误做无用重试；被 NCBI 限流；坏响应入缓存。 | 只重试 408/425/429/5xx 与超时/连接错；指数退避带抖动、尊重 Retry-After、上限 30 s；allowable_codes=(200,)；仅成功 GET 缓存；host 最小间隔（NCBI 0.42 s 匿名）；支持 `NCBI_API_KEY`。测试覆盖 503→重试→成功、400 不重试、原子下载/复用。 |
| F-14 | **P2 报告不可离线/注入** | 原模板 `<script src="https://3Dmol.org/build/3Dmol-min.js">` 依赖网络；仅大小写敏感替换 `</script>`；没有把 pLDDT 带入突变体视图（PDBFixer 输出 B-factor=0，会把按 B 着色的骨架误染为极低置信橙色）。 | 路演断网即失去 3D；脚本标签可被内联文本提前闭合；颜色信息完全错误。 | 随包内嵌 3Dmol.js 3.0.0；大小写不敏感替换脚本终结符，JSON `<` 转 `\u003c`；报告渲染时把 WT AF 的 pLDDT 仅复制为突变体坐标的显示 B-factor，坐标仍是 mutant。Chrome 无头截图最终报告，实际显示蓝色高置信骨架、洋红目标、红虚线冲突，不只是“HTML 里有 3Dmol 字符串”。 |
| F-15 | **P2 失败不可审计** | 原 batch 捕获所有异常只打印“跳过”；CLI catch all 只打印短消息；没有错误记录/堆栈选项；rsID 未支持导致单参数形式报 GENE/MUTATION 错误。 | 无法知道校准样本为何丢、无法定位上游错误。 | batch 写 `*_errors.csv`（行号、输入、error_type、error），并保持成功矩阵干净；CLI `--verbose` 显示堆栈；`analyze rsID`/单个带空格字符串也可直接输入。批量演示已验证 1 成功/1 错误。 |
| F-16 | **P2 → 已部分补齐** | 文档要求实验 PDB 优先，并用 PDBe SIFTS 做 auth 编号映射；参考代码没有 `mapping/pdb.py`。 | PDB 编号偏移/缺环只有 AF 路线，不能宣称自动选实验结构。 | 新增 `mapping/pdb.py` 与 `--pdb-id`：独立调 RCSB PDB 元数据/CIF + PDBe SIFTS；按 SIFTS 区间选候选链，再以同一全局比对 + WT 熔断确认残基；实测 PDB 2OCJ Chain A:175=R ✓（X-ray 2.05 Å，SIFTS P04637 94–312）。**仍非自动优先/主结构建模**；见 §6。 |

---

## 3. 搭建和测试中我们自己的缺陷、报错与修复

这一节是“修改报错”的实证，与上面的原方案审计分开，避免把修复包装成从未发生。

| 发现 | 现象/证据 | 根因 | 修复/回归 |
| --- | --- | --- | --- |
| Biopython 1.89 API 变化 | 复现脚本 `PairwiseAligner` 设 `target_end_gap_score` 报 `AttributeError` | 新版属性为 `end_gap_score` 等，旧文示例不是 1.89 的完整接口 | 改用 `end_gap_score=0`、`open_gap_score`/`extend_gap_score`；映射、缺口、WT mismatch 测试均通过 |
| 加氢/最小化**非确定性** | 同一 TP53 R175H 两次构建：WT/模板不同；进一步发现 CPU 多线程最小化两次终能量 −57103.2 vs −57095.6 kJ/mol，氢键结论甚至从“Δ−1”变“Δ+1” | `openmm.app.Modeller.addHydrogens` 用 Python `random` 做初始 H 位置；PDBFixer `addMissingAtoms(seed=42)` 未覆盖；CPU 多线程归约顺序漂移。`DeterministicForces=true` 在本机仍不够 | PDBFixer 改单线程 `Reference` 平台并固定 Python/numpy seed；PDBFix 加氢可重复；最小化改 CPU `Threads=1`；最终两次构建产物字节级一致：WT sha256 前缀 `6D837CF329E8030A`、模板 `04691985D2CEC255`、弛豫 `809E3473A1B22BE6`。代价：393 aa 一次 relax 约 25 s（原多线程约 6 s）。 |
| PDBFixer H 置位/收敛失败模式 | 一个粗试探（20 步最小化）在 `_run_one` 生产阶段抛 `OpenMMException: Particle coordinate is NaN` | 20 步清不掉加氢/模板高能冲突；不是 MD 数学错误 | 技术冒烟改 500 步最小化（322k/226k 原子体系约 3–5 分钟/体系），之后 50 步 NVT + 50 步 NPT + 250 步生产正常；配置默认 500 步，失败时显式报 MutagenesisError。不能承诺所有结构都收敛。 |
| 位阻假阳性 | 首次真实 R175H 提取：7 对冲突包括 HIS175 C…CYS176 CA（2.43 Å）、CA…C 等 | 仅排除了跨残基 C–N，没排除肽平面 1–3 相邻骨架对 | 按链内相邻残基骨架对整体排除；WT 基线也重算。最终真实 R175H：WT 0，relaxed 1 对真实-ish 边界，未弛豫模板 6 对——也说明模板几何需要弛豫。 |
| Tenacity 重试实际会崩 | 单元测试首次触发 503 重试时 `TypeError: float() argument ... NoneType` | 自定义 `wait` 回调里自己 `sleep` 后返回 None，tenacity 把返回值当秒数 | 回调只返回上限 30 s 的延迟，由 tenacity 睡眠；测试 503→503→200 成功、400 只请求一次。若没有故障注入测试，这条会在真实限流时爆炸。 |
| Windows 长路径 / 特殊字符 | live 测试第一次下载 `FileNotFoundError`；第二次 PDBIO 写 `.raw.pdb` 失败；路径含 `AF-P04637-F1 · v6` 与 `.part-<pid>-<tid>` 叠加超过 260 字符 | 目标目录长（pytest tmp 嵌套）+ 文件名含 `·` + 后缀很长，触发 Windows 历史 MAX_PATH 限制 | 版本标签 sanitize 为安全短 slug（`AF-P04637-F1_v6`）；原始 PDB 临时名改短随机名 `.raw-xxxxxxxx.pdb`；下载临时名 `.download-<pid>-<tid>.part`；live 用短工作目录。真实 Windows 用户短目录此前正常，但修复更稳。 |
| 报告突变体 pLDDT 被清零 | 检查 PDBFixer/OpenMM 写出的 mutant PDB：B-factor 列为 0；按模板 pLDDTColor 会把高置信骨架染成“极低”橙色 | PDBFixer 重建后重设 B-factor；模板从突变坐标直接读 B | 生成报告时从 WT AF 结构按残基/插入码复制 pLDDT 到展示副本的 B-factor 列，仅用于显示；实际坐标仍是 mutant。Chrome 截图证实颜色正确。 |
| 机器学习库弃用警告 | scikit-learn 1.10 对 `LogisticRegression(C=...)` 每条折都发 FutureWarning | 1.10 改为 `alpha`，但仍兼容 C；依赖声明的下限需兼容旧版 | `inspect.signature` 动态选择 alpha/C；验证通过且输出干净 |
| CLI 单字符串 rsID 体验 | `vus-analyze analyze rs28934578` 第一次被报 “GENE 与 MUTATION 必须成对提供”，没走到歧义解析 | 原参数校验只允许 gene+mutation 或 --variant/--rsid | 现在 gene 单参数也作为 variant spec 解析（`rs...` / `NM_...:c...` / 引号 `"TP53 R175H"`）；最终 rsID 实际报歧义并退出 1 |
| Web 提示文字对比度 | 首页截图里模式说明很浅（`.hero p` 的颜色/字号优先级高于 `.form-note`） | CSS 选择器冲突 | 加 `.hero .search-card .form-note` 规则；最终截图确认可读。 |
| 环境/安装（非代码） | 本机沙箱内 `pytest` 临时目录权限拒绝、ensurepip 初次失败；`pip install -e .` 收尾 `[WinError 3]` | Windows 沙箱/路径/pip-editable 兼容问题；非运行时缺陷 | 在获准的完整权限命令下创建 `.venv`、安装全部依赖；普通 `pip install .`（wheel）成功并验证 CLI/Web 入口。此处如实记录，不宣称 editable 安装已验证。 |
| 单元格/模板小 bug | 初版报告表把 target 列多带了逻辑；早期 MD 配置缺 `threads`；测试样本 ddg 观测比例恰好 <50% 导致断言误判 | 开发阶段错误/测试数据问题 | 已修；测试中对 ddg 的观测覆盖率设为 0.68 后再验证包含路径。 |

---

## 4. 真实运行与测试证据

### 4.1 自动化测试

| 命令 | 结果 |
| --- | --- |
| `.venv\Scripts\python.exe -m pytest -q` | **75 passed**；仅一条 FastAPI/Starlette TestClient 的第三方弃用警告 |
| `.venv\Scripts\python.exe -m pytest -m live -q tests\test_live_tp53.py` | **2 passed**（联网、缓存、OpenMM 弛豫、报告、rsID、VEP） |

覆盖重点（不只看“能导入”）：

- 解析：R175H / p.Arg175His / 三字母大小写 / 同义突变拒绝 / 非法 AA / 三种输入分类；
- 比对：编号偏移（105 映射）、缺环（E4 gap 不猜）、WT 结构不一致熔断、canonical 内部不一致、缺链、超界、杂残基；
- 特征：相邻肽平面骨架不误报、真实非键合重叠 0.50 Å 捕获并产生坐标明细、二硫键不误报、氢键角度/供体-H-受体/无 H 代理、盐桥、extract 禁止无突变体；
- 评分：门控低 pLDDT/缺失 pLDDT/未弛豫均返回 None，缺失 ddG 中位数填补有 warning，贡献之和+截距=logit；坏/缺失权重文件明确报错；
- 检索：真实形态 rsID 多候选拒绝、单一候选通过、非 canonical isoform 标记不接受、VEP 选 MANE、缺 MANE/同义拒绝、canonical WT 不符拒绝、review stars 映射；HTTP 503 重试/400 不重试/原子下载复用；
- 报告：单文件无外链 script（HTML 里的 3Dmol 已内联）、禁用 `</script>` 闭合、动态 MD 区块、`<script src>` 不存在、真实产物 >500 KB；
- Web：首页/健康、坏模式/坏 prod_ns 400、任务流 202→done、报告/摘要下载、不存在 404；
- 校准：合成特征->基因分组 OOF->YAML->推理可加载并门控；无 geometry 列/全 false/单类/缺必要列报错；合成 ClinVar 表的 GRCh37/一星/标签冲突/每基因/每类封顶过滤；
- 流水线漏斗：auto 灰区触发、低 pLDDT/未弛豫拒绝、无权重时氢键损失→触发、full/relax/none 语义。

### 4.2 真实 TP53 R175H 端到端（最终 CLI 生成）

> R175H 在 ClinVar 当前为 Pathogenic，用它作**阳性/流程确定性对照**，不是 VUS 临床结论。

- UniProt：`P04637`（p53_HUMAN，canonical 393 aa，entryVersion 316）
- 结构：`AF-P04637-F1` AlphaFold DB 模型 **v6**，UniProt range 1–393，链 A
- 映射：1-based UniProt 175 → **Chain A:175**；WT 输入 R = 结构 R ✓；比对 identity/coverage **100%/100%**
- 实验 PDB 交叉校验（`--pdb-id 2OCJ`）：独立调用 RCSB PDB（条目元数据 + CIF）与 PDBe SIFTS；**PDB 2OCJ** "Human p53 core domain in the absence of DNA"，X-ray **2.05 Å**，rev1.4；候选 Chain A → 结构 **A:175=R ✓**；序列比对一致度 **100%**、覆盖度 **49.4%**；SIFTS P04637 区间 94–312、chain identity 100%。主结构/pLDDT/评分仍来自 AlphaFold DB，PDB 只用于交叉核对。
- ClinVar：**Pathogenic**，review `reviewed by expert panel`，★★★☆（3/4），最近评估 2024-09-06，关联 Li-Fraumeni syndrome；ClinVar record VCV/文档中显示于摘要
- 外部注释：AlphaMissense 0.986（类别 P；多转录本数组取最大值，仅参考），REVEL 0.922；gnomAD exome AF≈3.99e-6（实际 retrieved 值见摘要）
- pLDDT：目标 **96.62**，5 Å CA 均值 **96.08**；高置信，门控通过
- RSA：**0.0316**，buried（核心）
- 弛豫突变体：观测残基 **HIS**；`geometry_relaxed=true`
  - 势能：79,806.618 → −57,098.393 kJ/mol（350 步上限；单线程 CPU/AMBER14/OBC2）
  - 可移动局部重原子 **45** 个；半径 8 Å；受约束重原子最大位移 0.1436 Å（“受约束”仍非绝对冻结）
  - 位阻：WT **0** 对 → Mut **1** 对，Δ +1；最大重叠 **0.400 Å**（HIS175 CE1 … HIS193 O，2.82 Å）——**处于阈值边界**，不可当成强冲突证据
  - 氢键：WT **0** → Mut **1**（+1）；新增 `HIS175:ND1 — GLN192:O`（3.39 Å，显式供体-H-受体几何，≥120°）
  - 盐桥 Δ0；PAE：8 个序列远端 Cα 接触，平均界面 PAE 1.12、最大 1.5，未见高不确定标记（仅刚性线索，不证明变构）
- ΔΔG：N/A（未接预测器；不是 0）；Tier 2 MD：relax 模式不触发
- 结构评分：**未加载校准权重 → 未输出概率**（不伪造）
- 产物：`demo_outputs/tp53_r175h/reports/TP53_R175H_report.html`（1,188,192 bytes，单文件内嵌 3Dmol，含 PDB 交叉校验卡片）；摘要 JSON 25,559 bytes；最终截图 `demo_outputs/tp53_r175h_report_top.png`。
- Chrome 无头加载该本地文件（`--enable-webgl --use-angle=swiftshader` 等）后实际生成了结构 canvas，目标洋红、邻居红虚线、α 螺旋蓝色高置信；不是仅字符串存在。

### 4.3 快速模式对照（同一 R175H）

CLI `--md-mode none`：

- 位阻 WT 0 → 模板突变 **6 对**，最大重叠 **1.019 Å**；
- 氢键 WT 0 → Mut 0；
- 报告标签包含“快速模式：未弛豫…位阻/氢键可能高估；校准评分门控关闭”；
- 即使有校准权重，评分器在 `geometry_relaxed=false` 时返回 `score=None`。

**解释：** 未弛豫的模板冲突是建模伪影的强候选；这正好说明“必须先侧链重排/局部弛豫再算空间位阻”，也说明为什么 `none` 不应拿来写机制结论。反过来，弛豫后那一对 0.40 Å 恰在阈值上，需要报告为边界信号而不是板上钉钉。

### 4.4 歧义与标准化实际行为

- `vus-analyze analyze rs28934578`（最终 CLI，退出码 1）：
  > `AmbiguousVariantError: rs28934578 在 MyVariant 映射到 2 个不同的 canonical 蛋白变化：TP53 p.Arg175Leu、TP53 p.Arg175His。... 不会静默取第一条`
- `vus-analyze analyze --hgvs "NM_000546.6:c.524G>A" --md-mode none --no-html`：退出码 0，摘要输入 gene TP53、wt R、pos175、mut H、transcript_id NM_000546.6。MANE Select 不是随便选一个 VEP transcript。
- 注意：MyVariant/ClinVar 数据会随时间变化；当前测试表达的是“发现多个候选时拒绝”，不是认定某 rsID 固定在两个等位。

### 4.5 批量

输入 `examples/batch_demo.csv`：`TP53 R175H` 有效；`TP53 P99H` 的 canonical 第 99 位实际是 S（WT 输入错误）。实际结果：

- `✓ [1/2] TP53 p.Arg175His`
- `! [2/2] TP53 p.Pro99His skip VariantResolutionError: 野生型不一致...`
- 特征矩阵仅 1 行（`geometry_relaxed=false` 因 none 模式）；错误 CSV 1 行，含行号 2、`VariantResolutionError`、原因；
- 对真实基准应使用 `--md-mode relax` 并给足时间（见 §6 时间提示）。

### 4.6 Web

- `vus-web --host 127.0.0.1 --port 8765` 真实启动；
- `GET /api/health` 200：openmm=true、mdtraj=true；
- `GET /` 200，单页 31,733 chars；
- `POST /api/analyze` TP53 R175H/relax → 202 `d3bc7427a4d9`；
- 轮询阶段按 `[1/6] → [2/6] → [3/6] → done`，总 44.2 s；完成结果 pLDDT 96.62、clash 1 vs 0、hbond Δ+1、relaxed=true；
- `/report/{id}` 200 1,186,350 bytes text/html；`/api/jobs/{id}/summary` 200 23,231 bytes；
- 首页与报告均由本机 Chrome headless 截图验证（`demo_outputs/web_home_final.png`、`demo_outputs/tp53_r175h_report_top.png`）。

### 4.7 Tier 2 MD 技术冒烟（不可作为性能/生物结论）

`demo_outputs/md_smoke/` 保存原始分析 JSON 与运行日志摘录。实际执行的是一次 **pre-wrapper `_run_one` + `TrajectoryAnalyzer`** 技术冒烟，不是默认 5 ns 生产结果：

- 配置：TIP3P 显式溶剂、0.15 M NaCl、dodecahedron、padding 0.5 nm、500 步最小化、NVT 0.1 ps（50 步）、NPT 0.1 ps（50 步）、生产 **0.0005 ns**（250 步，2 fs）；WT/Mut 各一条轨迹（单重复）；
- 体系：WT **226,002** 原子、Mut **225,477** 原子；DCD 各 **10 帧**；
- 动态阶段：WT 50.5 s、Mut 48.1 s；含溶剂化/最小化总耗时 **633.3 s（10.6 分钟）**；
- 指标：局部 Cα RMSD 均值 WT 0.00423 nm、Mut 0.00405 nm；目标关联氢键/帧均值 WT 5.5、Mut 0.4；occupancy 0.917/0.400；
- **这些数字没有可解释的生物学意义**：0.5 ps、单重复、10 帧、无充分平衡。它只证明 OpenMM 溶剂化/最小化/NVT/NPT/DCD + MDTraj 读取/选择/指标计算这条工程链能跑。
- 按实测 CPU 吞吐外推，5 ns 在单机 CPU 上是数天/体系；默认 `full --prod-ns 5` 不应被当作“顺便跑一下”。需要 GPU、合理平衡、重复与更长采样。`run_tier2_md` 包装函数/流水线 full 的真实 10 ns 级执行本次未跑完；但底层 `_run_one`/analyzer 与漏斗逻辑分别有测试/冒烟。

### 4.8 校准脚本烟测（合成数据，明确非真实）

- 单元测试生成 240 行、40 个合成基因、生理方向相关但带噪的特征，执行 4 折 `StratifiedGroupKFold`；断言无基因泄露、OOF AUC>0.65、导出 YAML 含各特征预处理器、推理器加载后再评分门控正确。
- 一次独立合成 5 折烟测（seed 7，随机特征，非真实）得到 OOF LR AUC≈0.818、PR-AUC≈0.886、Brier≈0.168；**这不能当作平台在 ClinVar 上的性能**，只说明脚本能完成全链路。
- 归档在 `demo_outputs/synthetic_calibration_smoke/` 的图/指标带显式“SYNTHETIC — NOT real-world performance”说明，不应引用为真实指标。
- 当前仓库**没有**真实训练好的 `configs/calibrated_weights.yaml`；需要按 README 第 4 步自行跑 ClinVar 清洗→弛豫特征→校准（会耗时）。

### 4.9 可复现性

最终 R175H 三个坐标文件与重复构建字节级一致：

| 文件 | SHA256 前缀 |
| --- | --- |
| `wt_prepared.pdb`（H 加好的 WT，重原子坐标未动） | `6D837CF329E8030A` |
| `mutant_template.pdb`（未弛豫 mutant） | `04691985D2CEC255` |
| `mutant_relaxed.pdb`（350 步单线程最小化） | `809E3473A1B22BE6` |

说明：固定 seed + 单线程显著降低非确定性，但不意味着结构预测/氢位置是实验真值；换 OpenMM/Biopython/硬件版本或残基/模型版本仍可能改变数值。

---

## 5. 结果解读：平台做对了什么，仍不能说什么

**做对的：**

- 拒绝 pLDDT<50/缺失/未弛豫时输出数字概率，这是最重要的科学边界之一；
- 不以 WT 坐标冒充 mutant；不静默回退；
- 映射后强制 WT 氨基酸与输入一致；
- WT vs Mut 位阻有基线；位阻明细可追溯到原子/坐标；
- 氢键标注方法真实性；无 H 仅声明 proxy；
- 没有权重、没有 ΔΔG、没有 PAE 就显示 N/A/未提供，不当作阴性；
- ClinVar 星级、专家 panel、germline 分类优先于随便第一条 RCV；
- rsID 歧义时停下来，而不是选看似合理的候选；
- 输出文件、参数、软件/模型/数据库版本、原始警告与降级理由全部进摘要/报告；
- 报告可离线交互；Chrome 实际渲染验证。

**不能说的：**

- 不能把本平台“结构扰动分数”称为临床患病概率/致病概率，也不能直接映射为 PP3/BP4 或 ACMG 分类；
- 不能把未弛豫模式的 6 对冲突当成 R175H 的机制证据；
- 不能把 pLDDT 高等同于结构稳定；也不能把 RSA 小、PAE 低就等同功能受损；
- 不能因为某变异 ClinVar 未收录/gnomAD 无记录/ΔΔG N/A 就判为良性；
- 不能把本仓库合成数据的 AUC 当作 ClinVar 泛化性能；
- 不能声称 0.5 ps 的单重复 MD 结果支持“稳定/不稳定”的动力学结论。

---

## 6. 尚未完成与下一阶段建议（优先级顺序）

1. **真实基准校准与外部验证（最高优先）**
   - 用 `build_clinvar_benchmark.py` 清洗真实 ClinVar（默认 germline、≥2 星、GRCh38、单核苷酸错义、每基因封顶、冲突标签丢弃）；
   - 用 `vus-analyze batch --md-mode relax` 跑特征（每个 393 aa 约 25 s 本地 relax + 网络/下载；更大蛋白更久；500+500 条需规划批处理/并行/缓存）；
   - 运行 `calibrate_weights.py`，检查 ROC/PR/calibration、各 pLDDT 分层、基因分组折间方差；做**独立外部/时间切分**验证，不要只报 OOF；必要时做阈值再校准和特征简化（pLDDT 与 local mean 高度相关）。
   - 当前 `configs/` 不含真实权重；无权重时前端和 CLI 都显示“未校准/不输出概率”。

2. **实验 PDB + SIFTS：从可选交叉校验到自动优先选模（P4 后更新）**
   - 已补 `mapping/pdb.py` 与 `--pdb-id`：UniProt PDB 元数据/CIF 下载、PDBe SIFTS 映射、SIFTS 区间候选链、序列比对 + WT 熔断；真实 2OCJ 交叉校验通过（见 §4.2）。P4 的公开数据原型测试即使用该通路。
   - **仍缺**：自动从 UniProt PDB 列表按分辨率/覆盖/一致性选最佳实验结构并作为主建模来源；处理 altloc、缺失环、配体、金属离子、二硫键、翻译后修饰；PDB 主结构下 pLDDT 缺失时如何保留“不输出概率”门控（不能用 B-factor 冒充 pLDDT）。当前主结构/建模/评分仍基于 AlphaFold DB。

3. **稳定性预测（ΔΔG）**
   - 接入经许可/可复现的 ThermoMPNN/DDGun/FoldX（或用户提供的回调基准）；统一 sign 约定：正值=去稳定；单位/校准/不确定度进报告；
   - 在未接入前保持 N/A，不做隐性零值。

4. **Tier 2 MD 的真正生产化**
   - GPU 平台、显式水盒子效率、NPT 长时间平衡、至少 3 次独立重复、更长生产段与收敛检查；
   - 报告收敛/误差条，不把单轨迹单帧差异当结论；
   - 如无法承担，可改为“生成 GROMACS 输入包+SLURM 脚本，由用户上传超算”，回填轨迹时复用同一个 analyzer。

5. **模型与解释改进**
   - Histidine 互变异构/质子化可用 PROPKA 或恒定 pH MD 评估敏感性；报告不同质子化态是否改变关键氢键；
   - 位阻阈值 0.40 Å 边界样本（如本 R175H 的 0.40）应报告敏感性分析（例如 0.35/0.40/0.50）而不是单一硬二值；
   - 把 AlphaMissense/REVEL 多转录本取值改成与 MANE/UniProt 对齐，而不是数组最大值；当前明确仅列为外部参照；
   - 结构域 PAE 界面逻辑用真实结构域注释/域分割验证，当前“序列远端 Cα 接触”只是启发式线索。

---

## 7. 产物导航与复现命令

| 内容 | 位置 |
| --- | --- |
| 使用说明/架构/命令/限制 | `README.md` |
| 最终真实 R175H 报告 | `demo_outputs/tp53_r175h/reports/TP53_R175H_report.html` |
| 同次运行摘要（JSON，含参数/版本/警告） | `demo_outputs/tp53_r175h/reports/TP53_R175H_summary.json` |
| 最终 CLI 日志（relax / none） | `demo_outputs/tp53_r175h_cli.log` / `tp53_r175h_fast_cli.log` |
| 真实 rsID 拒绝 / MANE c.HGVS | `demo_outputs/rsid_check_cli.log` / `hgvs_check_cli.log` |
| 批量演示 | `demo_outputs/batch_demo/`、`batch_demo_cli.log` |
| Web 真实 HTTP 证据 | `demo_outputs/web_http_test.log`、`web_job_result.json` |
| Web 首页/报告 Chrome 截图 | `demo_outputs/web_home_final.png`、`tp53_r175h_report_top.png` |
| MD 技术冒烟（非生物结论） | `demo_outputs/md_smoke/` |
| 合成校准烟测（非真实性能） | `demo_outputs/synthetic_calibration_smoke/` |
| 自动测试代码 | `tests/`（75 非 live + 2 live） |
| 阈值 | `configs/thresholds.yaml` |
| 依赖锁定 | `requirements-lock.txt` |

```powershell
cd vus-analyzer
# 回归
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m pytest -m live -q tests\test_live_tp53.py
# 生成真实报告
.\.venv\Scripts\vus-analyze.exe analyze TP53 R175H --md-mode relax --work-dir demo_outputs\tp53_r175h
# 启动 Web
$env:VUS_WEB_WORK_DIR = "data/web"
.\.venv\Scripts\vus-web.exe --host 127.0.0.1 --port 8765
```

---

## 8. P4 生信原型脱敏演示交付物（后续补齐）

按补充的 P4 验收图完成；文件全部位于 `docs/p4/` 并推送 GitHub：

| P4 要求 | 交付物 | 核验要点 |
| --- | --- | --- |
| 1 张四步架构图（多库接口 → 结构映射 → 特征提取 → 报告） | `docs/p4/01_四步架构图.png`（3840×2160，16:9）/ `.pdf`（1 页） | 四步横向箭头；列出实际调用的 UniProt REST、NCBI ClinVar E-utilities、RCSB PDB + PDBe SIFTS、Ensembl VEP、MyVariant、AlphaFold DB；示例数字来自真实运行 |
| 1 页用 ClinVar 公开经典突变跑出的脱敏报告截图，标明“公开数据原型测试” | `docs/p4/02_公开数据原型测试_脱敏报告截图.png`（2246×1588，A4 横向）/ `.pdf`（1 页 A4 横向） | 顶部大字“公开数据原型测试”；题头/声明/页脚三处标注脱敏/公开数据/非临床；“TP53 p.Arg175His”为 ClinVar 经典公开阳性对照；3D 图为真实报告的 Chrome 实机截图；数值来自同次 `summary.json`（pLDDT 96.62、RSA 0.0316、位阻 1 vs 0、氢键 0→1、PAE 8，PDB 2OCJ 交叉校验 A:175=R） |
| 能独立调 PDB/UniProt/NCBI/ClinVar 接口做结构映射与多源数据整理 | `src/vus_analyzer/mapping/pdb.py`、`src/vus_analyzer/mapping/alphafold.py`、`src/vus_analyzer/retrieval/aggregator.py`；`--pdb-id 2OCJ`、`--hgvs ...`、`TP53 R175H` 入口 | `tests/test_pdb.py`（4 项）+ live 测试共 **75 + 2 passed**；真实 CLI 日志与摘要见 `demo_outputs/tp53_r175h_cli.log` / `summary.json`；公开接口版本进入报告血缘 |

- 生成源文件：`docs/p4/source/architecture.html`、`docs/p4/source/report_snapshot.html`；3D 视图裁剪来自 `demo_outputs/tp53_r175h_report_top.png`。PNG 与 PDF 均已核验为单页。
- 脱敏声明：仅使用公开数据库/结构与计算读数，无患者、样本、家庭或任何个人健康信息；原 HTML 报告与 JSON 摘要均为同次公开数据运行产物。
- 复现：`vus-analyze analyze TP53 R175H --md-mode relax --pdb-id 2OCJ --work-dir demo_outputs\\tp53_r175h`，然后按 `docs/p4/P4_交付说明.md` 的 Chrome headless 命令重新渲染。
- 解释边界：ClinVar 将 R175H 标为 Pathogenic 且为 expert-panel 3 星；它是流程验证的阳性对照，不是 VUS 诊断。结构分数未加载校准权重 → 不输出概率；ΔΔG N/A；所有输出仅供科研。

---

## 9. 一句话反馈

原方案最有价值的思想——**不要静默地将就**（不要让 WT 冒充 mutant、不要拿编号硬索引、不要给无序区一个看似精确的概率）——我们把它从注释变成了代码里的硬门、异常和可追溯的降级说明。平台作为科研原型已经可用、可测、可复现；但离“临床级/论文级通用工具”仍差真实基准校准、独立验证、PDB/SIFTS 主结构自动化、可靠 ΔΔG 与真正的长时 MD。任何把当前研究用分数当临床概率、或把合成/冒烟数字写成真实性能的表述，都应当被拒绝。

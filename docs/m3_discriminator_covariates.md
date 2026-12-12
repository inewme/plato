# M3 判别器协变量来源表（预注册要求：跑批 kernel 提交前独立 commit 登记）

冻结日期：2026-12-12。依据：docs/m3_preregistration.md §5（协变量 A/B 来源须在跑批 kernel 提交前以独立 commit 登记，逐器官带文献引文，**禁止使用本项目 M1–M3 自产结果**）。
本表冻结后与 docs/m3_preregistration.md 一同锁定；M3 跑批 kernel 内嵌数值必须与本表逐字一致，不得回改。

- 17 器官清单 = GSE132040 metadata `source name` 解析出的 tissue 值（MANIFEST 行 4；kernel 内以实际 metadata 值为准确认映射）。
- 协变量 A（成熟时间线）与 B（衰老签名强度）均为**跨器官序变量**——判别器统计为 Spearman 秩相关，只取序，不取值级精度。
- 所有文献为**外部已发表来源**（含教科书共识）；本项目 M1–M3 任何自产结果（评分、ΔBIC、拐点、器官排名观察值）一律未用于构造本表。

---

## §1 协变量 A：各器官已知成熟/发育完成年龄（月，雄性 C57BL/6 口径）

| organ | A（月） | 文献依据 | 精度备注 |
|---|---|---|---|
| bone | 5 | C57BL/6 骨量峰值 4–6 月龄（Glatt V et al., J Bone Miner Res 2007, PMID 17326315） | 4–6m 区间中值 |
| brain | 3 | 啮齿类脑发育延续至青春期后（P60–P90 级联成熟/髓鞘化持续）；发育期划分见 Semple BD et al., Dev Neurosci 2013, PMID 23392616 | 青春期结束 ~P60，突触/髓鞘细化延续 |
| heart | 1 | 心肌细胞 P7 细胞周期停滞（Puente BN et al., Cell 2014, PMID 24656472）；双核化完成 2–3 周（Soonpaa MH et al., Circ Res 1996, PMID 8633585） | 结构成熟 ~4 周 |
| kidney | 0.5 | 小鼠肾发生（nephrogenesis）P7–P10 完成（教科书共识：Hedrich HJ & Bullock G, The Laboratory Mouse, Academic Press 2004） | 出生后第一周 |
| liver | 1 | 断奶（P21）代谢适应 + 多倍体化/功能成熟 ~4 周（教科书共识，同上；断奶代谢成熟框架见 Henning SJ, Am J Physiol 1981, PMID 7234987） | 3–5 周 |
| lung | 1 | 肺泡化 P21 基本完成、微血管基质成熟延续至 ~P36（Burri PH, Biol Neonate 2006, PMID 16479129） | 3–5 周 |
| marrow | 1 | 造血场所切换出生前完成；骨髓细胞格局成年化 ~4 周（教科书共识） | 免疫谱系成熟较晚 |
| spleen | 1 | 边缘区/白髓结构成熟 ~P21（教科书共识；免疫成熟总览见 Chinn IK et al., Semin Immunol 2012, PMID 22560612） | 3–5 周 |
| WBC | 2 | 外周淋巴亚群成年化分布 ~6–8 周（教科书共识；胸腺退化背景见 Chinn IK et al. 2012 同上） | 免疫格局成熟最晚段之一 |
| pancreas | 1 | 内分泌区/β 细胞成熟 P21–P30（教科书共识） | 断奶后重塑 |
| skin | 1.5 | 毛囊形态发生 ~P16 完成、首个毛周期 telogen P21–25（Müller-Röver S et al., J Invest Dermatol 2001, PMID 11286617） | 表皮屏障更早，取毛周期口径 |
| small intestine | 1 | 断奶（P21）肠道适应与酶表达成熟（Henning SJ, Am J Physiol 1981, PMID 7234987） | 3–4 周 |
| muscle | 1.5 | 成年肌纤维型格局确立 ~4–5 周（Schiaffino S & Reggiani C, Physiol Rev 2011, PMID 21527771） | 肌肉质量增长持续但"型别成熟"在此 |
| BAT | 0.5 | 棕脂出生即具产热结构，交感/解偶联功能成熟 2–3 周（Cannon B & Nedergaard J, Physiol Rev 2004, PMID 15077103） | 最早熟器官之一 |
| GAT | 1.5 | 白脂出生后 P2–P8 才启动脂肪发生；性腺周脂肪沉积成熟偏晚（Wang QA et al., Nat Methods 2013, PMID 23852517） | 4–6 周 |
| SCAT | 1 | 同上（Wang QA et al. 2013）：皮下周脂发育启动与扩展 | 4–6 周 |
| MAT | 1 | 同上（Wang QA et al. 2013）：肠系膜周脂 | 4–6 周 |

A 序（升序，Spearman 用序不取值级）：BAT(0.5) ≈ kidney(0.5) < heart(1) ≈ liver(1) ≈ lung(1) ≈ marrow(1) ≈ spleen(1) ≈ pancreas(1) ≈ small intestine(1) ≈ SCAT(1) ≈ MAT(1) < skin(1.5) ≈ muscle(1.5) ≈ GAT(1.5) < WBC(2) < brain(3) < bone(5)。
**晚熟器官 = brain、bone（WBC 次之）——判别器解释②（成熟尾迹）的排序性预测**。

## §2 协变量 B：各器官衰老签名强度（文献来源的器官衰老速率/易感性排序）

序尺度：1 = 衰老签名最强/最早，5 = 最弱/最晚；同序 = 并列。依据为各器官衰老易感性的**独立文献**（非本项目数据叙述）。

| rank | organ | 文献依据 |
|---|---|---|
| 1 | WBC、marrow、spleen | 胸腺退化自 ~4–6 周龄即开始、免疫衰老早发且显著（Chinn IK et al., Semin Immunol 2012, PMID 22560612） |
| 2 | skin、bone | 皮肤表皮变薄/创伤愈合延迟（老年皮肤生物学教科书共识；毛周期口径 Müller-Röver 2001 同 §1）；骨峰值 4–6 月后骨量持续流失（Glatt V et al., J Bone Miner Res 2007, PMID 17326315） |
| 3 | muscle、BAT、small intestine | 肌少症 24 月龄起显著（小鼠 sarcopenia 时序教科书共识；纤维型框架 Schiaffino & Reggiani 2011 同 §1）；棕脂增龄性"白化"/产热衰减（Cannon & Nedergaard 2004 同 §1）；肠干细胞增龄性功能下降、Wnt 响应衰减（Nalapareddy K et al., Nat Commun 2018, PMID 30514882） |
| 4 | kidney、lung、GAT、SCAT、MAT | 肾小球滤过增龄性中度下降、肺弹性回缩/肺泡扩大（老年器官生理教科书共识）；脂肪组织增龄性炎症与巨噬浸润、脂库重塑（老年脂肪生物学教科书共识；脂肪发生框架 Wang QA et al. 2013 同 §1） |
| 5 | heart、brain、pancreas、liver | 心肌肥厚与心功能衰退晚期才显著（Cannon & Nedergaard 框架同 §1 的对照口径 + 教科书共识）；脑/胰腺增龄性变化中度且晚发（教科书共识）；**肝最耐受**——再生能力保留（教科书共识；与免疫/皮肤/骨对照） |

B 序（弱→强）：liver(5) ≈ heart(5) ≈ brain(5) ≈ pancreas(5) < kidney(4) ≈ lung(4) ≈ GAT(4) ≈ SCAT(4) ≈ MAT(4) < muscle(3) ≈ BAT(3) ≈ small intestine(3) < skin(2) ≈ bone(2) < WBC(1) ≈ marrow(1) ≈ spleen(1)。
**易老器官 = 免疫三席（WBC/marrow/spleen）、皮肤、骨——判别器解释①（衰老速度）的排序性预测**。

## §3 循环性风险声明（如实登记）

- 协变量 A/B 的文献依据全部为**数据集外部**来源。本项目数据主源（GSE132040）的原始论文（Schaum N et al., Nature 2020, PMID 32669715）含逐器官衰老叙述，本表**未采用**其任何器官排序结论，以避免判别器-数据同源循环。
- 教科书共识条目（kidney/lung/adipose/immune 格局等）无单篇精确量化，登记为序数并列，判别器只取序。
- §1 值级列仅供审计阅读；统计只用 rank。

## §4 用法（与 kernel 的绑定规则）

1. M3 跑批 kernel 内嵌 `COV_A` / `COV_B` 两 dict（organ → 值），数值与 §1/§2 逐字一致；kernel 日志打印全表供核对。
2. 判别器输入 = 各器官 t2（衰老起点）bootstrap 95% CI 中点（仅内部输入，不对外作点估计）；CI 不可估器官退出判别器并计数。
3. 统计：t2 中点 vs A rank、vs B rank 的 Spearman ρ；器官置换检验 B=10000、seed=20261211、双侧。判定规则按 m3_preregistration.md §5 四分支表，冻结不回改。
4. 器官名映射：kernel 以 GSE132040 metadata 实际 tissue 字符串为准（Liver/Brain/Bone/Kidney/...），与本表 organ 名一一对应；metadata 中未出现的器官如实缺记。

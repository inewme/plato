# P3 α 条件映射模块：17 器官 aging 轨迹 + 发育侧参考（COV_A）→
# "成熟贡献比例 α → 隐含衰老起点"条件区间表
#
# 依据：docs/plan_amendment_v2.md §5 P3；判别器协变量 COV_A（docs/m3_discriminator_covariates.md，
# commit 2578ed1 冻结）；M3 雄性主推断结果 results/m3_atlas_batch/。
#
# 【不可辨识声明——全文铁律】
# 1. α 无法从 bulk 数据辨识（观测 = α·成熟贡献 + 衰老贡献，单方程两未知）。
# 2. 本表不是区间估计：t0(α) 是"若把观测轨迹按比例 α 分给成熟、其余分给衰老"这一
#    重叠假设下的隐含纯衰老零点，仅量化重叠假设的影响量级。
# 3. 与 M3 判别器"不可判"分支（可用器官 1<6，预注册 §5）衔接：成熟完成点解释与
#    衰老速度解释并存如实报告；本表不改判任何一方的证据等级。
# 4. 基线定义：rank_score=0 为"无衰老轴信号"点（singscore 型 hi/lo 秩均值之差的自然零点），
#    S(A*) 取拟合水平 ŷ(A*)（α=0 时 t0 即线性外推零点；α→1 时 t0→A*）。
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCORES = os.path.join(ROOT, "results", "m3_atlas_batch", "atlas_bulk_scores_per_sample.csv")
VERDICTS = os.path.join(ROOT, "results", "m3_atlas_batch", "atlas_structure_verdicts.csv")
OUTDIR = os.path.join(ROOT, "results", "m3_alpha_mapping")
os.makedirs(OUTDIR, exist_ok=True)

# COV_A 成熟时间线（月；commit 2578ed1 冻结，与 m3_atlas.py 内嵌数值逐字一致）
COV_A = {
    "bone": 5.0, "brain": 3.0, "heart": 1.0, "kidney": 0.5, "liver": 1.0,
    "lung": 1.0, "marrow": 1.0, "spleen": 1.0, "WBC": 2.0, "pancreas": 1.0,
    "skin": 1.5, "small_intestine": 1.0, "muscle": 1.5, "BAT": 0.5,
    "GAT": 1.5, "SCAT": 1.0, "MAT": 1.0}
ALPHAS = [0.0, 0.2, 0.4, 0.6]

scores = pd.read_csv(SCORES)
verdicts = pd.read_csv(VERDICTS)
main = verdicts[verdicts.role == "main"]
scores = scores[scores.sex == "M"].copy()  # 雄性主推断（M3 口径）

# 肝：M3 唯一单转折（t2 冻结内部中点，来自 verdicts 表）
liver_t2 = float(main.loc[(main.organ == "liver") & (main.sex == "M"),
                          "t2_midpoint_internal"].iloc[0])
print(f"liver frozen t2 (internal midpoint, verdicts table) = {liver_t2} m", flush=True)


def ols(x, y):
    X = np.column_stack([np.ones_like(x), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return beta[0], beta[1]


def seg_design(x, breaks):
    cols = [np.ones_like(x), x]
    for t in breaks:
        cols.append(np.maximum(x - t, 0.0))
    return np.column_stack(cols)


rows = []
for organ in sorted(COV_A):
    g = scores[scores.organ == organ].sort_values("age_months")
    x = g["age_months"].values.astype(float)
    y = g["aging_score"].values.astype(float)
    A_star = COV_A[organ]
    t_min = float(x.min())
    n_obs = len(x)

    if organ == "liver":
        # 两段分段拟合（断点冻结为 verdicts 表 t2 内部中点）；A*=1.0 < t2 → 用第一段斜率
        beta = np.linalg.lstsq(seg_design(x, [liver_t2]), y, rcond=None)[0]
        s_at = float(beta[1] + beta[2] * (A_star > liver_t2))  # A*<t2 → 段1斜率
        yhat_A = float(beta[0] + beta[1] * A_star + beta[2] * max(A_star - liver_t2, 0.0))
        slope_note = f"seg1 of 1-break fit (t2={liver_t2} m frozen)"
    else:
        b0, s_lin = ols(x, y)
        s_at = float(s_lin)
        yhat_A = float(b0 + s_lin * A_star)
        slope_note = "linear fit (monotonic organ)"

    if s_at <= 0 or not np.isfinite(s_at):
        row = {"organ": organ, "A_star_months": A_star, "slope_used": s_at,
               "S_A_star": np.nan, "t_min_months": t_min, "n_obs": n_obs,
               "slope_source": slope_note, "mapping": "undefined (slope<=0)"}
        for a in ALPHAS:
            row[f"t0_alpha_{a}"] = np.nan
        rows.append(row)
        continue

    S = yhat_A  # rank_score 自然零点（无信号）之上的观测水平
    row = {"organ": organ, "A_star_months": A_star, "slope_used": round(s_at, 2),
           "S_A_star": round(S, 2), "t_min_months": t_min, "n_obs": n_obs,
           "slope_source": slope_note}
    for a in ALPHAS:
        t0 = A_star - (1 - a) * S / s_at
        row[f"t0_alpha_{a}"] = round(float(t0), 2)
    rows.append(row)

df = pd.DataFrame(rows)
df["alpha_identifiable"] = False
df["mapping_role"] = ("conditional sensitivity of overlap assumption; NOT an interval estimate; "
                      "discriminator inestimable (usable organs 1<6)")
df.to_csv(os.path.join(OUTDIR, "alpha_mapping_table.csv"), index=False)

pd.set_option("display.width", 200)
print("\n== alpha conditional mapping (male main inference; months) ==", flush=True)
print(df.to_string(index=False), flush=True)
print("\n边界行为：alpha=0 → t0=线性外推零点（全部观测变化视为衰老）；"
      "alpha→1 → t0→A*（全部观测变化视为成熟）。中间 α 线性插值。", flush=True)
print("铁律重申：α 不可辨识；本表不是区间估计；与判别器'不可判'衔接，两解释并存。", flush=True)
print("DONE", flush=True)

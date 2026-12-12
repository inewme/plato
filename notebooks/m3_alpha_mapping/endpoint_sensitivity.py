# 项6：完成点 leave-one-endpoint-out 敏感性（查表计算，无随机性）
# 端点窗口全部取自 docs/literature_anchored_interval.md §2/§3/§7 已注册值
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "results", "m3_alpha_mapping")

MOUSE = {"CYP_activity": 0.83, "albumin": 1.17, "visual_acuity": 1.03, "PFC_cognition": 2.00}
HUMAN = {"clotting_VK": 0.5, "albumin": 1.0, "CYP3A4": 2.0, "CYP2C9_linear": 12.0,
         "visual_acuity": 6.0, "executive_function": 20.0}
HUMAN_STRUCT = 25.0  # 结构成熟口径变体


def loo(table, label):
    rows = []
    full = max(table.values())
    for dropped in [None, *table]:
        subset = {k: v for k, v in table.items() if k != dropped}
        t = max(subset.values())
        rows.append({"species": label, "dropped": dropped or "(none)",
                     "T_star": t,
                     "delta_vs_full": round(t - full, 2),
                     "next_last_endpoint": max(subset, key=subset.get) if dropped else "(full set)"})
    return rows


rows = loo(MOUSE, "mouse") + loo(HUMAN, "human")
rows.append({"species": "human", "dropped": "(structural-maturity variant, full set)",
             "T_star": HUMAN_STRUCT, "delta_vs_full": HUMAN_STRUCT - max(HUMAN.values()),
             "next_last_endpoint": "(variant band)"})
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "endpoint_sensitivity.csv"), index=False)
pd.set_option("display.width", 160)
print(df.to_string(index=False))
print("\n解读：T* 对中间端点冗余（去掉不变），对末位端点 100% 敏感（去掉即塌缩到次末）——"
      "完成点是预注册端点集的泛函，此依赖关系如实暴露而非掩盖。", flush=True)

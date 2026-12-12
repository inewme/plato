# 生成 Kaggle utility kernel 的单文件资产包 plato_assets.py。
#
# 背景（偏正经办 #9）：本机到 www.googleapis.com（Kaggle CLI blob 上传通道）不可达，
# `kaggle datasets create` 无法从本机执行；而 `kaggle kernels push`
# 走 api.kaggle.com，M1 v1-v9 已验证可用。故 plateau 模块 + 肝基因集
# 以单文件 utility kernel 形式发布，M2 分析 kernel 通过 kernel_sources 挂载 import。
#
# 重新生成：python notebooks/m2_assets_kernel/gen_assets.py
#   （plateau/ 模块或 axis2 基因集更新后须重生成并重新 push utility kernel）
import os
import re

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
AXIS2_GS = r"D:\code\bioinformatics\axis2\kaggle_closedloop\results\liver_axes\genesets_liver"

FILES = [  # (repo 相对路径, 内部相对导入行需删除)
    ("plateau/scoring_reuse.py", None),
    ("plateau/segmented.py", None),
    ("plateau/bayes_cp.py", r"^from \.segmented import .*$"),
    ("plateau/inference.py", r"^from \.segmented import .*$"),
]

HEADER = '''"""plato_assets：plateau 模块 + 肝基因集的单文件 utility kernel。

【生成物，勿手改】由 plato 仓库 notebooks/m2_assets_kernel/gen_assets.py 生成：
- plateau/scoring_reuse.py, segmented.py, bayes_cp.py, inference.py 平铺拼接
  （内部相对导入已去除——同模块内定义直接可见）
- 肝基因集来自 axis2 kaggle_closedloop/results/liver_axes/genesets_liver/
  （stage 2 锁定交付物，只读复用，计划 §九）

修改共享实现须经 axis2 侧评审+用户批准；plateau 模块更新后须重新生成本文件并 push。
"""

'''

parts = [HEADER]
for rel, drop_re in FILES:
    src = (REPO + "/" + rel).replace("\\", "/")
    txt = open(src, encoding="utf-8").read()
    # 去掉文件级 docstring（保留各自模块头注释的一部分即可：拼接后统一用 HEADER）
    txt = re.sub(r'\A"""[\s\S]*?"""\s*', "", txt, count=1)
    if drop_re:
        txt = re.sub(drop_re, "# (moved to single-module scope)", txt, flags=re.M)
    parts.append(f"\n# {'=' * 72}\n# from plateau/{os.path.basename(rel)}\n# {'=' * 72}\n")
    parts.append(txt)

parts.append("\n\n# " + "=" * 72 + "\n# 肝基因集（axis2 stage 2 锁定交付物，只读复用）\n# " + "=" * 72 + "\n")

def load_gs(name):
    df = pd.read_csv(f"{AXIS2_GS}\\{name}.csv")
    return df["gene"].astype(str).tolist()

for name in ("functional_markers", "aging_high", "aging_low"):
    genes = load_gs(name)
    assert len(genes) == len(set(genes)), f"{name}: duplicate genes"
    parts.append(f"{name.upper()} = {genes!r}\n")

out = os.path.join(HERE, "plato_assets.py")
open(out, "w", encoding="utf-8").write("".join(parts))
print("written", out, len("".join(parts)), "chars")

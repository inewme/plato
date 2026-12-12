"""评分函数——dualaxis.scoring 的逐位移植（只读复用，计划 §九）。

来源：axis2/dualaxis/scoring.py（stage 2/3 kernel 实现逐位一致口径）。
本文件为 verbatim 复制，仅加来源说明；修改共享实现须经 axis2 侧评审+用户批准。
M2 使用面：norm_log（CP10K+log1p）+ rank_score（singscore 型列内秩评分）。
"""

import numpy as np


def norm_log(mat):
    """CP10K + log1p。输入 genes × samples 计数矩阵。"""
    mat = np.asarray(mat, dtype=np.float64)
    lib = np.maximum(mat.sum(axis=0), 1)
    return np.log1p(mat / lib * 1e4).astype(np.float32)


def rank_score(mat_log, gene_names, hi, lo=None):
    """singscore 型列内秩评分：hi 集秩均值 − lo 集秩均值（各减秩中心）。

    检测数（>0 表达）<5 的集合计 0（阶段 2 定稿口径）；全基因零检测计 NaN。
    """
    gene_names = list(gene_names)
    if len(gene_names) != mat_log.shape[0]:
        raise ValueError(f"gene_names ({len(gene_names)}) != matrix rows "
                         f"({mat_log.shape[0]}); matrix must be genes x samples")
    hi_set, lo_set = set(hi), set(lo or [])
    hi_idx = np.array([i for i, g in enumerate(gene_names) if g in hi_set], dtype=int)
    lo_idx = np.array([i for i, g in enumerate(gene_names) if g in lo_set], dtype=int)
    out = np.empty(mat_log.shape[1])
    for j in range(mat_log.shape[1]):
        v = mat_log[:, j]
        det = v > 0
        ndet = int(det.sum())
        if ndet == 0:
            out[j] = np.nan
            continue
        order = np.argsort(v[det], kind="stable")
        rr = np.empty(ndet, dtype=np.float32)
        rr[order] = np.arange(1, ndet + 1, dtype=np.float32)
        ranks = np.full(len(v), np.nan, dtype=np.float32)
        ranks[det] = rr
        center = (ndet + 1) / 2
        s_hi = s_lo = 0.0
        if len(hi_idx):
            hd = det[hi_idx]
            if hd.sum() >= 5:
                s_hi = float(np.mean(ranks[hi_idx][hd])) - center
        if len(lo_idx):
            ld = det[lo_idx]
            if ld.sum() >= 5:
                s_lo = float(np.mean(ranks[lo_idx][ld])) - center
        out[j] = s_hi - s_lo
    return out

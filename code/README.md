# code/

**172 个脚本。两种来源：**

| 目录内容 | 来源 | 产生 |
|---|---|---|
| `tool.py`, `ngb.py`, `fast2.py`, `run1–6.py`, `weights.py`, `bigscale.py`, `fourvar*.py`, … | 服务器（128 核） | §2–§4 的主表 |
| `acf_table.py`, `sa_fast.py`, `sweep_alpha.py`, `subset_test.py`, `cross_test.py`, `diag3*.py`, `model_acf.py`, … | 本机（6 核 iPhone） | §5.8–§5.11 的模型与定位 |

## 标记

有七个文件带文件头标记，**不可用于引用**：

```
[SUPERSEDED]  tern_np.py       精度崩溃，用 tern_np2.py
              poly_run.py      s3 缺 ∏_{p∤N}，且把奇数 N 喂给二元
              zeta_exp.py      只有 Riemann–Siegel 主项，零点不准，用 zeta_exp2.py
[WITHDRAWN]   direct_kernel.py  核非正定，结论作废
[UNUSABLE]    haw_corr.py       合数模数使主项公式不成立
              charset.py        生成元有依赖关系，得 64 个而应为 8 个
[BUGGY]       n0scan.py         算的是 c(LAG) 不是滞后 LAG 的自相关
```

## 复现入口

```bash
python3 code/est_test.py         # §5.13：T1 的七个变体（方差稳定化/秩/截尾/半窗/定相对宽度/绝对误差/零假设）
python3 code/odd_test.py         # §5.14：算术这条的符号与尺度界（读 data/cmw_12000_*.npy，M=47000）
python3 code/odd_hi.py           # §5.15：mod 30030 阶梯 + 整除模型 + PSD 界（线程并行；本机不能 fork）
python3 code/hscan.py            # §5.9(iii) 的 h 扫描 + 分块 bootstrap（§5.12 用的 h=2 零）
python3 code/zero_h.py           # §5.12(i) 零点模型的 c_z(h)，无拟合
python3 code/budget.py           # §5.12(ii) 确定性 f(N) 的方差预算
python3 code/acf_table.py        # §5.10 / §5.10.1 的 25 个值（读 data/cmw_12000_*.npy）
python3 code/diag3.py            # 功率谱
python3 code/diag3b.py           # 切片 + gcd 分组
python3 code/subset_test.py      # Δ_A 回归（§5.10.1b）
python3 code/check_tables.py     # 论文表格结构与中英一致性
sh      code/make_cmw.sh         # 重建 data/cmw_12000_*.npy
```

## 一篇论文的价值判断

`AUDIT.md`（仓库根）记录了审计出的 42 项代码缺陷、24 项修复、和 4 篇被撤回的结论。
**其中 3 个是我自己在这份 `code/` 目录里产生后又自己发现的 bug**（`model_acf.py` 用了 `e` 不是 `ε`、
`n0scan.py` 算错了量、`subset_test.py` 的 NaN 初始化），都在注释里留了记录。

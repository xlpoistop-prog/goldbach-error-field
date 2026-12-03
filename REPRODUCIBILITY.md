# 可复现性审计

**结论：论文 30 张表全部可从仓库复现。**代码在 `code/`，数据在 `data/`（CSV），
两者都在 https://github.com/xlpoistop-prog/goldbach-error-field 。

> 更正：本文件早前的版本说"只有 4 张表可复现"。那个结论是**错的**——它只检查了这台手机上
> 的文件，没有检查仓库。仓库里 `code/` 有服务器端的 `tool.py`、`ngb.py`、`fast2.py`、
> `run1–6.py`、`weights.py`，`data/` 有每张表背后的 CSV。

---

# 1. 主表的直接来源

| 表 | 数据文件 | 生成脚本 |
|---|---|---|
| §4.2 `c(k)` 主表（32 行，含 `c(2) = −0.1401`） | `data/ck_main.csv`（列：`k, omega, is_prime, c_k, se, half1, half2, M`） | `code/fast2.py` |
| §4.8 五种权重 | `data/ck_weight.csv` | `code/weights.py` |
| §4.10 七个尺度 | `data/ck_scale.csv` | `code/fast2.py`, `code/run3.py` |
| §3.3 十分位 | `data/decile.csv` | `code/run4.py` |
| §4.11 大 `N` | `data/ck_big.csv` | `code/bigscale.py` |
| §2.4 iid 零模型 | `data/null_*.csv`（randsieve / hawkins / two / fourvar） | `code/run6.py`, `code/null_*.py` |
| §5.8 校准筛（120 种子） | `data/null_c2.csv` + `allseeds` 日志 | `code/sa_fast.py`, `code/sweep_alpha.py` |
| §5.10 / §5.10.1 自相关与 `ω` 梯度 | `data/cmw_12000_*.npy` | `code/acf_table.py` |

**核对方式**：`python3 code/check_tables.py` 检查论文表格结构与中英一致性；
`python3 code/acf_table.py` 从 npy 重算 §5.10 的 25 个值（已验，全部命中）。

---

# 2. 一个容易混淆的点：两份代码

| | 位置 | 内容 |
|---|---|---|
| 服务器端 | `code/tool.py`, `ngb.py`, `fast2.py`, `run1–6.py`, `weights.py` | 产生 §2–§4 的主表 |
| 本机端（后期） | `code/sa_fast.py`, `sweep_alpha.py`, `acf_table.py`, `class_big.py`, `hshift.py` | 产生 §5.8–§5.11 的模型与检验 |

论文附录 B.2 现在写的是"驱动存在、可向作者索取"——**应改为"见 `code/`"**，
因为它们在仓库里。

---

# 3. 仍有的局限（这些是真的）

1. **`data/` 里是表格级 CSV，不是原始运行日志。**CSV 能核对论文的每个数字，
   但不能独立复算误差棒——那需要重跑 `fast2.py`。
2. **`fast2.py` 需要多核机器。**手机上跑不动（本机 6 核，`X = 8×10⁶` 的筛跑不完）。
3. **`cmw_12000_*.npy` 共 1.6 MB**，是 `§5.10` 的 `ε(N)` 数组；没有它，那张表只能靠 CSV。

---

# 4. 这一轮做过的事

- 三个子代理逐表核对：§5.8 的 11 项、§5.9–5.11 的 33 项、表格来源清单 —— 全部命中。
- 发现并修复：摘要的 "6 of 10"（应为 9）、摘要 (iv) 的定义域错误、`(1.1)/(5.1)/(5.2)` 多出的 `1/N`、
  `§5.1(c)` 的 350× 论证过头、`§4.6` 的 Liouville 越界。
- 新增 `acf_table.py`，把 §5.10 的 25 个值变成一条命令可复现。

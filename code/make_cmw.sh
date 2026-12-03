#!/bin/sh
# 生成 data/cmw_12000_*.npy —— §5.10 的 eps(N) 数组。
#
#   N in [12000, 12000+2*2000) ?  不，这里 M 是窗口内偶数个数的一半步数：
#   脚本内部 Ns = arange(N0, N0+2M, 2)，故 M=50000 给出 50000 个 N，
#   N in [12000, 112000)。要得到论文的 10^5 个点、N in [12000, 211998]，
#   用 M=100000，分 6 段并行。
#
# 用法:  sh code/make_cmw.sh
set -e
N0=12000
M=100000
NP=6
for p in 0 1 2 3 4 5; do
    python3 code/cm_worker.py $N0 $M $p $NP &
done
wait
# 合并成单个 csv（可选，便于查看）
python3 - <<'PY'
import numpy as np, glob
fs = sorted(glob.glob('cmw_12000_*.npy'))
a = np.concatenate([np.load(f) for f in fs])
a = a[np.argsort(a[:, 0])]
print(f"{len(a)} 行, N ∈ [{int(a[:,0].min())}, {int(a[:,0].max())}]")
np.save('data/cmw_12000_all.npy', a)
PY
echo "把 cmw_12000_*.npy 移到 data/ 即可"

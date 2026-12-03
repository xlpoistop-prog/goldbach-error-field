#!/usr/bin/env python3
"""论文表格一致性检查。
用法: python3 check_tables.py [--data]
  --data  额外检查论文数字是否能在本地 *.log 里找到
"""
import re, sys, glob, os

def norm(s): return s.replace('−','-').replace('–','-').replace('－','-')
def nums(s): return set(re.findall(r'-?\d+\.\d+', norm(s)))

def tables(fn):
    s=open(fn,encoding='utf-8').read().split('\n'); out=[]; i=0; title=''
    while i<len(s):
        if s[i].startswith('#'): title=s[i].lstrip('# ').strip()
        if s[i].startswith('|') and i+1<len(s) and set(s[i+1].replace('|','').replace('-','').replace(':','').strip())<=set():
            hdr=[c.strip() for c in s[i].strip().strip('|').split('|')]; i+=2; rows=[]
            while i<len(s) and s[i].startswith('|'):
                rows.append([c.strip() for c in s[i].strip().strip('|').split('|')]); i+=1
            out.append((title,hdr,rows))
        else: i+=1
    return out

def main():
    en='PAPER-EN.md'; zh='PAPER-ZH.md'
    fail=0
    for f in (en,zh):
        if not os.path.exists(f): print(f"缺文件 {f}"); fail=1; continue
        for t,h,r in tables(f):
            if not r: continue
            w=max(len(h), max((len(x) for x in r), default=0))
            bad=[x for x in r if len(x)!=w]
            if bad:
                print(f"✗ {f} [{t}] 列数不一致: 表头 {len(h)}, 数据 {[len(x) for x in r][:5]}"); fail=1
    print(f"{'✗ 表格结构有问题' if fail else '✓ 表格结构全部一致'}")

    # 中英文数值交叉
    if os.path.exists(en) and os.path.exists(zh):
        en_all=nums(open(en,encoding='utf-8').read())
        miss_total=0
        for t,h,r in tables(zh):
            zn=nums(' '.join(' '.join(x) for x in r))|nums(' '.join(h))
            miss=[x for x in zn if x not in en_all]
            # 过滤节号（如 4.10）
            miss=[m for m in miss if not re.fullmatch(r'-?[1-9]\.\d{1,2}', m)]
            if miss:
                print(f"✗ 中文表 [{t[:40]}] 有英文里没有的数值: {miss[:5]}"); miss_total+=1
        print(f"{'✗ 中英文数值不同步' if miss_total else '✓ 中英文表数值一致'}")

    # 可选：论文数字 vs 本地日志
    if '--data' in sys.argv:
        logs=' '.join(open(f,encoding='utf-8',errors='ignore').read() for f in glob.glob('*.log'))
        logs=norm(logs)
        checked=0; found=0
        for t,h,r in tables(en):
            for row in r:
                for v in nums(' '.join(row)):
                    checked+=1
                    if v in logs: found+=1
        print(f"\n本地日志覆盖: {found}/{checked} = {100*found/max(checked,1):.0f}% 的论文数值能在 *.log 里找到")
        print("（低于 80% 说明大量数字来自服务器，本地不可复现）")
    return fail

if __name__=='__main__': sys.exit(main())

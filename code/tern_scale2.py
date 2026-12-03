exec(open('tern_np2.py').read().split('N0=4000')[0])
print(f"{'N0':>7} {'M':>5} {'bin sanity':>11} {'bin c(3)':>9} {'ter sanity':>11} {'ter c(3)':>9}")
for N0,CNT in [(2000,700),(4000,700),(8000,600),(16000,500),(32000,400)]:
    Ns=[N0+1+2*i for i in range(CNT)]
    Ns2=[2*N for N in Ns]
    bm=np.array([s2(N)*N*CP for N in Ns2]); bv=np.array([R2w(N) for N in Ns2])
    bs=bm.sum() and bv.sum()/bm.sum()
    bZ=zs(bm-bv); bk=np.array([s2(3*N)*3*N*CP for N in Ns2]); bvk=np.array([R2w(3*N) for N in Ns2])
    bc=float((bZ*zs(bk-bvk)).mean())
    tm=np.array([s3(N)*N*N*I3 for N in Ns]); tv=np.array([R3w(N) for N in Ns])
    ts=tv.sum()/tm.sum(); tZ=zs(tm-tv)
    tk=np.array([s3(3*N)*(3*N)**2*I3 for N in Ns]); tvk=np.array([R3w(3*N) for N in Ns])
    tc=float((tZ*zs(tk-tvk)).mean())
    print(f"{N0:7d} {CNT:5d} {bs:11.5f} {bc:+9.4f} {ts:11.5f} {tc:+9.4f}",flush=True)

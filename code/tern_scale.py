exec(open('tern_np2.py').read().split('N0=4000')[0])
def run(N0,CNT,k=3):
    Ns=[N0+1+2*i for i in range(CNT)]
    main=np.array([s3(N)*N*N*I3 for N in Ns]); val=np.array([R3w(N) for N in Ns])
    san=val.sum()/main.sum()
    Z=zs(main-val)
    mk=np.array([s3(k*N)*(k*N)**2*I3 for N in Ns]); vk=np.array([R3w(k*N) for N in Ns])
    return san, float((Z*zs(mk-vk)).mean())
print(f"{'N0':>7} {'M':>6} {'sanity':>8} {'ternary c(3)':>13} {'noise':>7}")
for N0,CNT in [(2000,700),(4000,700),(8000,600),(16000,500),(32000,400)]:
    san,c3=run(N0,CNT)
    print(f"{N0:7d} {CNT:6d} {san:8.5f} {c3:+13.4f} {1/np.sqrt(CNT):7.4f}",flush=True)

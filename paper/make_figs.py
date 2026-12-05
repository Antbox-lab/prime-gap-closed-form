import numpy as np, matplotlib, glob
matplotlib.use('Agg'); import matplotlib.pyplot as plt
D='/home/user/Doubao/chats/prime-gap-closed-form/data/'
O='/home/user/Doubao/chats/prime-gap-closed-form/paper/figures/'
# 3.0-version per-segment results written by scripts/s460_segver.py
segs=[('seg3_357_cdf100.npz','1-3e9'),('seg3_443.npz','3-6e9'),('seg3_445_6.npz','6-9e9'),
      ('seg3_445_9.npz','9e9-1e10'),('seg3_457_10.npz','1e10-1.3e10')]
cols=['#1b3b6f','#2e7d6b','#c07a1e','#8e3b46','#5b4b8a']
plt.rcParams.update({'font.size':9,'axes.linewidth':0.8,'figure.dpi':170})

fig,(ax,ax2)=plt.subplots(1,2,figsize=(9.2,3.8),gridspec_kw={'width_ratios':[1.25,1]})
for i,(f,lab) in enumerate(segs):
    d=np.load(D+f); G=d['G']; ob=d['obs']; mo=d['mod']; L=float(d['L'])
    ax.plot(G/L,mo,color=cols[i],lw=1.2,label=f'L={L:.1f}')
    ax.plot(G/L,ob,'o',color=cols[i],ms=2.0,mfc='none',mew=0.6)
ax.set_xlabel(r'$G/L$'); ax.set_ylabel(r'$\mathrm{CDF}(G)$')
ax.set_title('Five segments collapse onto one curve\nafter scaling by each own L',fontsize=9)
ax.legend(fontsize=6.2,frameon=False,loc='lower right'); ax.grid(alpha=.25,lw=.5)
# right: -ln(1-CDF) vs G/L -> straight if exponential
for i,(f,lab) in enumerate(segs):
    d=np.load(D+f); G=d['G']; ob=d['obs']; L=float(d['L'])
    y=-np.log(1-ob)
    ax2.plot(G/L,y,color=cols[i],lw=1.0)
gg=np.linspace(0,9,100); ax2.plot(gg,0.6601618*gg,'k--',lw=.9,label=r'$C_2\,G/L$')
ax2.set_xlabel(r'$G/L$'); ax2.set_ylabel(r'$-\ln[1-\mathrm{CDF}]$')
ax2.set_title('Exponential tail, measured slope $\\approx1.22$\n$=C_2\\times1.85$, the $\\sum S(k)$ density',fontsize=9)
ax2.legend(fontsize=6.8,frameon=False); ax2.grid(alpha=.25,lw=.5); ax2.set_xlim(0,9)
fig.tight_layout(); fig.savefig(O+'fig1_cdf.png'); plt.close(fig)

fig,ax=plt.subplots(figsize=(6.4,4.2))
d=np.load(D+'seg3_357_cdf100.npz'); G=d['G']; ob=d['obs']; mo=d['mod']
pk_o=np.diff(np.concatenate([[0],ob])); pk_m=np.diff(np.concatenate([[0],mo]))
ax.semilogy(G,pk_m,'-',color='#1b3b6f',lw=1.4,label='closed form')
ax.semilogy(G,pk_o,'o',color='#c0392b',ms=2.6,mfc='none',mew=.8,label='census (1-3e9)')
for gg in (6,12,18):
    ax.annotate(f'g={gg}',(gg,pk_m[G==gg][0]),textcoords='offset points',xytext=(5,6),fontsize=7.5)
ax.set_xlabel('g'); ax.set_ylabel(r'$P(g)$')
ax.set_title('Gap PMF: only three modes, all with 3 | k\np(6)/p(4)=1.8093 vs 1.8085',fontsize=9.5)
ax.legend(fontsize=7,frameon=False); ax.grid(alpha=.25,lw=.5,which='both')
fig.tight_layout(); fig.savefig(O+'fig2_pmf.png'); plt.close(fig)

fig,ax=plt.subplots(figsize=(6.4,3.9))
for i,(f,lab) in enumerate(segs):
    d=np.load(D+f); G=d['G']; ob=d['obs']; mo=d['mod']
    ax.plot(G,(mo-ob)/ob*100,color=cols[i],lw=1.1,label=lab)
ax.axhline(0,color='k',lw=.7); ax.axvline(80,color='gray',ls=':',lw=.9)
ax.text(82,0.12,'G=80',fontsize=6.8,color='gray')
ax.set_xlabel('G'); ax.set_ylabel('relative residual (%)')
ax.set_title('Residual does not drift with x\nfive segments, one parameter list, L=21.4 to 23.2',fontsize=9.5)
ax.set_ylim(-0.25,0.25); ax.legend(fontsize=6.6,frameon=False,ncol=2); ax.grid(alpha=.25,lw=.5)
fig.tight_layout(); fig.savefig(O+'fig3_residual.png'); plt.close(fig)
print('figs ok')

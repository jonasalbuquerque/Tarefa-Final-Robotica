import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from programas import *
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": .3, "figure.dpi": 150})

vias, th, V, t, q, qd, qdd, cart = parte7()
deg = np.degrees

fig, ax = plt.subplots(3, 1, figsize=(6.2, 6.2), sharex=True)
for a, d, yl in zip(ax, (deg(q), deg(qd), deg(qdd)), (r"$\theta$ [graus]", r"$\dot\theta$ [graus/s]", r"$\ddot\theta$ [graus/s$^2$]")):
    for j in range(3): a.plot(t, d[:, j], label=rf"$\theta_{j+1}$")
    a.set_ylabel(yl)
    for k in range(1, 4): a.axvline(3*k, color="k", lw=.6, ls=":")
ax[0].legend(ncol=3, loc="upper center"); ax[2].set_xlabel("t [s]")
fig.tight_layout(); fig.savefig("figuras/juntas.pdf"); plt.close()


fig, ax = plt.subplots(2, 1, figsize=(6.2, 4.4), sharex=True)
ax[0].plot(t, cart[:, 0], label="x [m]"); ax[0].plot(t, cart[:, 1], label="y [m]"); ax[0].set_ylabel("posição [m]"); ax[0].legend(ncol=2)
ph = np.unwrap(np.radians(cart[:, 2])); ax[1].plot(t, np.degrees(ph), "C2"); ax[1].set_ylabel(r"$\phi$ [graus]"); ax[1].set_xlabel("t [s]")
for a in ax:
    for k in range(1, 4): a.axvline(3*k, color="k", lw=.6, ls=":")
fig.tight_layout(); fig.savefig("figuras/cartesiano_t.pdf"); plt.close()


fig, ax = plt.subplots(figsize=(5.2, 5.2))
ax.plot(cart[:, 0], cart[:, 1], "C0", lw=1.6, label="caminho da ferramenta")
idx = np.arange(0, len(t), 8)   
ax.quiver(cart[idx, 0], cart[idx, 1], np.cos(np.radians(cart[idx, 2])), np.sin(np.radians(cart[idx, 2])),
          angles="xy", scale=22, width=.003, color="C1", label=r"orientação $\phi$")
for k, v in enumerate(vias[:3]):
    ax.plot(v[0], v[1], "ks"); ax.annotate(f"P{k+1}", (v[0], v[1]), textcoords="offset points", xytext=(6, 6))
for k, ti in enumerate((0, 3, 6)):
    i = int(round(ti*40)); p1 = np.array([L1*np.cos(q[i, 0]), L1*np.sin(q[i, 0])]); p2 = kin(q[i])[:2, 2]
    ax.plot([0, p1[0], p2[0]], [0, p1[1], p2[1]], "-o", color="gray", lw=1, ms=3, alpha=.6)
ax.plot(0, 0, "k^"); ax.set_aspect("equal"); ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
ax.legend(loc="lower left", fontsize=8); fig.tight_layout(); fig.savefig("figuras/caminho_xy.pdf"); plt.close()


with open("trajetoria.txt", "w") as f:
    f.write("   t[s]      x[m]      y[m]    phi[graus]\n")
    for k in range(0, len(t), 8): f.write(f"{t[k]:7.2f} {cart[k,0]:9.3f} {cart[k,1]:9.3f} {cart[k,2]:11.2f}\n")
print(open("trajetoria.txt").read())
print("juntas nos pontos (graus):\n", deg(th)); print("pico |qd|", deg(np.abs(qd).max(0)), "pico |qdd|", deg(np.abs(qdd).max(0)))
print("coef cubicos seg1 j1:", cubcoef(th[0,0], th[1,0], V[0,0], V[1,0], 3.0))

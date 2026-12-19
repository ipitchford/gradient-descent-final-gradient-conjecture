"""Figure 1 of the paper: the conjectured (now proved) worst-case curve phi_N(h) for N = 3, its two branches,
the optimal step hbar_N, and how the proof covers the range of h for odd N.  Not part of any proof."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

N = 3
hb = lambda n: brentq(lambda h: n * np.log(h - 1) + np.log1p(n * h), 1 + 1e-12, 2 - 1e-15)
h1, h2 = hb(N), hb(N + 1)
h = np.linspace(0.05, 1.995, 2000)
hub = 1 / (1 + N * h)
quad = np.abs(1 - h) ** N
phi = np.maximum(hub, quad)

plt.rcParams.update({"font.size": 9, "font.family": "serif"})
fig, ax = plt.subplots(figsize=(6.6, 3.0))
ax.axvspan(0.05, h1, color="#dfe9f5", lw=0)
ax.axvspan(h1, h2, color="#f6dcc8", lw=0)
ax.axvspan(h2, 1.995, color="#e3f0dc", lw=0)
ax.plot(h, hub, color="#2f5d8a", lw=1, ls="--", label=r"Huber branch $1/(1+Nh)$")
ax.plot(h, quad, color="#3d7a35", lw=1, ls="--", label=r"quadratic branch $|1-h|^N$")
ax.plot(h, phi, color="black", lw=1.8, label=r"$\varphi_N(h)$ (worst case)")
ax.plot([h1], [1 / (1 + N * h1)], "o", color="black", ms=4)
ax.annotate(r"optimal step $\bar h_N$", xy=(h1, 1 / (1 + N * h1)), xytext=(0.95, 0.04),
            arrowprops=dict(arrowstyle="->", lw=0.7), fontsize=8)
ax.set_yscale("log"); ax.set_ylim(2e-3, 1.0); ax.set_xlim(0.05, 1.995)
ax.set_xlabel(r"step $h$ (in units of $1/L$)"); ax.set_ylabel(r"$\|\nabla f(x_N)\|/(LR)$")
y = 3.2e-3
ax.text(0.55, y, "rescaling from the band\n(Section 5)", ha="center", fontsize=7)
ax.annotate("band: certificate\n(Sections 6-8)", xy=((h1 + h2) / 2, 6e-3), xytext=(1.36, 3.4e-3), ha="center", fontsize=6.5,
            arrowprops=dict(arrowstyle="->", lw=0.6))
ax.text(1.93, y, "uneven\nsplit\n(Sec. 3)", ha="center", fontsize=6.5)
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=7, frameon=False)
ax.set_title(rf"$N={N}$ (odd): $\bar h_N\approx{h1:.3f}$, $\bar h_{{N+1}}\approx{h2:.3f}$", fontsize=8)
fig.tight_layout()
fig.savefig("fig_phi.pdf"); fig.savefig("fig_phi.png", dpi=150)
print("wrote fig_phi.pdf, fig_phi.png; hbar_N =", h1, "hbar_(N+1) =", h2)

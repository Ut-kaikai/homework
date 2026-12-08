"""main.cpp の出力を読み込んで u, v を図にする。
使い方: ./a.out < input.txt > out.txt && python3 plot.py out.txt
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fname = sys.argv[1] if len(sys.argv) > 1 else "out.txt"
with open(fname) as f:
    n, m, dx, dy = f.readline().split()
    n, m = int(n), int(m)
    # 数値行 (i j x y u v) だけ読む。「局所表面摩擦係数 : ...」などの行は飛ばす
    data = np.array([l.split() for l in f
                     if len(l.split()) == 6 and l.split()[0].isdigit()], dtype=float)

x = data[:, 2].reshape(n, m)  # 流れ方向
y = data[:, 3].reshape(n, m)  # 壁垂直方向
u = data[:, 4].reshape(n, m)
v = data[:, 5].reshape(n, m)
U_inf = u[-1, 0]

fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)

# u の等高線図
ax = axes[0, 0]
cf = ax.contourf(x, y, u, levels=50, cmap="viridis")
fig.colorbar(cf, ax=ax, label="u [m/s]")
ax.set(title="u", xlabel="x (streamwise) [m]", ylabel="y (wall-normal) [m]")

# v の等高線図
ax = axes[0, 1]
cf = ax.contourf(x, y, v, levels=50, cmap="RdBu_r")
fig.colorbar(cf, ax=ax, label="v [m/s]")
ax.set(title="v", xlabel="x (streamwise) [m]", ylabel="y (wall-normal) [m]")

# いくつかの x 位置での u 速度分布
ax = axes[1, 0]
for j in np.linspace(1, m - 1, 5, dtype=int):
    ax.plot(u[:, j], y[:, j], label=f"x={x[0, j]:.3f} m")
# 境界層厚さ (u < 0.99 U_inf となる最大の y) の2倍まで拡大
delta = y[(u < 0.99 * U_inf).any(axis=1), 0].max()
ax.set_ylim(0, 2 * delta)
ax.set(title="u profiles (zoomed near wall)", xlabel="u [m/s]", ylabel="y [m]")
ax.legend()

# ベクトル図 (間引き)
ax = axes[1, 1]
si, sj = max(1, n // 20), max(1, m // 20)
ax.quiver(x[::si, ::sj], y[::si, ::sj], u[::si, ::sj], v[::si, ::sj],
          u[::si, ::sj], cmap="viridis")
ax.set(title="velocity vectors (u, v)", xlabel="x [m]", ylabel="y [m]")

fig.suptitle(f"n={n}, m={m}, U_inf={U_inf} m/s")
out = fname.rsplit(".", 1)[0] + ".png"
fig.savefig(out, dpi=150)
print("saved:", out)


# ---------------- Blasius 解との比較 ----------------
# main.cpp と同じ物性値 (T=293K, p=1013hPa)
mu = 1.716e-5 * (293 / 273.15) ** 1.5 * (273.15 + 110.4) / (293 + 110.4)
rho = 1013e2 / (287 * 293)
nu = mu / rho


def blasius(eta_max=10.0, N=2001):
    """f''' + f f''/2 = 0, f(0)=f'(0)=0, f'(inf)=1 を射撃法 (RK4 + 二分法) で解く。
    戻り値: eta, f'(eta) (= u/U_inf)"""
    eta = np.linspace(0, eta_max, N)
    h = eta[1] - eta[0]

    def rhs(s):
        return np.array([s[1], s[2], -0.5 * s[0] * s[2]])

    def integrate(fpp0):
        s = np.array([0.0, 0.0, fpp0])
        out = np.empty((N, 3))
        out[0] = s
        for k in range(N - 1):
            k1 = rhs(s)
            k2 = rhs(s + h / 2 * k1)
            k3 = rhs(s + h / 2 * k2)
            k4 = rhs(s + h * k3)
            s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            out[k + 1] = s
        return out

    lo, hi = 0.1, 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if integrate(mid)[-1, 1] > 1:
            hi = mid
        else:
            lo = mid
    sol = integrate((lo + hi) / 2)  # f''(0) ≈ 0.332
    return eta, sol[:, 1]


eta_b, fp_b = blasius()

fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
js = np.linspace(1, m - 1, 5, dtype=int)  # x=0 (流入) は除く
colors = plt.cm.viridis(np.linspace(0, 0.85, len(js)))

# (a) u/U_inf - y : 数値解 (実線) と同じ x での Blasius 解 (破線)
for j, c in zip(js, colors):
    xj = x[0, j]
    ax1.plot(u[:, j] / U_inf, y[:, j], color=c, label=f"x={xj:.3f} m")
    ax1.plot(fp_b, eta_b * np.sqrt(nu * xj / U_inf), "--", color=c)
ax1.plot([], [], "k-", label="numerical")
ax1.plot([], [], "k--", label="Blasius")
ax1.set_ylim(0, 2 * delta)
ax1.set_xlim(0, 1.05)
ax1.set(title="u/U_inf vs y", xlabel="u/U_inf", ylabel="y [m]")
ax1.legend()

# (b) 相似変数 η = y sqrt(U_inf/(ν x)) で整理すると Blasius 解は1本の曲線になる
for j, c in zip(js, colors):
    eta_num = y[:, j] * np.sqrt(U_inf / (nu * x[0, j]))
    ax2.plot(u[:, j] / U_inf, eta_num, "o", ms=3, color=c,
             label=f"x={x[0, j]:.3f} m")
ax2.plot(fp_b, eta_b, "k-", lw=1.5, label="Blasius")
ax2.set_ylim(0, 8)
ax2.set_xlim(0, 1.05)
ax2.set(title="similarity form", xlabel="u/U_inf",
        ylabel=r"$\eta = y\sqrt{U_\infty/(\nu x)}$")
ax2.legend()

fig2.suptitle(f"Comparison with Blasius solution (n={n}, m={m}, U_inf={U_inf} m/s)")
out2 = fname.rsplit(".", 1)[0] + "_blasius.png"
fig2.savefig(out2, dpi=150)
print("saved:", out2)

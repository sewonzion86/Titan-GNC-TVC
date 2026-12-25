"""Draw the README figures and the animation.  python make_figures.py   (needs results/monte_carlo_200.csv)"""
import csv
import glob
import io
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.patches import Circle, Polygon
from PIL import Image

import titan_gnc_tvc as T

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures")
INK, MUTE, GRID, BLUE, COPPER, GREY = "#1B2530", "#5B6670", "#E3E7EB", "#1B5E9B", "#C4561B", "#8A949D"
for f in glob.glob("/usr/share/fonts/**/FiraSans-*.ttf", recursive=True):
    font_manager.fontManager.addfont(f)
plt.rcParams.update({
    "font.family": ["Fira Sans", "DejaVu Sans"] if any("Fira Sans" == f.name for f in font_manager.fontManager.ttflist)
    else ["DejaVu Sans"],
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#AEB7BF", "axes.linewidth": 0.8,
    "xtick.color": MUTE, "ytick.color": MUTE, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "axes.axisbelow": True, "axes.titlelocation": "left", "axes.titlesize": 11, "legend.frameon": False,
    "savefig.dpi": 170, "savefig.facecolor": "white"})


def series(o):
    """Time from ignition and the quantities the figures use."""
    L = o["log"]
    X, i = L["X"], int(np.flatnonzero(L["phase"] == 1)[0])
    up = np.array([T.quat2R(q)[:, 0] for q in X[:, 6:10]])
    return dict(t=L["t"] - L["t"][i], X=X, i=i, tilt=np.degrees(np.arccos(np.clip(up[:, 2], -1, 1))),
                lean=np.degrees(np.arctan2(up[:, 0], up[:, 2])), gim=np.degrees(X[:, 14:16]), side=np.hypot(X[:, 3], X[:, 4]),
                off=np.hypot(X[:, 0], X[:, 1]), fail=next((L["t"][k] - L["t"][i] for k in range(i, len(X))
                                                          if o["params"].engFailIdx and X[k, 2] < o["params"].engFailAlt), None))


def profile(nom, out):
    fig, ax = plt.subplots(2, 3, figsize=(11, 5.6), layout="constrained")
    for s, c, name in ((nom, BLUE, "all engines"), (out, COPPER, "engine 2 stops at 100 m")):
        k = s["t"] > -3
        t, X = s["t"][k], s["X"][k]
        for a, y in zip(ax.flat, (X[:, 2], -X[:, 5], s["off"][k], s["tilt"][k], X[:, 16] / 1000, np.abs(s["gim"][k]).max(1))):
            a.plot(t, y, color=c, lw=1.6, label=name)
    for a, title in zip(ax.flat, ("Altitude (m)", "Descent speed (m/s)", "Distance from the target (m)", "Tilt from vertical (°)",
                                  "Throttle setting (kN, all four engines)", "Larger gimbal angle (°)")):
        a.set_title(title)
        a.set_ylim(bottom=0)
        a.set_xlim(-3, 80)
    ax[1, 2].axhline(12, color=GREY, lw=1, ls="--")
    ax[1, 2].text(79, 12.2, "stop at 12°", ha="right", va="bottom", color=MUTE, fontsize=9)
    ax[1, 2].set_ylim(0, 14)
    for a in ax[1]:
        a.set_xlabel("Time after ignition (s)")
    ax[0, 0].legend()
    fig.savefig(os.path.join(OUT, "flight_profile.png"))
    plt.close(fig)


def reversal():
    P = T.params()
    P.atm = T.build_atmosphere(P)
    rho = T.atm_lookup(P.atm, 350.0)[2]
    v = np.linspace(0, 32, 200)
    thrust = P.m0 * T.gravity(350.0, P)
    share = 1 - 0.5 * rho * v ** 2 * P.Aref * P.CNa / thrust
    fig, a = plt.subplots(figsize=(7.6, 3.5), layout="constrained")
    a.axhline(0, color="#AEB7BF", lw=1)
    a.fill_between(v, share, 0, where=share < 0, color=COPPER, alpha=.15, lw=0)
    a.plot(v, share, color=BLUE, lw=2)
    zero = float(np.interp(0, -share, v))
    a.axhline(P.effMin, color=GREY, lw=1, ls="--")
    a.text(31.8, P.effMin + .04, "the guidance only steers above this line", ha="right", va="bottom", color=MUTE)
    a.plot([zero], [0], "o", color=BLUE, ms=8, mec="white")
    a.annotate(f"{zero:.0f} m/s: tilting does nothing", (zero, 0), (zero - 1.2, -.42), ha="right", va="center",
               arrowprops=dict(arrowstyle="-", color=GREY, lw=.8))
    a.text(28.6, -.33, "leaning left\npushes right", ha="center", va="center")
    a.set(xlabel="Descent speed (m/s)", xlim=(0, 32), ylim=(-1.6, 1.1))
    a.set_title("Share of the side thrust left after the air pushes back, at hover thrust")
    fig.savefig(os.path.join(OUT, "steering_reversal.png"))
    plt.close(fig)


def monte_carlo():
    with open(os.path.join(HERE, "..", "results", "monte_carlo_200.csv")) as f:
        rows = list(csv.DictReader(f))
    g = lambda k: np.array([float(r[k]) for r in rows])
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.9), layout="constrained", gridspec_kw=dict(width_ratios=(1.05, 1, 1)))
    a = ax[0]
    a.add_patch(Circle((0, 0), 5, fill=False, ec=COPPER, lw=1.4))
    a.plot(g("touchX"), g("touchY"), "o", color=BLUE, ms=4.5, mec="white", mew=.6)
    a.plot(0, 0, "+", color=INK, ms=12, mew=1.4)
    a.text(0, 5.25, "limit 5 m", ha="center", va="bottom", color=MUTE)
    a.set(xlim=(-6.2, 6.2), ylim=(-6.2, 6.4), aspect="equal", xlabel="East of the target (m)", ylabel="North of the target (m)")
    a.set_title(f"Where {len(rows)} random landings touched down")
    for a, k, lim, name in ((ax[1], "touchLatSpeed", 1.0, "Sideways speed at touchdown (m/s)"), (ax[2], "maxGimbalDeg", 10.8, "Largest gimbal angle (°)")):
        a.hist(g(k), bins=np.linspace(0, lim * 1.1, 23), color=BLUE, rwidth=.88)
        a.axvline(lim, color=COPPER, lw=1.4)
        a.text(lim * .985, a.get_ylim()[1] * .97, f"limit {lim:g}", ha="right", va="top", color=MUTE)
        a.set_title(name)
        a.grid(axis="x", visible=False)
        a.set_ylabel("Landings")
    fig.savefig(os.path.join(OUT, "monte_carlo.png"))
    plt.close(fig)


def lander(a, x, z, size, lean, gimbal, thrust, dead):
    """Side view, not to scale. The flame length follows the thrust."""
    th = math.radians(lean)
    R = np.array([[math.cos(th), math.sin(th)], [-math.sin(th), math.cos(th)]])
    put = lambda pts: np.array([x, z]) + (np.asarray(pts, float) @ R.T) * size
    g = math.radians(gimbal)
    G = np.array([[math.cos(g), math.sin(g)], [-math.sin(g), math.cos(g)]])
    for sx in (-.17, .17):
        off = dead and sx < 0
        if thrust > 0 and not off:
            n = .12 + .75 * thrust / 4000
            for w, c in ((.085, "#F7A13A"), (.045, "#FFF1C9")):
                a.add_patch(Polygon(put(np.array([[-w, .20], [w, .20], [0, .20 - n * (1 if w > .05 else .6)]]) @ G.T + [sx, 0]), color=c, lw=0, zorder=4))
        a.add_patch(Polygon(put(np.array([[-.045, .34], [.045, .34], [.09, .20], [-.09, .20]]) @ G.T + [sx, 0]), color="#30363C" if not off else "#8C2F16", lw=0, zorder=5))
    for sx in (-1, 1):
        a.add_line(plt.Line2D(*put([[.26 * sx, .50], [.50 * sx, .02]]).T, color="#4A5259", lw=2.2, zorder=5))
        a.add_line(plt.Line2D(*put([[.42 * sx, 0], [.58 * sx, 0]]).T, color="#4A5259", lw=2.6, zorder=5))
    a.add_patch(Polygon(put([[-.30, .34], [.30, .34], [.34, .62], [.20, .86], [-.20, .86], [-.34, .62]]), fc="#F2F4F5", ec="#4A5259", lw=1.2, zorder=6))
    a.add_patch(Polygon(put([[-.325, .50], [.325, .50], [.34, .60], [-.34, .60]]), color=BLUE, lw=0, zorder=7))
    a.add_line(plt.Line2D(*put([[0, .86], [0, 1.02]]).T, color="#4A5259", lw=1.4, zorder=5))


SKY = (np.linspace(0, 1, 64)[:, None, None] * (np.array([238, 190, 116]) - np.array([196, 128, 58])) + np.array([196, 128, 58])).repeat(2, 1).astype(np.uint8)


def scene(a, s, k, shape, label=True):
    """The lander over the ground at log step k, seen from the south. shape is width / height of the picture.

    Returns the name of the flight phase.
    """
    X, t = s["X"], s["t"]
    h, x = X[k, 2], X[k, 0]
    last = k == len(t) - 1
    begin = next(t[j] for j in range(s["i"], len(t)) if t[j] > 3 and s["tilt"][j] > 1.0)      # first lean towards the target
    dead = s["fail"] is not None and t[k] >= s["fail"]
    H = max(34.0, h / .66)
    W = H * shape
    cx = np.clip(x * .5, -W * .2, W * .2)
    a.set(xlim=(cx - W / 2, cx + W / 2), ylim=(-.10 * H, .90 * H))
    a.imshow(SKY, extent=(cx - W / 2, cx + W / 2, 0, .90 * H), origin="lower", aspect="auto", zorder=0)
    a.axhspan(-.10 * H, 0, color="#5A3B22", zorder=1)
    a.axis("off")
    step = next(q for q in (5, 10, 25, 50, 100, 200) if .9 * H / q < 6)
    for z in np.arange(step, .86 * H, step):
        a.plot([cx - W / 2, cx - W / 2 + .025 * W], [z, z], color="#5A3B22", lw=1, zorder=2)
        a.text(cx - W / 2 + .035 * W, z, f"{z:.0f} m", va="center", fontsize=8, color="#5A3B22", zorder=2)
    a.plot([0, 0], [0, .075 * H], color="white", lw=1.6, zorder=3)
    a.add_patch(Polygon([[0, .075 * H], [.055 * H, .058 * H], [0, .041 * H]], color="white", lw=0, zorder=3))
    past = X[s["i"] - 125:k + 1]
    past = past[past[:, 2] > h + .16 * H]
    a.plot(past[:, 0], past[:, 2], color="white", lw=1.1, ls=(0, (4, 3)), zorder=3)
    lander(a, x, h, .15 * H, s["lean"][k], s["gim"][k, 0], X[k, 16], dead)
    stage = ("engine off" if t[k] < 0 else "touchdown" if last else "steady 1 m/s to the ground" if h < 15 else
             "one engine out" if dead else "steering to the target" if t[k] >= begin else "braking, no steering yet")
    if label:
        a.text(.97, .955, stage, transform=a.transAxes, ha="right", va="top", fontsize=12.5, weight="bold", color="#3A2412", zorder=9)
        a.text(.97, .895, f"{h:.0f} m up, falling at {-X[k, 5]:.1f} m/s", transform=a.transAxes, ha="right", va="top", fontsize=9.5, color="#3A2412", zorder=9)
    return stage


def to_gif(shots, path, keep):
    """Save the frames with one shared palette that always contains the colours in keep."""
    both = Image.new("RGB", (shots[0].width, shots[0].height * 2))
    both.paste(shots[12], (0, 0)), both.paste(shots[-8], (0, shots[0].height))
    rest = both.quantize(128 - len(keep), method=Image.Quantize.MEDIANCUT).getpalette()[:3 * (128 - len(keep))]
    pal = Image.new("P", (1, 1))
    pal.putpalette([int(c[i:i + 2], 16) for c in keep for i in (1, 3, 5)] + rest)
    imgs = [i.quantize(palette=pal, dither=Image.Dither.NONE) for i in shots]
    imgs[0].save(path, save_all=True, append_images=imgs[1:], duration=[80] * (len(imgs) - 1) + [2600], loop=0, optimize=False)


def animation(o, name):
    s = series(o)
    t, X = s["t"], s["X"]
    shots = []
    for tn in np.append(np.arange(-2.5, t[-1], 0.72), t[-1]):
        k = int(np.searchsorted(t, tn).clip(0, len(t) - 1))
        fig = plt.figure(figsize=(8.6, 4.7), dpi=100)
        scene(fig.add_axes((0.0, 0.0, .56, 1.0)), s, k, .56 * 8.6 / 4.7)
        dead = s["fail"] is not None and t[k] >= s["fail"]
        for j, (title, y, top) in enumerate((("Altitude (m)", [X[:, 2]], 800), ("Sideways speed (m/s)", [s["side"]], 6), ("Gimbal angles (°)", [s["gim"][:, 0], s["gim"][:, 1]], 13))):
            b = fig.add_axes((.635, .725 - .315 * j, .345, .20))
            b.set(xlim=(-3, 80), ylim=(0 if j < 2 else -top, top))
            if dead:
                b.axvline(s["fail"], color=COPPER, lw=1)
            for y_, c in zip(y, (BLUE, GREY)):
                b.plot(t[s["i"] - 125:k + 1], y_[s["i"] - 125:k + 1], color=c, lw=1.5)
            if j == 2:
                b.axhline(12, color=GREY, lw=.8, ls="--"), b.axhline(-12, color=GREY, lw=.8, ls="--")
                b.set_xlabel("Time after ignition (s)", fontsize=8.5)
            b.set_title(title, fontsize=9.5)
            b.tick_params(labelsize=8, labelbottom=j == 2)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=100)
        plt.close(fig)
        shots.append(Image.open(buf).convert("RGB"))
    to_gif(shots, os.path.join(OUT, name), [INK, BLUE, COPPER, GREY, GRID, "#FFFFFF", "#F7A13A", "#FFF1C9", "#F2F4F5", "#30363C", "#8C2F16", "#5A3B22"])


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    nom = T.simulate(seed=7, verbose=False)
    out = T.simulate(seed=7, verbose=False, engFailIdx=2)
    profile(series(nom), series(out))
    reversal()
    animation(out, "landing.gif")
    if os.path.exists(os.path.join(HERE, "..", "results", "monte_carlo_200.csv")):
        monte_carlo()

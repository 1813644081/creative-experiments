"""Plot numerical fields exported by COMSOL; run after ErYAGHeating.class."""
from pathlib import Path
from itertools import product
import argparse
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, font_manager
from matplotlib.cm import ScalarMappable
from mpl_toolkits.mplot3d import proj3d


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "结果"
FONT = Path(r"C:\Windows\Fonts\msyh.ttc")
font_manager.fontManager.addfont(str(FONT))
plt.rcParams.update({
    "font.family": [font_manager.FontProperties(fname=str(FONT)).get_name(), "DejaVu Sans"],
    "axes.unicode_minus": False, "font.size": 11, "axes.spines.top": False,
    "axes.spines.right": False, "savefig.facecolor": "white",
})
PALETTE = colors.LinearSegmentedColormap.from_list(
    "temperature", ["#12317e", "#1261ac", "#10bcda", "#a9e884", "#ffe339", "#f97616", "#b80720"]
)


def table(name, columns):
    values = np.loadtxt(RESULTS / f"{name}.txt", comments="%", ndmin=2)
    if values.shape[1] != len(columns):
        raise ValueError(f"Unexpected table shape {name}: {values.shape}")
    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite solver output {name}")
    np.savetxt(RESULTS / f"{name}.csv", values, delimiter=",", header=",".join(columns),
               comments="", fmt="%.13g", encoding="utf-8-sig")
    return values


def field(name):
    raw = table(name, ["x_mm", "y_mm", "z_mm", "T_K"])
    raw[:, :3] = np.round(raw[:, :3], 9)
    raw = raw[np.lexsort((raw[:, 0], raw[:, 2] if name == "longitudinal_xz" else raw[:, 1]))]
    horizontal = np.unique(raw[:, 0])
    vertical = np.unique(raw[:, 2] if name == "longitudinal_xz" else raw[:, 1])
    return horizontal, vertical, raw[:, 3].reshape(len(vertical), len(horizontal))


def save(fig, name):
    fig.savefig(RESULTS / name, dpi=260, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def main():
    names = ["T0", "coarse_Tmax", "steady_Tmax", "steady_Tmin", "steady_Tmean",
             "heat_integral", "heat_analytic", "boundary_heat_loss", "steady_balance_relative",
             "mesh_peak_rise_change", "zero_power_max_error", "time_end", "transient_final_Tmax",
             "transient_steady_rise_difference", "xPump_mm", "yPump_mm"]
    with (RESULTS / "validation.txt").open(encoding="utf-8-sig", errors="replace") as source:
        if any("theta_air_deg" in line for line in source if line.startswith("%")):
            names += ["theta_air_deg", "beta_crystal_deg"]
    verification = table("validation", names)
    metrics = dict(zip(names, verification[0]))
    assert metrics["steady_balance_relative"] < .01
    assert metrics["mesh_peak_rise_change"] < .02
    assert metrics["zero_power_max_error"] < 1e-5
    assert metrics["transient_steady_rise_difference"] < .01
    xx, yy, front = field("front_xy")
    _, _, middle = field("middle_xy")
    lx, lz, longitudinal = field("longitudinal_xz")
    x_pump, y_pump = metrics["xPump_mm"], metrics["yPump_mm"]
    theta_deg = metrics.get("theta_air_deg", 0.0)
    beta_deg = metrics.get("beta_crystal_deg", 0.0)
    theta, beta = np.deg2rad([theta_deg, beta_deg])
    history = table("thermal_history", ["time_s", "Tmax_K", "Tmean_K", "stored_energy_J"])
    assert np.isclose(history[0, 0], 0)
    assert abs(history[0, 1] - metrics["T0"]) < 1e-4
    peak_file = RESULTS / "hotspot_raw.txt"
    peak_values = np.loadtxt(peak_file, comments="%", ndmin=1).reshape(-1)
    if len(peak_values) != 4:
        raise ValueError("Missing COMSOL hotspot coordinates")
    # COMSOL 6.3 appends the extremum coordinates after the temperature.
    if np.isclose(peak_values[0], metrics["steady_Tmax"], atol=.05):
        peak_values = np.r_[peak_values[1:], peak_values[0]]
    metrics["steady_Tmax_refined_K"] = float(peak_values[-1])
    metrics["hotspot_raw"] = peak_values.tolist()
    norm = colors.Normalize(metrics["T0"], metrics["steady_Tmax_refined_K"])

    # A single orthographic midplane with an equal physical scale in x and y.
    fig, ax = plt.subplots(figsize=(6.6, 6), layout="constrained")
    plot = ax.pcolormesh(xx, yy, middle, shading="gouraud", cmap=PALETTE, norm=norm)
    ax.set(xlim=(xx[0], xx[-1]), ylim=(yy[0], yy[-1]), aspect="equal")
    ax.set_axis_off()
    fig.colorbar(plot, ax=ax, label="T（K）", shrink=.85, pad=.025)
    save(fig, "晶体中面温度场_正俯视.png")

    # Physical full-plate extents and the same color range in every spatial panel.
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.4), layout="constrained")
    for ax, image, title in zip(axes, (front, middle), ("入射面  z = 0 mm", f"晶体中面  z = {lz[-1]/2:g} mm")):
        plot = ax.pcolormesh(xx, yy, image, shading="auto", cmap=PALETTE, norm=norm, rasterized=True)
        ax.set_aspect("equal")
        ax.set(xlabel="x（mm）", ylabel="y（mm）", title=title)
        ax.set_xticks(np.linspace(xx[0], xx[-1], 5))
        ax.set_yticks(np.linspace(yy[0], yy[-1], 5))
    fig.colorbar(plot, ax=axes, label="T（K）", fraction=.035, pad=.025)
    fig.suptitle(f"3% Er:YAG · 空气侧入射角 θ = {theta_deg:g}° · 稳态横截面", fontsize=15)
    save(fig, "横截面温度场.png")

    fig, ax = plt.subplots(figsize=(7.1, 6.0), layout="constrained")
    plot = ax.pcolormesh(lz, lx, longitudinal.T, shading="auto", cmap=PALETTE, norm=norm)
    if theta_deg:
        ax.plot(lz, x_pump + lz * np.tan(beta), ls="--", lw=1.1, color="white",
                label=f"折射光轴  β = {beta_deg:.2f}°")
        ax.legend(loc="upper right", framealpha=.9)
    ax.set(xlabel="传播深度 z（mm）", ylabel="横向位置 x（mm）",
           title=f"穿过光轴的纵截面  y = {y_pump:g} mm")
    ax.set_xlim(lz[0], lz[-1])
    ax.set_ylim(lx[0], lx[-1])
    fig.colorbar(plot, ax=ax, label="T（K）")
    ax.text(.02, .02, f"完整截面 {np.ptp(lx):g} × {np.ptp(lz):g} mm\n横纵显示比例已调整",
            transform=ax.transAxes, va="bottom", fontsize=9, color="white")
    save(fig, "纵截面温度场.png")

    fig = plt.figure(figsize=(10.2, 7.3), layout="constrained")
    ax = fig.add_subplot(111, projection="3d", computed_zorder=False)
    # Retain the plate outline and expose the internal plane through the beam axis.
    vertices = np.array(list(product([xx[0], xx[-1]], [yy[0], yy[-1]], [lz[0], lz[-1]])))
    for a, b in product(range(8), repeat=2):
        if a < b and np.count_nonzero(vertices[a] != vertices[b]) == 1:
            ax.plot(*np.stack([vertices[a], vertices[b]]).T, color="#728598", lw=.7, alpha=.7)
    stride = 2
    X, Y = np.meshgrid(xx[::stride], yy[::stride])
    ax.plot_surface(X, Y, np.zeros_like(X), facecolors=PALETTE(norm(front[::stride, ::stride])),
                    shade=False, linewidth=0, antialiased=False, rcount=len(Y), ccount=len(X))
    X, Z = np.meshgrid(lx[::stride], lz[::stride])
    ax.plot_surface(X, np.full_like(X, y_pump), Z,
                    facecolors=PALETTE(norm(longitudinal[::stride, ::stride])),
                    shade=False, linewidth=0, antialiased=False, rcount=len(Z), ccount=len(X))
    ax.set(xlabel="x（mm）", ylabel="y（mm）", zlabel="z（mm）",
           title=f"整块晶体与内部光轴切面\n最高温度 {metrics['steady_Tmax_refined_K']:.3f} K")
    ax.set_box_aspect((xx[-1]-xx[0], yy[-1]-yy[0], lz[-1]-lz[0]))
    ax.view_init(elev=30, azim=-62)
    ax.set_zticks(np.linspace(lz[0], lz[-1], 3))
    fig.canvas.draw()
    target_x, target_y, _ = proj3d.proj_transform(x_pump, y_pump, 0, ax.get_proj())
    arrow_length = .8*lz[-1]
    start_x, start_y, _ = proj3d.proj_transform(x_pump-arrow_length*np.sin(theta), y_pump,
                                               -arrow_length*np.cos(theta), ax.get_proj())
    ax.annotate("", xy=(target_x, target_y), xytext=(start_x, start_y),
                arrowprops=dict(arrowstyle="->", color="#8b1525", lw=2), zorder=20)
    ax.annotate(f"入射泵浦  θ = {theta_deg:g}°", xy=(start_x, start_y), xytext=(5, -12),
                textcoords="offset points", color="#8b1525", fontsize=11, zorder=20)
    if len(peak_values) == 4:
        # COMSOL MaxVolume exports position first, followed by the value.
        location = peak_values[:3] * 1000
        ax.scatter(*location, color="black", s=18, zorder=10)
        ax.text2D(.03, .89,
                f"热点 ({location[0]:.3f}, {location[1]:.3f}, {location[2]:.3f}) mm",
                transform=ax.transAxes, fontsize=10)
    fig.colorbar(ScalarMappable(norm=norm, cmap=PALETTE), ax=ax, shrink=.63, pad=.13, label="T（K）")
    save(fig, "三维晶体温度场.png")

    fig, axes = plt.subplots(2, 1, figsize=(8.5, 7), sharex=True, layout="constrained")
    axes[0].plot(history[:, 0], history[:, 1], color="#b5252b", label="晶体最高温度")
    axes[0].plot(history[:, 0], history[:, 2], color="#176caa", label="体积平均温度")
    axes[0].axhline(metrics["steady_Tmax"], color="#b5252b", lw=.8, ls="--", label="稳态最高温度")
    axes[0].set(ylabel="T（K）", title="激光开启后的热积累")
    axes[0].legend(frameon=False)
    axes[1].plot(history[:, 0], history[:, 3], color="#237f6b")
    axes[1].set(xlabel="开光后时间 t（s）", ylabel="相对初温的储热量（J）")
    for ax in axes:
        ax.grid(axis="y", color="#e0e7eb", lw=.7)
    save(fig, "热积累曲线.png")
    (RESULTS / "求解指标.json").write_text(
        json.dumps(metrics, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(metrics, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", nargs="?", type=Path, default=RESULTS)
    RESULTS = parser.parse_args().results_dir.resolve()
    main()

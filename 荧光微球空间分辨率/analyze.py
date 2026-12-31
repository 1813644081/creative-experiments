"""离线复算两轮微球扫描的主峰积分、空间半高全宽和等权平均值。"""
import argparse
import csv
import hashlib
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

BASE = Path(__file__).resolve().parent
RAW = BASE / "原始数据"
RUNS = ("第二轮_正扫", "第三轮_反扫")
NAMES = ("第二轮正扫", "第三轮反扫")
X = np.arange(2000, 2201) / 100
REPEATS = 5
HALF_WINDOW = 6


def export(path, header, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def spectra(run, seen):
    """按原采样顺序核验索引、原文件和坐标，返回按 X 升序的光谱矩阵。"""
    name = RUNS[run]
    with (RAW / f"{name}_索引.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    total = len(X) * REPEATS
    wave = None
    cube = np.empty((len(X), REPEATS, 2048))
    times = [""] * len(X)
    with ZipFile(RAW / f"{name}.zip") as z:
        require(len(rows) == len(z.namelist()) == total, f"{name} 数量异常")
        for order, row in enumerate(rows):
            i, k = divmod(order, REPEATS)
            if run == 1:
                i = len(X) - 1 - i
            target = f"{X[i]:.2f}"
            path = f"{target}/{row['原始文件名']}"
            require(row["X目标"] == target and float(row["X回读"]) == X[i], path)
            require(int(row["X微步"]) == (2000 + i) * 128, path)
            require(int(row["组内序号"]) == k + 1, path)
            require(float(row["首条前等待秒"]) >= 5, path)
            require(float(row["积分时间毫秒"]) == 500, path)
            payload = z.read(path)
            require(hashlib.sha256(payload).hexdigest() == row["SHA256"], path)
            header, content = payload.split(b">>>>>Begin Spectral Data<<<<<\r\n")
            meta = header.decode("gb18030").splitlines()
            require("Stage X target: " + target in meta, path)
            require(f"Sample: {k + 1}" in meta, path)
            require("积分时间 (秒): 5.000000E-1" in meta, path)
            digest = hashlib.sha256(content).digest()
            require(digest not in seen, f"重复光谱 {path}")
            seen.add(digest)
            columns = np.fromstring(content.decode("ascii"), sep=" ").reshape(-1, 2)
            require(columns.shape == (2048, 2) and np.isfinite(columns).all(), path)
            if wave is None:
                wave = columns[:, 0].copy()
                require(np.all(np.diff(wave) > 0) and wave[0] < 489 < 521 < wave[-1], path)
            require(np.array_equal(wave, columns[:, 0]), path)
            cube[i, k] = columns[:, 1]
            if k == 0:
                times[i] = row["读谱请求时间"]
    return wave, cube, times


def net_area(w, signal):
    """沿最后一维对 499–505 nm 主峰做线性扣背景梯形积分。"""
    def anchor(lo, hi):
        use = (w >= lo) & (w <= hi)
        return w[use].mean(), signal[..., use].mean(axis=-1)

    def endpoint(edge):
        j = np.searchsorted(w, edge)
        f = (edge - w[j-1]) / (w[j] - w[j-1])
        return (signal[..., j-1] + f * (signal[..., j] - signal[..., j-1]))[..., None]

    left, y0 = anchor(489, 494)
    right, y1 = anchor(519, 521)
    core = (w > 499) & (w < 505)
    grid = np.r_[499., w[core], 505.]
    values = np.concatenate([endpoint(499), signal[..., core], endpoint(505)], axis=-1)
    net = values - y0[..., None] - (y1 - y0)[..., None] * (grid - left) / (right - left)
    return np.trapezoid(net, grid, axis=-1)


def model(x, bg, slope, amplitude, center, width):
    return bg + slope * (x - center) + amplitude * np.exp(
        -4 * np.log(2) * ((x - center) / width)**2
    )


def fit_peaks(signal):
    """对每个候选峰独立拟合，保留未入选峰及排除依据。"""
    indices, info = find_peaks(signal, prominence=0.1 * np.ptp(signal), distance=4)
    fits = []
    for j, prominence in zip(indices, info["prominences"]):
        if j < HALF_WINDOW or j >= len(X) - HALF_WINDOW:
            continue
        region = slice(j - HALF_WINDOW, j + HALF_WINDOW + 1)
        t, y = X[region], signal[region]
        params, _ = curve_fit(
            model, t, y, p0=[(y[0] + y[-1])/2, 0, np.ptp(y), X[j], .05],
            bounds=([-np.inf, -np.inf, 0, X[j] - .03, .005],
                    [np.inf, np.inf, np.inf, X[j] + .03, .30]),
            max_nfev=5000,
        )
        bg, slope, amp, center, width = params
        r2 = 1 - np.sum((model(t, *params) - y)**2) / np.sum((y - y.mean())**2)
        reasons = []
        if r2 < .98:
            reasons.append("拟合优度低于0.98")
        if not (t[0] < center - width/2 and center + width/2 < t[-1]):
            reasons.append("半高点超出窗口")
        if bg - abs(slope)*width/2 <= 0:
            reasons.append("半高点处背景非正")
        fits.append(dict(j=j, x=X[j], center=center, width_um=width*1000,
                         prominence=prominence, left=t[0], right=t[-1], r2=r2,
                         bg=bg, slope=slope, amp=amp, reason="、".join(reasons)))
    require(any(not p["reason"] for p in fits), "没有通过筛选的峰")
    return fits


def analyze(run, output, seen):
    w, cube, times = spectra(run, seen)
    average = cube.mean(axis=1)
    intensity = net_area(w, average)
    individual = net_area(w, cube)
    np.testing.assert_allclose(intensity, individual.mean(axis=1), rtol=1e-12)
    sd = individual.std(axis=1, ddof=1)
    fits = fit_peaks(intensity)
    keep = [p for p in fits if not p["reason"]]
    peak = next(p for p in keep if p["j"] == int(intensity.argmax()))
    median = float(np.median([p["width_um"] for p in keep]))
    export(output / f"{RUNS[run]}_五次平均光谱.csv",
           ["波长_nm", *[f"X={v:.2f} mm" for v in X]], zip(w, *average))
    return dict(w=w, intensity=intensity, individual=individual, sd=sd, fits=fits,
                keep=keep, median=median, peak=peak, times=times)


def save_tables(output, runs, resolution):
    export(output / "分辨率汇总.csv",
           ["统计对象", "起点_mm", "终点_mm", "位置数", "光谱数", "合格峰数",
            "最强峰X_mm", "最强峰FWHM_μm", "表观空间分辨率_μm", "统计方法"],
           [[NAMES[i], 20 if i == 0 else 22, 22 if i == 0 else 20, len(X),
             len(X)*REPEATS, len(r["keep"]), r["peak"]["x"], r["peak"]["width_um"],
             r["median"], "本轮合格峰半高全宽中位数"] for i, r in enumerate(runs)] +
           [["两轮等权平均", "", "", "", "", "", "", "", resolution, "两轮中位数的算术平均"]])
    export(output / "逐峰拟合.csv",
           ["轮次", "网格峰位_mm", "拟合中心_mm", "FWHM_μm", "R²", "纳入中位数",
            "排除依据", "窗口左端_mm", "窗口右端_mm", "突出度", "背景", "背景斜率", "净幅度"],
           ([NAMES[i], p["x"], p["center"], p["width_um"], p["r2"],
             "否" if p["reason"] else "是", p["reason"], p["left"], p["right"],
             p["prominence"], p["bg"], p["slope"], p["amp"]]
            for i, r in enumerate(runs) for p in r["fits"]))
    header = ["X_mm", *[s + "_净积分_计数nm" for s in NAMES],
              *[s + "_组内样本标准差" for s in NAMES],
              *[s + "_首条读谱请求时间" for s in NAMES],
              *[f"{s}_第{k+1}条净积分_计数nm" for s in NAMES for k in range(REPEATS)]]
    export(output / "两轮主峰积分.csv", header,
           ([f"{v:.2f}", *[r["intensity"][j] for r in runs], *[r["sd"][j] for r in runs],
             *[r["times"][j] for r in runs], *np.concatenate([r["individual"][j] for r in runs])]
            for j, v in enumerate(X)))

    def nearest(p, candidates):
        return min(candidates, key=lambda other: abs(p["center"] - other["center"]))

    forward, reverse = (r["keep"] for r in runs)
    pairs = []
    for a in forward:
        b = nearest(a, reverse)
        delta = 1000 * (b["center"] - a["center"])
        if nearest(b, forward) is a and abs(delta) <= 50:
            pairs.append([a["x"], b["x"], a["center"], b["center"], delta,
                          a["width_um"], b["width_um"]])
    export(output / "正反扫峰位对照.csv",
           ["正扫峰位_mm", "反扫峰位_mm", "正扫中心_mm", "反扫中心_mm",
            "反扫减正扫中心差_μm", "正扫FWHM_μm", "反扫FWHM_μm"], pairs)


def plot(output, runs, resolution):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator
    from matplotlib.lines import Line2D

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC",
                            "Source Han Sans SC", "SimHei", "DejaVu Sans"],
        "font.size": 11, "axes.unicode_minus": False,
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
        "axes.edgecolor": "#c0cdd5", "axes.labelcolor": "#294357", "axes.axisbelow": True,
        "xtick.color": "#445d6c", "ytick.color": "#445d6c", "ytick.major.size": 0,
        "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
    })
    ink, gray, grid = "#142f42", "#4b6474", "#dbe6ec"
    colors = ("#ce521c", "#007873")
    marks = ("o", "D")
    fig = plt.figure(figsize=(13.5, 8.55), facecolor="white")

    def label(x, y, string, size=11, color=ink, weight="normal", align="left"):
        fig.text(x, y, string, ha=align, va="center", fontsize=size, color=color, weight=weight)

    def rule(y, left=.061, right=.958):
        fig.add_artist(Line2D([left, right], [y, y], transform=fig.transFigure,
                              color=grid, lw=.85))

    label(.061, .94, "荧光微球的表观空间分辨率", 21, ink, "bold")
    label(.061, .885, "2026.12.31      PP110-30 位移台      步长 10 µm      每点 5 条光谱      单条积分 500 ms", 10.8, gray)
    label(.958, .94, f"{resolution:.2f} µm", 24, ink, "bold", "right")
    label(.958, .885, "两轮半高全宽中位数的等权平均", 10.7, gray, "normal", "right")
    rule(.846)

    label(.076, .803, "499–505 nm 主峰净积分", 13, ink, "bold")
    legends = [Line2D([], [], lw=2.2, color=colors[i], label=text) for i, text in enumerate(
        ["第二轮正扫   20 → 22 mm", "第三轮反扫   22 → 20 mm"])]
    fig.legend(handles=legends, loc="center right", frameon=False, ncol=2, labelcolor=ink,
               fontsize=10.6, bbox_to_anchor=(.967, .803), handlelength=2.2, columnspacing=1.7)
    ax = fig.add_axes([.078, .456, .879, .31])
    for i, run in enumerate(runs):
        y, sd = run["intensity"] / 10000, run["sd"] / 10000
        ax.fill_between(X, y-sd, y+sd, color=colors[i], alpha=.13, lw=0)
        ax.plot(X, y, color=colors[i], lw=1.85)
        js = [p["j"] for p in run["keep"]]
        ax.scatter(X[js], y[js], color=colors[i], marker=marks[i], edgecolor="white",
                   linewidths=.85, s=48, zorder=5)
    ax.set_xlim(19.99, 22.01)
    ax.set_ylim(0, 1.065 * max((r["intensity"] + r["sd"]).max() for r in runs) / 10000)
    ax.set_xticks(np.arange(20, 22.001, .2))
    ax.xaxis.set_minor_locator(MultipleLocator(.05))
    ax.yaxis.set_major_locator(MultipleLocator(2))
    ax.grid(axis="y", color=grid, lw=.75)
    ax.tick_params(pad=6)
    ax.set_xlabel("位移台 X（mm）", labelpad=6)
    ax.set_ylabel("净积分（10⁴ 计数·nm）", labelpad=7)
    label(.076, .342, "合格峰的半高全宽", 13, ink, "bold")
    label(.957, .342, "圆点和菱形对应上图入选的空间峰", 10.4, gray, "normal", "right")

    scatter = fig.add_axes([.078, .131, .491, .17])
    scatter.set_xlim(20.30, 21.99)
    scatter.set_ylim(38, 102)
    scatter.set_xticks(np.arange(20.4, 21.99, .2))
    scatter.set_yticks([40, 60, 80, 100])
    scatter.grid(axis="y", color=grid, lw=.75)
    scatter.set_xlabel("网格峰值位置 X（mm）", labelpad=5)
    scatter.set_ylabel("半高全宽（µm）", labelpad=9)
    scatter.tick_params(pad=5)
    for i, run in enumerate(runs):
        scatter.scatter([p["x"] for p in run["keep"]], [p["width_um"] for p in run["keep"]],
                        color=colors[i], marker=marks[i], edgecolor="white", linewidths=.7, s=61)
    label(.627, .286, "轮次", 10.6, gray)
    label(.808, .286, "合格峰数", 10.6, gray, align="right")
    label(.956, .286, "FWHM 中位数", 10.6, gray, align="right")
    rule(.262, .627)
    for i, run in enumerate(runs):
        pos = .231 - .058 * i
        label(.627, pos, NAMES[i], 11.3, colors[i], "bold")
        label(.808, pos, str(len(run["keep"])), 11.5, ink, align="right")
        label(.956, pos, f"{run['median']:.2f} µm", 12, ink, "bold", "right")
    rule(.143, .627)
    label(.627, .11, "两轮等权平均", 11.6, ink, "bold")
    label(.956, .11, f"{resolution:.2f} µm", 13, ink, "bold", "right")
    rule(.057)
    label(.061, .029, "阴影为同一位置 5 次净积分的 ±1 个样本标准差。峰宽按位移台坐标计算，未校正微球尺寸和成像倍率。", 10, gray)
    fig.savefig(output / "正反扫与空间分辨率.png", dpi=170, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BASE / "结果", help="结果输出目录")
    output = parser.parse_args().output
    output.mkdir(exist_ok=True, parents=True)
    seen = set()
    runs = [analyze(i, output, seen) for i in range(len(RUNS))]
    require(np.array_equal(runs[0]["w"], runs[1]["w"]), "两轮波长轴不同")
    resolution = np.mean([r["median"] for r in runs])
    save_tables(output, runs, resolution)
    plot(output, runs, resolution)
    for name, run in zip(NAMES, runs):
        print(f"{name}  {len(run['keep'])} 个合格峰  中位数 {run['median']:.6f} µm")
    print(f"已核对 {len(seen)} 条光谱，两轮等权平均 {resolution:.6f} µm")


if __name__ == "__main__":
    main()

"""Расчёты А1–А5 для морфометрических данных MASS::crabs."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.model_selection import KFold
from threadpoolctl import threadpool_limits

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
FEATURES = ["FL", "RW", "CL", "CW", "BD"]


def load_data():
    data = pd.read_csv(ROOT / "data/crabs.csv").rename_axis("id")
    data.index += 1
    return data


def save(name, table):
    table.to_csv(RESULTS / f"{name}.csv", float_format="%.13g")


def finish_figure(name, fig):
    fig.savefig(FIGURES / f"{name}.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def regression(data):
    x, y = data[["CL", "CW"]].to_numpy().T

    def fit(indices):
        dx = x[indices] - x[indices].mean()
        dy = y[indices] - y[indices].mean()
        slope = (dx @ dy) / (dx @ dx)
        return y[indices].mean() - slope * x[indices].mean(), slope

    intercept, slope = fit(np.arange(len(data)))
    fitted = intercept + slope * x
    oof = np.empty(len(data))
    fold = np.empty(len(data), dtype=int)
    splits = KFold(n_splits=10, shuffle=True, random_state=42)
    for i, (train, test) in enumerate(splits.split(x), 1):
        a, b = fit(train)
        oof[test] = a + b * x[test]
        fold[test] = i

    residual = y - fitted
    sse = residual @ residual
    sst = np.sum((y - y.mean()) ** 2)
    r = np.corrcoef(x, y)[0, 1]
    assert np.isclose(r**2, 1 - sse / sst)
    metrics = pd.Series(
        dict(
            intercept=intercept, slope=slope, r=r, r2=r**2,
            unexplained_pct=100 * sse / sst,
            da_pct=100 * np.mean(abs(residual / y)),
            mo_pct=100 * np.mean(abs(residual / fitted)),
            oof_mo_pct=100 * np.mean(abs((y - oof) / oof)),
            oof_da_pct=100 * np.mean(abs((y - oof) / y)),
        ),
        name="value",
    ).rename_axis("metric")
    save("a1_metrics", metrics)
    save("a1_predictions", data[["sp", "sex", "index", "CL", "CW"]].assign(
        fitted=fitted, oof=oof, fold=fold, residual=residual,
    ))

    fig, ax = plt.subplots(figsize=(6.3, 3.8))
    for code, label, marker, color in [
        ("B", "Синяя форма", "o", "#205c83"),
        ("O", "Оранжевая форма", "^", "#a14b32"),
    ]:
        mask = data.sp.eq(code)
        ax.scatter(x[mask], y[mask], s=20, marker=marker, alpha=0.7,
                   color=color, label=label)
    endpoints = np.array([x.min(), x.max()])
    ax.plot(endpoints, intercept + slope * endpoints,
            color="#202020", label="Линия регрессии")
    ax.set(xlabel="Длина карапакса CL, мм", ylabel="Ширина карапакса CW, мм")
    ax.legend(frameon=False)
    finish_figure("a1_regression", fig)


def principal_components(data, centered, z):
    metrics = []
    for key, y in (("range", centered / np.ptp(centered, axis=0)), ("z", z)):
        u, s, vt = np.linalg.svd(y, full_matrices=False)
        v = vt.T.copy()

        # Согласуем знаки по CL для первой оси и по RW для второй.
        signs = np.sign(v[[2, 1], [0, 1]])
        u[:, :2] *= signs
        v[:, :2] *= signs
        scores = u[:, :2] * np.sqrt(s[:2])
        loadings = v[:, :2] * np.sqrt(s[:2])
        total = np.sum(y**2)
        residual = np.sum((y - scores @ loadings.T) ** 2)
        shares = s**2 / total

        eig, axes = np.linalg.eigh(y.T @ y / len(y))
        eig, axes = eig[::-1], axes[:, ::-1].copy()
        axes[:, :2] *= np.sign(np.sum(v[:, :2] * axes[:, :2], axis=0))
        traditional = (y @ axes[:, :2]) / (len(y) * eig[:2])**0.25
        assert np.allclose(scores, traditional)
        assert np.allclose(s**2, len(y) * eig)
        assert np.isclose(1 - residual / total, shares[:2].sum())
        metrics.append([key, total, residual, *shares[:2], shares[:2].sum(),
                        np.max(abs(scores - traditional))])

        columns = ["PC1", "PC2"]
        weights = pd.DataFrame(v[:, :2], columns=columns,
                               index=pd.Index(FEATURES, name="feature"))
        save(f"a2_{key}_loadings", weights)
        save(f"a2_{key}_scores", pd.DataFrame(scores, data.index, columns))
        save(f"a2_{key}_spectrum", pd.DataFrame(
            {"sigma": s, "eigenvalue": eig, "share": shares},
            index=pd.Index(range(1, len(s) + 1), name="component"),
        ))

        fig, ax = plt.subplots(figsize=(5.4, 3.4))
        for sex, label, color, marker in [
            ("M", "Самцы", "#595959", "o"),
            ("F", "Самки", "#205c83", "^"),
        ]:
            ax.scatter(*scores[data.sex.eq(sex)].T, s=22, alpha=0.68,
                       color=color, marker=marker, label=label)
        ax.set(xlabel=f"ГК 1 ({shares[0]:.1%})",
               ylabel=f"ГК 2 ({shares[1]:.1%})")
        ax.legend(frameon=False)
        finish_figure(f"a2_{key}", fig)
        if key == "z":
            z_scores = scores
    save("a2_metrics", pd.DataFrame(
        metrics, columns=["scale", "tss", "rss", "pc1", "pc2",
                          "total_share", "score_error"],
    ).set_index("scale"))
    return z_scores


def clustering(data, z, scores):
    assignments = pd.DataFrame(index=data.index)
    quality = []
    for k in (3, 7):
        runs, models = [], []
        with threadpool_limits(limits=1):
            for seed in range(15):
                initial = np.random.RandomState(seed).choice(
                    len(data), k, replace=False, p=np.full(len(data), 1 / len(data)),
                )
                model = KMeans(
                    n_clusters=k, init=z[initial], n_init=1, algorithm="lloyd",
                    max_iter=500, tol=1e-8,
                ).fit(z)
                distances = z - model.cluster_centers_[model.labels_]
                wss = np.sum(distances**2)
                assert np.isclose(wss, model.inertia_)
                runs.append((seed, wss, model.n_iter_,
                             " ".join(map(str, data.index[initial]))))
                models.append(model)

        # При равенстве с точностью вычислений берём более ранний старт.
        best_seed = min(range(len(runs)), key=lambda seed: round(runs[seed][1], 12))
        best = models[best_seed]
        order = np.argsort(best.cluster_centers_.mean(axis=1))
        labels = (np.argsort(order) + 1)[best.labels_]
        assignments[f"K{k}"] = labels
        group = data.assign(cluster=labels).groupby("cluster")
        means = group[FEATURES].mean()
        sizes = group.size()
        overall = data[FEATURES].mean()
        assert np.allclose(np.average(means, axis=0, weights=sizes), overall)
        save(f"a3_k{k}_means", means.assign(n=sizes)[["n", *FEATURES]])
        save(f"a3_k{k}_deviations_pct", 100 * (means / overall - 1))
        save(f"a3_k{k}_composition", pd.crosstab(
            assignments[f"K{k}"].rename("cluster"), data.sp + data.sex,
        ).reindex(columns=["BF", "BM", "OF", "OM"], fill_value=0))
        save(f"a3_k{k}_runs", pd.DataFrame(
            runs, columns=["seed", "WSS", "iterations", "initial_ids"],
        ).set_index("seed"))
        wss = runs[best_seed][1]
        quality.append((k, best_seed, wss, 1 - wss / np.sum(z**2)))

        fig, ax = plt.subplots(figsize=(5.4, 3.4))
        markers = ("o", "s", "^", "D", "v", "P", "X")
        for label in range(1, k + 1):
            ax.scatter(*scores[labels == label].T, s=21, alpha=0.75,
                       marker=markers[label - 1], label=str(label))
        ax.set(xlabel="ГК 1 (z-scoring)", ylabel="ГК 2 (z-scoring)")
        ax.legend(title="Кластер", ncol=k, loc="lower center",
                  bbox_to_anchor=(0.5, 1.01), frameon=False,
                  columnspacing=0.7, handletextpad=0.25)
        ax.margins(y=0.10)
        finish_figure(f"a3_k{k}", fig)
    save("a3_quality", pd.DataFrame(quality, columns=[
        "K", "best_seed", "WSS", "explained_share",
    ]).set_index("K"))
    save("a3_assignments", assignments)
    return assignments["K3"].to_numpy()


def contingency(data):
    levels = ["low", "mid", "high"]
    size, size_bins = pd.qcut(data.CL, 3, labels=levels, retbins=True)
    shape, shape_bins = pd.qcut(data.RW / data.CL, 3, labels=levels, retbins=True)
    save("a4_thresholds", pd.DataFrame({"CL": size_bins, "RW_CL": shape_bins}))
    save("a4_categories", pd.DataFrame({"sex": data.sex, "size": size, "shape": shape}))
    metrics = []
    for key, categories in (("size", size), ("shape", shape)):
        counts = pd.crosstab(data.sex, categories).loc[["F", "M"], levels]
        conditional = counts.div(counts.sum(axis=0), axis=1)
        p = counts / len(data)
        expected = np.outer(p.sum(axis=1), p.sum(axis=0))
        q = p / expected - 1
        mean_q = (p * q).to_numpy().sum()
        chi2 = (((p - expected)**2) / expected).to_numpy().sum()
        assert np.isclose(mean_q, chi2)
        for name, table in (("counts", counts), ("conditional", conditional),
                            ("quetelet", q)):
            save(f"a4_{key}_{name}", table)
        metrics.append((key, mean_q, chi2, len(data) * chi2))
    save("a4_metrics", pd.DataFrame(
        metrics, columns=["table", "Q", "chi2", "pearson_counts"],
    ).set_index("table"))


def bootstrap(data, labels):
    b, seed = 20_000, 42
    rng = np.random.default_rng(seed)
    values = data.BD.to_numpy()
    means = data.assign(cluster=labels).groupby("cluster").BD.mean()
    overall = values.mean()
    low, high = means.idxmin(), means.idxmax()
    near = (means - overall).abs().idxmin()
    compared = np.array([low, high, near])

    # Индексы одни и те же для общей средней и всех кластерных средних.
    indices = rng.integers(len(data), size=(b, len(data)))
    discarded = 0
    while True:
        masks = labels[indices, None] == compared
        counts = masks.sum(axis=1)
        missing = (counts == 0).any(axis=1)
        if not missing.any():
            break
        discarded += missing.sum()
        indices[missing] = rng.integers(len(data), size=(missing.sum(), len(data)))

    sampled = values[indices]
    common = sampled.mean(axis=1)
    group_means = (masks * sampled[:, :, None]).sum(axis=1) / counts
    replicates = pd.DataFrame({
        "all_mean": common,
        "high_minus_low": group_means[:, 1] - group_means[:, 0],
        "near_minus_all": group_means[:, 2] - common,
    })
    estimates = [overall, means[high] - means[low], means[near] - overall]
    rows = []
    for (name, sample), estimate in zip(replicates.items(), estimates):
        center, sd = sample.mean(), sample.std(ddof=1)
        ordered = np.sort(sample)
        trim = b // 40
        rows.append((name, estimate, center, sd, center - 1.96 * sd,
                     center + 1.96 * sd, ordered[trim], ordered[b - trim - 1]))
    save("a5_intervals", pd.DataFrame(
        rows, columns=["comparison", "estimate", "boot_mean", "boot_sd",
                       "normal_lo", "normal_hi", "percentile_lo", "percentile_hi"],
    ).set_index("comparison"))
    save("a5_cluster_means", means.rename("BD_mean"))
    save("a5_choices", pd.Series(dict(
        B=b, seed=seed, low_cluster=low, high_cluster=high, nearest_cluster=near,
        discarded=discarded,
    ), name="value").rename_axis("item"))
    save("a5_replicates", replicates.rename_axis("trial"))


def main():
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    plt.rcParams.update({
        "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    })
    data = load_data()
    x = data[FEATURES].to_numpy()
    centered = x - x.mean(axis=0)
    z = centered / x.std(axis=0, ddof=0)
    save("descriptive", data[FEATURES].describe().T.rename_axis("feature"))
    save("correlation", data[FEATURES].corr().rename_axis("feature"))
    regression(data)
    scores = principal_components(data, centered, z)
    labels = clustering(data, z, scores)
    contingency(data)
    bootstrap(data, labels)


if __name__ == "__main__":
    main()

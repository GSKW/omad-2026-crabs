"""Convert the analysis CSVs into tables and numbers for the XeLaTeX report."""
from pathlib import Path

import pandas as pd

report = Path(__file__).resolve().parent
project = report.parent
features = ['FL', 'RW', 'CL', 'CW', 'BD']
categories = ['low', 'mid', 'high']
commands = []


def load(name):
    return pd.read_csv(project / 'results' / f'{name}.csv', index_col=0)


def number(value, digits=2):
    return f'{value:.{digits}f}'.replace('.', '{,}').replace('-', r'\ensuremath{-}')


def define(name, value):
    commands.append(f'\\newcommand{{\\{name}}}{{{value}}}')


def rows(name, values):
    define(name, '\n' + '\n'.join(' & '.join(map(str, row)) + r' \\' for row in values) + '\n')


crabs = pd.read_csv(project / 'data' / 'crabs.csv')
rows('DataRows', [[i, entry.sp, entry.sex, entry['index'],
                  *(number(entry[col], 1) for col in features)]
                 for i in [1, 25, 50, 51, 101, 151] for entry in [crabs.iloc[i - 1]]])

metrics = load('a1_metrics')['value']
for command, key, digits in [
    ('RegIntercept', 'intercept', 6), ('RegSlope', 'slope', 6),
    ('RegCorrelation', 'r', 6), ('RegDetermination', 'r2', 6),
    ('RegExplained', 'r2', 2), ('RegUnexplained', 'unexplained_pct', 2),
    ('RegDa', 'da_pct', 3), ('RegMl', 'mo_pct', 3),
    ('RegFoldDa', 'oof_da_pct', 3), ('RegFoldMl', 'oof_mo_pct', 3),
]:
    value = metrics[key] * 100 if command == 'RegExplained' else metrics[key]
    define(command, number(value, digits))

predictions = load('a1_predictions')
rows('RegPredictionRows', [[i, entry.sp + entry.sex, number(entry.CL, 1), number(entry.CW, 1),
                           number(entry.fitted, 3), number(entry.residual, 3),
                           number(100 * abs(entry.residual / entry.CW), 2),
                           number(100 * abs(entry.residual / entry.fitted), 2)]
                          for i in [25, 75, 125, 175] for entry in [predictions.loc[i]]])
rows('RegGroupRows', [[sp + sex, number(group['CL'].corr(group['CW']), 4),
                       number(group['residual'].mean(), 3)]
                      for (sp, sex), group in predictions.groupby(['sp', 'sex'])])

pca = load('a2_metrics')
rows('PcaVariationRows', [[label, number(pca.at[scale, 'tss'], 3), number(pca.at[scale, 'rss'], 3),
                           *(number(100 * pca.at[scale, col]) for col in ['pc1', 'pc2', 'total_share'])]
                          for scale, label in [('range', 'Размах'), ('z', r'$z$-оценки')]])
loadings = pd.concat([load('a2_range_loadings'), load('a2_z_loadings')], axis=1)
rows('PcaLoadingRows', [[feature, *(number(value, 3) for value in feature_loadings)]
                        for feature, feature_loadings in loadings.iterrows()])
mantissa, exponent = f"{pca['score_error'].max():.1e}".split('e')
define('PcaMaximumDifference', number(float(mantissa), 1) + r'\cdot 10^{' + str(int(exponent)) + '}')

quality = load('a3_quality')
starts = pd.concat([load(f'a3_k{k}_runs')['WSS'] for k in (3, 7)], axis=1)
rows('ClusterStarts', [[int(seed) + 1, *(r'\textbf{' + number(value, 3) + '}'
                                       if seed == quality.at[k, 'best_seed'] else number(value, 3)
                                       for k, value in zip([3, 7], values))]
                       for seed, values in starts.iterrows()])
for k, word in ((3, 'Three'), (7, 'Seven')):
    means = load(f'a3_k{k}_means')
    deviations = load(f'a3_k{k}_deviations_pct')
    rows('Cluster' + word + 'Means', [[i, int(entry['n']), *(number(entry[col]) for col in features)]
                                      for i, entry in means.iterrows()])
    rows('Cluster' + word + 'Deviations', [[i, *(number(entry[col], 1) for col in features)]
                                           for i, entry in deviations.iterrows()])
    define('Cluster' + word + 'Share', number(100 * quality.at[k, 'explained_share']))
    define('Cluster' + word + 'Start', str(int(quality.at[k, 'best_seed']) + 1))
rows('ClusterOverallMean', [['Вся таблица', len(crabs), *(number(crabs[col].mean()) for col in features)]])

thresholds = pd.read_csv(project / 'results' / 'a4_thresholds.csv')
for col, word, digits in [('CL', 'Size', 4), ('RW_CL', 'Shape', 6)]:
    low, high = thresholds[col].iloc[1:-1]
    define(word + 'Low', number(low, digits))
    define(word + 'High', number(high, digits))

for key, label in [('size', 'Size'), ('shape', 'Shape')]:
    counts = load(f'a4_{key}_counts').loc[['F', 'M'], categories]
    rows(label + 'Counts', [[sex, *entry.astype(int).tolist(), int(entry.sum())]
                            for sex, entry in counts.iterrows()] +
                           [['Итого', *counts.sum().astype(int).tolist(), int(counts.sum().sum())]])
    for suffix, title in [('conditional', 'Conditional'), ('quetelet', 'Quetelet')]:
        table = load(f'a4_{key}_{suffix}').loc[['F', 'M'], categories]
        rows(label + title, [[sex, *(number(100 * entry[col], 1) for col in categories)]
                             for sex, entry in table.iterrows()])

contingency = load('a4_metrics')
rows('ContingencyMetrics', [[label, *(number(contingency.at[key, col], 6 if col != 'pearson_counts' else 3)
                                     for col in ['Q', 'chi2', 'pearson_counts'])]
                            for key, label in [('size', r'$x_1/x_2$'), ('shape', r'$x_1/x_3$')]])

choices = load('a5_choices')['value']
for command, key in [('BootReplicates', 'B'), ('BootSeed', 'seed'), ('BootDropped', 'discarded'),
                     ('BootLow', 'low_cluster'), ('BootHigh', 'high_cluster'), ('BootNear', 'nearest_cluster')]:
    define(command, str(int(choices[key])))

intervals = load('a5_intervals')
rows('BootIntervalRows', [[label, number(entry.estimate, 3), number(entry.boot_mean, 3),
                           number(entry.boot_sd, 3),
                           '[' + number(entry.normal_lo, 3) + r'\,; ' + number(entry.normal_hi, 3) + ']',
                           '[' + number(entry.percentile_lo, 3) + r'\,; ' + number(entry.percentile_hi, 3) + ']']
                          for key, label in [('all_mean', 'Вся таблица'),
                                             ('high_minus_low', r'$C_{\BootHigh}-C_{\BootLow}$'),
                                             ('near_minus_all', r'$C_{\BootNear}-\text{все}$')]
                          for entry in [intervals.loc[key]]])
means = load('a5_cluster_means')
for command, key in [('BootLowMean', 'low_cluster'), ('BootHighMean', 'high_cluster'), ('BootNearMean', 'nearest_cluster')]:
    define(command, number(means.at[int(choices[key]), 'BD_mean'], 3))
define('BootOverallMean', number(intervals.at['all_mean', 'estimate'], 3))

(report / '_tables.tex').write_text('% Generated by make_tables.py\n' + '\n'.join(commands) + '\n', encoding='utf-8')

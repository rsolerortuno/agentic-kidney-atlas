"""Run from the atlas root with the archived local inputs. Read only."""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import stats
if not __debug__:
    raise RuntimeError('Run without -O so validation checks remain active')
from ccrcc import omics as ex
old = pd.read_parquet('data/processed/de_results.parquet')
for layer, (tf, nf) in ex.LAYERS.items():
    t, n = (ex.read_matrix(tf), ex.read_matrix(nf))
    assert t.columns.is_unique and n.columns.is_unique and t.index.is_unique and n.index.is_unique
    ref = old[(old.layer == layer) & (old.method == 'paired_t')].set_index('gene')
    cols = sorted(set(t.columns) & set(n.columns), reverse=True)
    d = t.loc[ref.index, cols] - n.loc[ref.index, cols[::-1]]
    avg = d.mean(axis=1)
    print(layer, len(ref), len(cols), (avg - ref.log2fc).abs().max(), flush=True)
    np.testing.assert_allclose(avg, ref.log2fc, atol=1e-10)
    np.testing.assert_array_equal(d.count(axis=1), ref.n_pairs)
    welch = old[(old.layer == layer) & (old.method == 'welch_t')].set_index('gene')
    if len(welch):
        a = t.loc[welch.index]
        b = n.loc[welch.index]
        np.testing.assert_allclose(a.mean(axis=1) - b.mean(axis=1), welch.log2fc, atol=1e-10)
        np.testing.assert_allclose(stats.ttest_ind(a, b, axis=1, equal_var=False, nan_policy='omit').pvalue, welch.pvalue, atol=1e-10)
        print(layer, 'Welch', len(welch))
arms = pd.read_parquet('data/processed/cnv_frequencies.parquet').groupby('arm').loss_freq.agg(['median', 'size'])
assert len(arms) == 44 and arms['median'].idxmax() == '3p'
np.testing.assert_allclose(arms.loc['3p'], [0.8, 486])
print('3p median and gene count', arms.loc['3p'].to_dict())

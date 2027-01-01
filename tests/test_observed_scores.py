import pandas as pd
import pytest
from ccrcc.observed_scores import alternatives


def test_available_zero_and_missing():
    x = pd.DataFrame({"a": [0., 1., 1.], "b": [0., 0., 1.]})
    m = pd.DataFrame({"a": [True, True, False], "b": [True, False, False]})
    r = alternatives(x, m, {"a": 1, "b": 2})
    assert r.complete_only[0] == 0
    assert pd.isna(r.complete_only[1]) and r.adjusted[1] == 3
    assert pd.isna(r.adjusted[2]) and pd.isna(r.measured_sum[2])
    with pytest.raises(ValueError):
        alternatives(x, m.iloc[::-1], {"a": 1, "b": 2})


def test_unknown_event_is_excluded(monkeypatch):
    import numpy as np
    from ccrcc import treatment
    x = pd.DataFrame([[2., 4., 5., 1.], [1., np.nan, 3., 1.]], index=["A","B"])
    c = pd.DataFrame(dict(arm=["arm"]*4, responder=[0]*4, pfs_time=[1,2,3,4], pfs_event=[1,0,1,np.nan]))
    monkeypatch.setattr(treatment, "cox_univariate", lambda *a, **k: (np.array([0.3]),)*3)
    r = treatment._arm_stats(x, c, "arm", "study")
    assert r.gene.tolist() == ["A"] and r.n.tolist() == [3] and r.n_events.tolist() == [2]

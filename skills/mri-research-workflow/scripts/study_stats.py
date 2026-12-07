"""MRFoundry study statistics for quantitative-biomarker comparisons (numpy; scipy for t, F and chi-square).
Conventions: a 1-D input holds ONE value per subject (or lesion), never one per voxel; in a 2-D input rows are
subjects and columns are sessions or raters; ci, alpha, power, loss and share arguments are fractions (0.95, not
95); p values are two-sided; NaN, a wrong shape or a percent value raises ValueError. Input that is well-formed
but degenerate (constant differences, a table with 2 rows or fewer rows than columns, a cut-off that does not beat
chance) returns the value with a warning. Test: test_study_stats.py.

Rules these helpers enforce or make easy:
- The statistical unit is the SUBJECT (or lesion), not the voxel: summarize each ROI per subject and session first
  (median), then compute AUCs, CIs and repeatability on those values. Report n as the number of subjects.
- Development/test split: choose thresholds, compartments and model settings on development subjects only, then
  apply them unchanged to held-out subjects. threshold_on_dev() makes the separation explicit.
- Uncertainty by resampling subjects (cluster bootstrap): paired comparisons resample the same subjects for both
  biomarkers.
"""

if (
    __name__ == "__main__" and "--api" in __import__("sys").argv
):  # signatures and docstrings; works without numpy
    import ast as _ast
    import sys as _sys

    _t = _ast.parse(open(__file__).read())
    _want = [a for a in _sys.argv[_sys.argv.index("--api") + 1 :] if not a.startswith("-")]
    _pub = [
        n
        for n in _t.body
        if isinstance(n, (_ast.FunctionDef, _ast.ClassDef)) and not n.name.startswith("_")
    ]
    _bad = [w for w in _want if w not in [n.name for n in _pub]]
    if _bad:
        import difflib as _dl

        print(
            f"not a public function of {__file__.split('/')[-1]}: {_bad}; close: "
            + ", ".join(_dl.get_close_matches(_bad[0], [n.name for n in _pub], 5, 0.4))
        )
        _sys.exit(1)
    if not _want:
        print((_ast.get_docstring(_t) or "").strip() + chr(10))
    for _n in _pub:
        if _want and _n.name not in _want:
            continue
        _f = (
            _n
            if isinstance(_n, _ast.FunctionDef)
            else next(
                (m for m in _n.body if isinstance(m, _ast.FunctionDef) and m.name == "__init__"),
                None,
            )
        )
        _a = _ast.unparse(_f.args).replace("self, ", "").replace("self", "") if _f else ""
        _d = (_ast.get_docstring(_n) or "").strip().splitlines()
        _k = (
            len(_d)
            if _want
            else next(
                (i + 1 for i, l in enumerate(_d[:4]) if l.rstrip().endswith((".", ")"))),
                min(len(_d), 1),
            )
        )
        _p = (
            [
                x.arg
                for x in (_f.args.posonlyargs + _f.args.args + _f.args.kwonlyargs)
                if x.arg != "self"
            ]
            if _f
            else []
        )
        _u = [
            q
            for q in _p
            if not __import__("re").search(
                r"(?<![A-Za-z0-9_])" + q + r"(?![A-Za-z0-9_])", " ".join(_d)
            )
        ]
        print(
            f"{_n.name}({_a})"
            + "".join(chr(10) + "    " + l for l in _d[:_k])
            + ((chr(10) + "    [more: --api " + _n.name + "]") if _k < len(_d) else "")
            + ((chr(10) + "    [not described: " + ", ".join(_u) + "]") if _want and _u else "")
        )
    _sys.exit(0)

import warnings
import numpy as np


def _vec(x, name):
    """x as a 1-D float array of at least 2 finite values, one per subject."""
    v = np.asarray(x, float)
    if v.ndim != 1:
        raise ValueError(
            f"{name}: shape {v.shape}; pass ONE value per subject (summarize the voxels of each subject first)"
        )
    if v.size < 2:
        raise ValueError(f"{name}: {v.size} value; at least 2 subjects are needed")
    if not np.isfinite(v).all():
        raise ValueError(
            f"{name}: {int((~np.isfinite(v)).sum())} values are NaN or infinite; exclude those subjects first"
        )
    return v


def _pair(a, b, na="a", nb="b"):
    """Two _vec arrays of the same subjects in the same order."""
    a, b = _vec(a, na), _vec(b, nb)
    if a.size != b.size:
        raise ValueError(
            f"{na} has {a.size} values, {nb} has {b.size}: a paired comparison needs the same subjects in both"
        )
    return a, b


def _frac(x, name, zero_ok=False, one_ok=False):
    """x as a float fraction with 0 < x < 1 (0 or 1 allowed on request); a percent value raises."""
    f = float(x)
    if not ((0 <= f if zero_ok else 0 < f) and (f <= 1 if one_ok else f < 1)):
        example = f"{f / 100:g}, not {f:g}" if 1 < f <= 100 else "0.95, not 95"
        raise ValueError(f"{name} = {x!r}: pass a fraction between 0 and 1 ({example})")
    return f


def _table(data, min_rows):
    """data as a finite 2-D float array: rows are subjects, columns are sessions or raters (at least 2). A table
    with 2 rows or with fewer rows than columns is used as given, with a warning (it looks transposed)."""
    Y = np.asarray(data, float)
    if Y.ndim != 2 or Y.shape[1] < 2:
        raise ValueError(
            f"data: shape {Y.shape}; rows are subjects and columns are sessions or raters (at least 2 columns)"
        )
    if Y.shape[0] < min_rows:
        raise ValueError(
            f"data: {Y.shape[0]} rows; rows are subjects and at least {min_rows} are needed "
            "(transpose an array of sessions x subjects)"
        )
    if not np.isfinite(Y).all():
        raise ValueError(
            "data: NaN or infinite values; rows are subjects: leave out a subject with a missing session"
        )
    n, k = Y.shape
    if n == 2 or n < k:
        warnings.warn(
            f"data: {n} rows x {k} columns is read as {n} subjects with {k} sessions or raters; rows are "
            "subjects: transpose the table if it holds sessions x subjects",
            stacklevel=3,
        )
    return Y


_ICC_FORMS = ("1,1", "2,1", "3,1", "1,k", "2,k", "3,k")


class _DefaultForm(str):
    """A default that icc() and icc_ci() can tell from the same form given by the caller."""


def _icc_form(form, fn):
    """'ICC(2,1)', 'icc(2, 1)' or '2,1' -> '2,1'. A call that left form out is told which form it got."""
    f = str(form).lower().replace("icc", "").replace(" ", "").strip("()")
    if f not in _ICC_FORMS:
        raise ValueError(
            f"form = {form!r}: pass one of {', '.join(_ICC_FORMS)} (ICC(2,1) is also read)"
        )
    if isinstance(form, _DefaultForm):
        warnings.warn(
            f"{fn}() was called without form and used '{f}'. icc() defaults to '3,1' and icc_ci() to '2,1': "
            "pass the same form to both and report it",
            stacklevel=3,
        )
    return f


def auc(pos, neg):
    """Mann-Whitney AUC: the probability that a value of pos exceeds a value of neg (ties count 1/2).
    pos, neg: 1-D, one value per subject of the two groups. Returns a float in [0, 1]; below 0.5 means that pos is
    the lower group. NaN raises ValueError (a NaN would count as lower than every value)."""
    p = np.asarray(pos, float)
    n = np.asarray(neg, float)
    if p.ndim != 1 or n.ndim != 1 or np.isnan(p).any() or np.isnan(n).any():
        raise ValueError(
            "auc: pos and neg are 1-D, one value per subject, without NaN (exclude those subjects first)"
        )
    p = p[:, None]
    n = n[None, :]
    return float(((p > n).sum() + 0.5 * (p == n).sum()) / (p.size * n.size))


def subject_bootstrap(values_by_subject, stat, n_boot=2000, seed=0, ci=0.95):
    """Percentile bootstrap over subjects (subjects are resampled with replacement, each with all its values).
    values_by_subject: dict subject -> object; stat: function of a list of these objects that returns a number;
    n_boot: resamples; seed: of numpy default_rng; ci: coverage as a fraction. Resamples with a non-finite stat are
    left out. Returns (estimate on all subjects, (lo, hi), number of subjects)."""
    ci = _frac(ci, "ci")
    subs = sorted(values_by_subject)
    rng = np.random.default_rng(seed)
    est = stat([values_by_subject[s] for s in subs])
    bs = []
    for _ in range(n_boot):
        pick = rng.choice(len(subs), len(subs), replace=True)
        v = stat([values_by_subject[subs[i]] for i in pick])
        if np.isfinite(v):
            bs.append(v)
    a = (1 - ci) / 2
    return float(est), (float(np.quantile(bs, a)), float(np.quantile(bs, 1 - a))), len(subs)


def roi_auc_by_subject(per_subject, biomarker, higher_in_lesion=True):
    """AUC of lesion against normal-appearing ROI values over subjects.
    per_subject: {subject: {'lesion': v, 'normal': v}} or a list of such records, v = one summary value per ROI or a
    dict {biomarker: value}; biomarker: the key used when v is a dict; higher_in_lesion: False when the lesion
    value is the lower one. Returns auc(lesion values, normal values), or the reverse."""
    rows = list(per_subject.values()) if isinstance(per_subject, dict) else list(per_subject)
    les = [d["lesion"][biomarker] if isinstance(d["lesion"], dict) else d["lesion"] for d in rows]
    nor = [d["normal"][biomarker] if isinstance(d["normal"], dict) else d["normal"] for d in rows]
    return auc(les, nor) if higher_in_lesion else auc(nor, les)


def icc_3_1(test, retest):
    """ICC(3,1) (two-way mixed, consistency, single measurement) of two sessions: an alias of icc(data, form='3,1')
    with the columns test and retest (1-D, one value per subject, same order). Returns a float."""
    test, retest = _pair(test, retest, "test", "retest")
    Y = np.stack([test, retest], 1)
    n, k = Y.shape
    gm = Y.mean()
    ssr = k * ((Y.mean(1) - gm) ** 2).sum()
    ssc = n * ((Y.mean(0) - gm) ** 2).sum()
    sse = ((Y - gm) ** 2).sum() - ssr - ssc
    msr = ssr / (n - 1)
    mse = sse / ((n - 1) * (k - 1))
    return float((msr - mse) / (msr + (k - 1) * mse))


def within_subject_cv(test, retest):
    """(wCV, RC) of two sessions: within-subject SD sw = sqrt(mean(d^2 / 2)) over the mean, and RC = 2.77 sw.
    An alias of repeatability(data) with two columns: its 'wcv_pooled' and 'rc'. test, retest: 1-D, one value per
    subject, same order. RC has the unit of the data; wCV is a fraction."""
    a, b = _pair(test, retest, "test", "retest")
    sw = np.sqrt(np.mean((a - b) ** 2 / 2))
    return float(sw / np.mean((a + b) / 2)), float(2.77 * sw)


def threshold_on_dev(dev_pos, dev_neg):
    """Cut-off with the largest Youden index J = sensitivity + specificity - 1, chosen on DEVELOPMENT subjects only.
    dev_pos, dev_neg: 1-D values of the development subjects with and without the condition; positive = HIGHER
    (negate both when the positive group is the lower one). Returns the cut-off (float, halfway between two
    neighbouring values); apply it unchanged to held-out subjects as value > cut-off. When no cut-off has J > 0
    (the positives are not higher) the cut-off is returned with a warning that says so (None when every cut-off
    has J = -1)."""
    dev_pos = np.asarray(dev_pos, float)
    dev_neg = np.asarray(dev_neg, float)
    if (
        dev_pos.ndim != 1
        or dev_neg.ndim != 1
        or not dev_pos.size
        or not dev_neg.size
        or not (np.isfinite(dev_pos).all() and np.isfinite(dev_neg).all())
    ):
        raise ValueError(
            "threshold_on_dev: dev_pos and dev_neg are 1-D, one finite value per development subject"
        )
    v = np.unique(np.r_[dev_pos, dev_neg])
    best, thr = -1, None
    for t in (v[:-1] + v[1:]) / 2 if len(v) > 1 else v:
        j = np.mean(np.asarray(dev_pos) > t) + np.mean(np.asarray(dev_neg) <= t) - 1
        if j > best:
            best, thr = j, float(t)
    if not best > 0:
        warnings.warn(
            f"threshold_on_dev: the best Youden index is {best:.2f}, not above 0: dev_pos is not higher than dev_neg, so "
            + (
                "no cut-off separates them (None is returned)"
                if thr is None
                else f"the cut-off {thr:g} does not beat chance"
            )
            + ". Swap the groups, or negate the values if the condition lowers them",
            stacklevel=2,
        )
    return thr


# ---- general repeatability and paired-comparison statistics (standard formulas) ----------------------------
def icc(data, form="3,1"):
    """Intraclass correlation of complete data (Shrout & Fleiss 1979; McGraw & Wong 1996). Returns a float.
    data: (n subjects, k sessions or raters), n >= 2, k >= 2, no NaN; a table with 2 rows or fewer rows than
    columns is computed as given, with a warning (rows are subjects). form: '1,1' one-way random; '2,1' two-way
    random, absolute agreement; '3,1' two-way mixed, consistency; '1,k', '2,k', '3,k' for the mean of the k
    measurements; 'ICC(2,1)' is also read. PASS form IN EVERY CALL and report it: the default here is '3,1' but the
    default of icc_ci is '2,1'; a call without form warns which one it used."""
    Y = _table(data, 2)
    return _icc_value(Y, _icc_form(form, "icc"))


# the same form; lets icc() see "not given"
icc.__defaults__ = (_DefaultForm(icc.__defaults__[0]),)


def _mean_squares(Y):
    """(msr, msc, mse, msw) of a (subjects, sessions) table: between rows, between columns, residual, within rows."""
    n, k = Y.shape
    gm = Y.mean()
    rm = Y.mean(1)
    cm = Y.mean(0)
    msr = k * np.sum((rm - gm) ** 2) / (n - 1)
    msc = n * np.sum((cm - gm) ** 2) / (k - 1)
    mse = np.sum((Y - rm[:, None] - cm[None, :] + gm) ** 2) / ((n - 1) * (k - 1))
    msw = np.sum((Y - rm[:, None]) ** 2) / (n * (k - 1))
    return msr, msc, mse, msw


def _icc_value(Y, f):
    """The ICC of form f ('2,1', ...) of a checked (subjects, sessions) table."""
    n, k = Y.shape
    msr, msc, mse, msw = _mean_squares(Y)
    if f == "1,1":
        return (msr - msw) / (msr + (k - 1) * msw)
    if f == "2,1":
        return (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)
    if f == "3,1":
        return (msr - mse) / (msr + (k - 1) * mse)
    if f == "1,k":
        return (msr - msw) / msr
    if f == "2,k":
        return (msr - mse) / (msr + (msc - mse) / n)
    if f == "3,k":
        return (msr - mse) / msr
    raise ValueError(f)


def repeatability(data, ci=0.95):
    """Within-subject SD, CV and repeatability coefficient (Bland & Altman 1996) of complete data.
    data: (n subjects, k >= 2 sessions), no NaN (fewer rows than columns: computed as given, with a warning that
    rows are subjects); ci: coverage of the interval of sw as a fraction. Returns a dict:
    'sw' with sw^2 = mean within-subject variance (ddof 1), 'sw_ci' (chi-square, df = n(k-1)), 'wcv_rms' =
    sqrt(mean(var_i / mean_i^2)), 'wcv_pooled' = sw / grand mean, 'rc' = 2.77 sw, 'df'. sw and rc have the unit of
    the data; the wCV values are fractions."""
    from scipy.stats import chi2

    Y = _table(data, 1)
    ci = _frac(ci, "ci")
    n, k = Y.shape
    v = Y.var(1, ddof=1)
    m = Y.mean(1)
    sw = np.sqrt(v.mean())
    df = n * (k - 1)
    a = (1 - ci) / 2
    return {
        "sw": float(sw),
        "sw_ci": [
            float(sw * np.sqrt(df / chi2.ppf(1 - a, df))),
            float(sw * np.sqrt(df / chi2.ppf(a, df))),
        ],
        "wcv_rms": float(np.sqrt(np.mean(v / m**2))),
        "wcv_pooled": float(sw / m.mean()),
        "rc": float(2.77 * sw),
        "df": int(df),
    }


def paired_difference(a, b, ci=0.95):
    """Paired t comparison of a - b. a, b: 1-D, one value per subject, same subjects in the same order;
    ci: coverage as a fraction. Returns a dict: 'mean' of a - b, 'ci' (t-based), 'dz' (Cohen's dz = mean / SD of
    the differences), 't', 'p' (two-sided), 'n', 'df'. Identical inputs give p = 1 (t = 0, dz = 0). Differences
    that are all equal and not zero (SD 0, as in a noise-free simulation) give the limit, t = dz = inf and p = 0,
    with a warning."""
    from scipy.stats import t as tdist

    a, b = _pair(a, b)
    ci = _frac(ci, "ci")
    d = a - b
    n = len(d)
    sd = d.std(ddof=1)
    se = sd / np.sqrt(n)
    if not sd > 0:
        if d.mean() == 0:
            return {
                "mean": 0.0,
                "ci": [0.0, 0.0],
                "dz": 0.0,
                "t": 0.0,
                "p": 1.0,
                "n": int(n),
                "df": int(n - 1),
            }
        warnings.warn(
            f"paired_difference: every difference equals {d.mean():g} (SD 0): t and dz are infinite and p = 0 "
            "is the limit, not a test result; report the constant difference",
            stacklevel=2,
        )
    q = tdist.ppf(1 - (1 - ci) / 2, n - 1)
    tt = d.mean() / se if se > 0 else np.inf
    return {
        "mean": float(d.mean()),
        "ci": [float(d.mean() - q * se), float(d.mean() + q * se)],
        "dz": float(d.mean() / sd) if sd > 0 else float("inf"),
        "t": float(tt),
        "p": float(2 * tdist.sf(abs(tt), n - 1)),
        "n": int(n),
        "df": int(n - 1),
    }


def bland_altman(a, b):
    """Bland-Altman agreement of two methods. a, b: 1-D, one value per subject, same order. Returns a dict: 'bias'
    = mean of a - b, 'loa' = bias -/+ 1.96 SD of the differences (95 % limits of agreement), 'n'."""
    a, b = _pair(a, b)
    d = a - b
    s = d.std(ddof=1)
    return {
        "bias": float(d.mean()),
        "loa": [float(d.mean() - 1.96 * s), float(d.mean() + 1.96 * s)],
        "n": int(len(d)),
    }


def balanced_accuracy(y_true, y_pred):
    """Mean of sensitivity and specificity. y_true, y_pred: same length, one label per subject (the declared unit),
    0/1 or bool with 1 = positive; other label values raise ValueError. Returns a float; NaN when y_true holds one
    class only."""
    t = np.asarray(y_true)
    p = np.asarray(y_pred)
    for name, v in (("y_true", t), ("y_pred", p)):
        if v.dtype != bool and (v.dtype.kind not in "iuf" or not np.isin(v, (0, 1)).all()):
            raise ValueError(
                f"balanced_accuracy: {name} must hold 0/1 or bool labels (1 = positive), got {np.unique(v)[:6].tolist()}"
            )
    if t.shape != p.shape:
        raise ValueError(f"balanced_accuracy: y_true has shape {t.shape}, y_pred {p.shape}")
    t = t.astype(bool)
    p = p.astype(bool)
    return float((np.mean(p[t]) + np.mean(~p[~t])) / 2)


# ---- sample size, two-group tests and ICC confidence intervals (standard formulas) --------------------------
def _z(p):
    from statistics import NormalDist

    return NormalDist().inv_cdf(p)


def _ceil(x):
    import math

    return int(math.ceil(x - 1e-9))


def _exact_n(n, alpha, power, sided, df, ncp):
    """Smallest m >= max(2, n - 3) whose noncentral-t power reaches power; df and ncp are functions of m."""
    from scipy.stats import nct, t as tdist

    m = max(2, n - 3)
    while True:
        dof, nc = df(m), ncp(m)
        tc = tdist.ppf(1 - alpha / sided, dof)
        pw = 1 - nct.cdf(tc, dof, nc) + (nct.cdf(-tc, dof, nc) if sided == 2 else 0)
        if pw >= power:
            return int(m)
        m += 1


def n_per_group(delta, sd, alpha=0.05, power=0.8, sided=2, exact=False):
    """Evaluable participants PER GROUP for two independent groups of equal size (rounded up once, at the end).
    n = ceil(2 ((z_{1-alpha/sided} + z_{1-beta}) sd / delta)^2), beta = 1 - power (normal approximation).
    delta: difference to detect; sd: within-group (between-participant) SD of ONE measurement per participant, in
    the unit of delta; alpha, power: fractions; sided: 1 or 2. exact=True: smallest n whose noncentral-t power
    (df = 2n - 2) reaches power (needs scipy)."""
    alpha = _frac(alpha, "alpha")
    power = _frac(power, "power")
    za, zb = _z(1 - alpha / sided), _z(power)
    n = _ceil(2 * ((za + zb) * sd / delta) ** 2)
    if not exact:
        return n
    return _exact_n(
        n, alpha, power, sided, lambda m: 2 * m - 2, lambda m: abs(delta) / (sd * np.sqrt(2.0 / m))
    )


def n_paired(delta, sd_diff, alpha=0.05, power=0.8, sided=2, exact=False):
    """Evaluable participants for a paired or crossover comparison (rounded up once, at the end).
    n = ceil(((z_{1-alpha/sided} + z_{1-beta}) sd_diff / delta)^2). delta: difference to detect; sd_diff: SD of each
    participant's difference between the two conditions, in the unit of delta (sqrt(2) times the within-subject SD
    when both conditions carry the test-retest variability; see sd_of_differences); alpha, power: fractions;
    sided: 1 or 2. exact=True: noncentral t, df = n - 1 (needs scipy)."""
    alpha = _frac(alpha, "alpha")
    power = _frac(power, "power")
    za, zb = _z(1 - alpha / sided), _z(power)
    n = _ceil(((za + zb) * sd_diff / delta) ** 2)
    if not exact:
        return n
    return _exact_n(
        n, alpha, power, sided, lambda m: m - 1, lambda m: abs(delta) / (sd_diff / np.sqrt(m))
    )


def sd_of_differences(within_subject_sd):
    """SD of a within-participant difference of two measurements that each carry within_subject_sd (the
    within-subject SD, sw of repeatability): sqrt(2) x within_subject_sd, same unit."""
    return float(np.sqrt(2.0) * within_subject_sd)


def combined_fraction(fractions):
    """Probability that a participant is lost to at least one of several independent causes: 1 - (1 - f1)(1 - f2)...
    fractions: the loss fraction of each cause (0.2, not 20). Returns a fraction."""
    return float(1 - np.prod([1 - _frac(p, "fractions", True, True) for p in fractions]))


def inflate_for_loss(n_needed, loss_fraction):
    """Participants to recruit so that n_needed remain after loss_fraction (a fraction, 0.3 not 30) is lost:
    ceil(n_needed / (1 - loss_fraction))."""
    return _ceil(n_needed / (1 - _frac(loss_fraction, "loss_fraction", True)))


def n_total_unbalanced(n_needed_per_group, minority_share, loss_fraction=0.0):
    """Recruitment when group membership is only known after enrolment (a test result splits participants):
    ceil(n_needed_per_group / (minority_share x (1 - loss_fraction))) participants so that the SMALLER group
    reaches n_needed_per_group. minority_share, loss_fraction: fractions (0.25, not 25)."""
    return _ceil(
        n_needed_per_group
        / (
            _frac(minority_share, "minority_share", False, True)
            * (1 - _frac(loss_fraction, "loss_fraction", True))
        )
    )


def pooled_sd(a, b):
    """Pooled within-group SD sqrt(((n1-1) s1^2 + (n2-1) s2^2) / (n1 + n2 - 2)) with sample variances (ddof 1).
    a, b: 1-D, one value per participant of each group."""
    a = _vec(a, "a")
    b = _vec(b, "b")
    return float(
        np.sqrt(
            ((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2)
        )
    )


def two_sample_t(a, b, ci=0.95, welch=False):
    """Two independent groups: mean(a) - mean(b) with a pooled-variance (welch=False) or Welch (welch=True) t test.
    a, b: 1-D, one value per participant of each group; ci: coverage as a fraction. Returns a dict: 'difference',
    'ci', 't', 'df', 'p' (two-sided), 'pooled_sd', 'hedges_g' (J = 1 - 3/(4 (n1 + n2) - 9)), 'n' = [n1, n2].
    Two constant groups (SD 0 in both) give p = 1 when their means are equal; when they differ the result is the
    limit (t and hedges_g infinite, p = 0; with welch=True df, ci and p are NaN), with a warning."""
    from scipy.stats import t as tdist

    a = _vec(a, "a")
    b = _vec(b, "b")
    ci = _frac(ci, "ci")
    n1, n2 = len(a), len(b)
    d = a.mean() - b.mean()
    v1, v2 = a.var(ddof=1), b.var(ddof=1)
    sp = pooled_sd(a, b)
    constant = not (v1 > 0 or v2 > 0)
    if constant and d == 0:
        return {
            "difference": 0.0,
            "ci": [0.0, 0.0],
            "t": 0.0,
            "df": float(n1 + n2 - 2),
            "p": 1.0,
            "pooled_sd": 0.0,
            "hedges_g": 0.0,
            "n": [n1, n2],
        }
    if constant:
        warnings.warn(
            f"two_sample_t: both groups are constant (SD 0) and differ by {d:g}: t and hedges_g are infinite "
            + (
                "and the Welch df, ci and p are undefined (NaN)"
                if welch
                else "and p = 0 is the limit, not a test result"
            )
            + "; report the constant difference",
            stacklevel=2,
        )
    # the limit, without numpy's notes
    with np.errstate(**({"divide": "ignore", "invalid": "ignore"} if constant else {})):
        if welch:
            se = np.sqrt(v1 / n1 + v2 / n2)
            df = (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
        else:
            se = sp * np.sqrt(1 / n1 + 1 / n2)
            df = n1 + n2 - 2
        q = tdist.ppf(1 - (1 - ci) / 2, df)
        t = d / se
        g = d / sp * (1 - 3 / (4 * (n1 + n2) - 9))
    return {
        "difference": float(d),
        "ci": [float(d - q * se), float(d + q * se)],
        "t": float(t),
        "df": float(df),
        "p": float(2 * tdist.sf(abs(t), df)),
        "pooled_sd": sp,
        "hedges_g": float(g),
        "n": [n1, n2],
    }


def icc_ci(data, form="2,1", ci=0.95):
    """ICC with its F-based confidence interval, complete data. Returns (icc, (lo, hi)); icc equals icc(data, form).
    data: (n subjects, k sessions or raters), n >= 2, k >= 2, no NaN (2 rows or fewer rows than columns: computed
    as given, with a warning that rows are subjects); average regions or repeats per session first if the
    endpoint is their mean. form as in icc(): '1,1' one-way; '2,1' two-way random, absolute agreement (Shrout &
    Fleiss 1979; McGraw & Wong 1996 ICC(A,1)); '3,1' two-way mixed, consistency; '1,k', '2,k', '3,k' for the mean
    of k measurements ('2,k' bounds by Spearman-Brown of the '2,1' bounds). PASS form IN EVERY CALL: the default
    here is '2,1' but the default of icc is '3,1'; a call without form warns which one it used. ci: coverage as a
    fraction."""
    from scipy.stats import f as fdist

    Y = _table(data, 2)
    ci = _frac(ci, "ci")
    n, k = Y.shape
    a = (1 - ci) / 2
    msr, msc, mse, msw = _mean_squares(Y)
    f = _icc_form(form, "icc_ci")
    est = float(_icc_value(Y, f))
    if f in ("1,1", "1,k"):
        F = msr / msw
        df1, df2 = n - 1, n * (k - 1)
    elif f in ("3,1", "3,k"):
        F = msr / mse
        df1, df2 = n - 1, (n - 1) * (k - 1)
    if f in ("1,1", "3,1", "1,k", "3,k"):
        FL = F / fdist.ppf(1 - a, df1, df2)
        FU = F * fdist.ppf(1 - a, df2, df1)
        if f.endswith(",1"):
            return est, (float((FL - 1) / (FL + k - 1)), float((FU - 1) / (FU + k - 1)))
        return est, (float(1 - 1 / FL), float(1 - 1 / FU))
    r = _icc_value(Y, "2,1")
    aa = k * r / (n * (1 - r))
    bb = 1 + k * r * (n - 1) / (n * (1 - r))
    v = (aa * msc + bb * mse) ** 2 / (
        (aa * msc) ** 2 / (k - 1) + (bb * mse) ** 2 / ((n - 1) * (k - 1))
    )
    Fs = fdist.ppf(1 - a, n - 1, v)
    Fss = fdist.ppf(1 - a, v, n - 1)
    lo = n * (msr - Fs * mse) / (Fs * (k * msc + (k * n - k - n) * mse) + n * msr)
    hi = n * (Fss * msr - mse) / (k * msc + (k * n - k - n) * mse + n * Fss * msr)
    if f == "2,k":
        lo, hi = k * lo / (1 + (k - 1) * lo), k * hi / (1 + (k - 1) * hi)
    return est, (float(lo), float(hi))


# the same form; lets icc_ci() see "not given"
icc_ci.__defaults__ = (_DefaultForm(icc_ci.__defaults__[0]), *icc_ci.__defaults__[1:])

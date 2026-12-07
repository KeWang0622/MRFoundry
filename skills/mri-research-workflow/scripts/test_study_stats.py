"""Tests for study_stats.py: python test_study_stats.py [folder that holds another study_stats.py]
Reference values: pairs counted by hand (AUC), Shrout & Fleiss (1979) Table 4 and psych::ICC (ICC and its interval),
scipy.stats tests (t tests), a noncentral-t power written out here (exact sample size), simulation (coverage)."""

import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.stats import nct, t as tdist, ttest_ind, ttest_rel

SCRIPTS = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent).resolve()
sys.path.insert(0, str(SCRIPTS))
import study_stats as ss  # noqa: E402

fails = []


def check(name, fn):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            ok = bool(fn())
            detail = ""
        except Exception as e:  # noqa: BLE001
            ok = False
            detail = f"   [{type(e).__name__}: {str(e)[:110]}]"
    print(("PASS " if ok else "FAIL ") + name + detail)
    if not ok:
        fails.append(name)


def raises(fn, text=""):
    """True if fn() raises ValueError whose message holds text."""
    try:
        fn()
    except ValueError as e:
        return text in str(e)
    except Exception:  # noqa: BLE001
        return False
    return False


def notes(fn):
    """The warnings a call prints."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fn()
    return " | ".join(str(x.message) for x in w)


def anova_icc(y, form):
    """ICC(2,1) and ICC(3,1) from the two-way mean squares, written out here (Shrout & Fleiss 1979, p. 423)."""
    y = np.asarray(y, float)
    n, k = y.shape
    gm = y.mean()
    msr = k * ((y.mean(1) - gm) ** 2).sum() / (n - 1)
    msc = n * ((y.mean(0) - gm) ** 2).sum() / (k - 1)
    mse = (((y - gm) ** 2).sum() - (n - 1) * msr - (k - 1) * msc) / ((n - 1) * (k - 1))
    return (msr - mse) / (msr + (k - 1) * mse + (k * (msc - mse) / n if form == "2,1" else 0))


rng = np.random.default_rng(1)
truth = rng.normal(10, 2, 30)
t = truth + rng.normal(0, 0.5, 30)
r = truth + rng.normal(0, 0.5, 30)
# Shrout & Fleiss 1979
sf = np.array(
    [[9, 2, 5, 8], [6, 1, 3, 2], [8, 4, 6, 8], [7, 1, 2, 6], [10, 5, 6, 9], [6, 2, 4, 7]], float
)
a = np.array([10.1, 11.4, 9.8, 12.0, 10.9, 11.7])
b = np.array([9.2, 11.1, 9.9, 10.7, 10.1, 11.0])
g2 = np.array([8.2, 9.1, 9.9, 8.7])
V = np.random.default_rng(7).normal(0.3, 1, (6, 500))  # 6 subjects x 500 voxels
s12 = np.random.default_rng(7).normal(50, 5, 12)[:, None]
# 12 subjects, session offset 4
Y = s12 + np.array([0.0, 4.0])[None, :] + np.random.default_rng(8).normal(0, 1, (12, 2))

# ---- AUC, bootstrap, cut-off -----------------------------------------------------------------------------------------
check(
    "auc: 8.5 of the 9 pairs of [3, 4, 5] against [1, 2, 3] are won (one tie counts 1/2)",
    lambda: ss.auc([3, 4, 5], [1, 2, 3]) == 8.5 / 9,
)
check(
    "auc: separated groups give 1 and 0, one tie gives 0.5",
    lambda: (
        ss.auc([2, 3], [0, 1]) == 1.0 and ss.auc([0, 1], [2, 3]) == 0.0 and ss.auc([1], [1]) == 0.5
    ),
)
check(
    "auc with a NaN raises (a NaN would count as a lost pair)",
    lambda: raises(lambda: ss.auc([1.0, np.nan, 3.0], [0.5, 2.0])),
)
subj = {f"S{i}": (truth[i] + 3, truth[i]) for i in range(8)}
check(
    "subject_bootstrap: the interval holds the estimate and n is the number of subjects",
    lambda: (lambda est, ci, n: n == 8 and ci[0] <= est <= ci[1])(
        *ss.subject_bootstrap(subj, lambda v: ss.auc([x[0] for x in v], [x[1] for x in v]))
    ),
)
check(
    "threshold_on_dev: the cut-off lies between separated groups",
    lambda: 3 < ss.threshold_on_dev([5, 6, 7], [1, 2, 3]) < 5,
)
check(
    "threshold_on_dev with the positives BELOW the negatives returns the cut-off 1.5 and warns that it does not beat chance",
    lambda: (
        ss.threshold_on_dev([1, 2, 3], [5, 6, 7]) == 1.5
        and "Youden index is -0.33" in notes(lambda: ss.threshold_on_dev([1, 2, 3], [5, 6, 7]))
        and notes(lambda: ss.threshold_on_dev([5, 6, 7], [1, 2, 3])) == ""
        and ss.threshold_on_dev([1], [5]) is None
        and "None is returned" in notes(lambda: ss.threshold_on_dev([1], [5]))
    ),
)
check(
    "threshold_on_dev with a NaN or an empty group raises",
    lambda: (
        raises(lambda: ss.threshold_on_dev([5, np.nan, 7], [1, 2, 3]), "finite")
        and raises(lambda: ss.threshold_on_dev([], [1, 2, 3]), "finite")
    ),
)
recs = {"S1": {"lesion": 2.0, "normal": 1.0}, "S2": {"lesion": 3.0, "normal": 1.5}}
check(
    "roi_auc_by_subject takes the dict its docstring describes, and the list of its records",
    lambda: (
        ss.roi_auc_by_subject(recs, "adc") == 1.0
        and ss.roi_auc_by_subject(list(recs.values()), "adc") == 1.0
        and ss.roi_auc_by_subject(
            {"S1": {"lesion": {"adc": 1.0}, "normal": {"adc": 2.0}}}, "adc", higher_in_lesion=False
        )
        == 1.0
    ),
)
check(
    "balanced_accuracy: one of two positives missed gives 0.75",
    lambda: ss.balanced_accuracy([1, 1, 0, 0], [1, 0, 0, 0]) == 0.75,
)
check(
    "balanced_accuracy with labels 1/2 raises (they would all read as positive)",
    lambda: raises(lambda: ss.balanced_accuracy([1, 1, 2, 2], [1, 1, 2, 2]), "0/1"),
)

# ---- repeatability and ICC -------------------------------------------------------------------------------------------
check(
    "ICC forms match Shrout & Fleiss (1979) Table 4",
    lambda: all(
        abs(ss.icc(sf, f) - v) < 0.006
        for f, v in {
            "1,1": 0.17,
            "2,1": 0.29,
            "3,1": 0.71,
            "1,k": 0.44,
            "2,k": 0.62,
            "3,k": 0.91,
        }.items()
    ),
)
check(
    "ICC intervals match psych::ICC on the Shrout & Fleiss data, and icc_ci returns the estimate of icc for the same form",
    lambda: all(
        abs(ss.icc_ci(sf, f)[1][0] - lo) < 0.011
        and abs(ss.icc_ci(sf, f)[1][1] - hi) < 0.011
        and ss.icc_ci(sf, f)[0] == float(ss.icc(sf, f))
        for f, (lo, hi) in {
            "1,1": (-0.13, 0.72),
            "2,1": (0.019, 0.76),
            "3,1": (0.34, 0.95),
            "1,k": (-0.88, 0.91),
            "2,k": (0.071, 0.93),
            "3,k": (0.68, 0.99),
        }.items()
    ),
)


def coverage():
    g = np.random.default_rng(3)
    hit = 0
    for _ in range(300):  # two-way random model with a session offset; true ICC(2,1) = 4 / 5.25
        y = (
            50
            + g.normal(0, 2, 20)[:, None]
            + g.normal(0, 0.5, 2)[None, :]
            + g.normal(0, 1, (20, 2))
        )
        lo, hi = ss.icc_ci(y, "2,1")[1]
        hit += lo <= 4 / 5.25 <= hi
    return 0.90 <= hit / 300 <= 0.99


check(
    "the ICC(2,1) interval covers the true value in 90 to 99 % of 300 simulated studies", coverage
)
check(
    "a call without form says which form it used and names both defaults (icc: 3,1; icc_ci: 2,1)",
    lambda: all(
        "'3,1'" in n and "'2,1'" in n and "form" in n
        for n in (notes(lambda: ss.icc(Y)), notes(lambda: ss.icc_ci(Y)))
    ),
)
check(
    "a call with form prints nothing; without form icc computes form 3,1 and icc_ci form 2,1",
    lambda: (
        notes(lambda: (ss.icc(Y, "3,1"), ss.icc_ci(Y, "2,1"))) == ""
        and ss.icc(Y) == ss.icc(Y, "3,1")
        and ss.icc_ci(Y) == ss.icc_ci(Y, "2,1")
    ),
)
same_file = {"__name__": "study_stats_with_calls"}
exec(
    compile(
        (SCRIPTS / "study_stats.py").read_text()
        + "\n\ndef form_given(y):\n    return icc(y, '3,1'), icc(y, form='3,1'), icc_ci(y, '2,1'), icc_ci(y, form='2,1')\n"
        + "\n\ndef form_left_out(y):\n    return icc(y), icc_ci(y), icc_ci(y, ci=0.9)\n",
        "study_stats_with_calls.py",
        "exec",
    ),
    same_file,
)
check(
    "the form of the default, passed by keyword or by a call in the file of the functions (as in a copy made by "
    "inline_helpers.py), is a form that was passed: no warning",
    lambda: (
        notes(lambda: (ss.icc(Y, form="3,1"), ss.icc_ci(Y, form="2,1"))) == ""
        and notes(lambda: same_file["form_given"](Y)) == ""
    ),
)
check(
    "a call without form is told so in the file of the functions too, also next to another argument "
    "(icc_ci(data, ci=0.9)); a guard, true before the default got its own type as well",
    lambda: (
        notes(lambda: ss.icc_ci(Y, ci=0.9)).count("without form") == 1
        and notes(lambda: same_file["form_left_out"](Y)).count("without form") == 3
    ),
)
check(
    "the form may be written 'ICC(2,1)'",
    lambda: (
        ss.icc(Y, "ICC(2,1)") == ss.icc(Y, "2,1")
        and ss.icc_ci(Y, "ICC(3,k)") == ss.icc_ci(Y, "3,k")
    ),
)
check(
    "with a session offset the interval of one form holds the estimate of that form",
    lambda: all(
        ss.icc_ci(Y, f)[1][0] <= float(ss.icc(Y, f)) <= ss.icc_ci(Y, f)[1][1]
        for f in ("2,1", "3,1")
    ),
)
check(
    "icc and icc_ci on a table with 2 rows (2 sessions x 12 subjects) give the ANOVA value and warn once: rows are subjects",
    lambda: all(
        abs(float(ss.icc(Y.T, f)) - anova_icc(Y.T, f)) < 1e-9
        and ss.icc_ci(Y.T, f)[0] == float(ss.icc(Y.T, f))
        and "rows are subjects" in notes(lambda f=f: ss.icc(Y.T, f))
        and notes(lambda f=f: ss.icc_ci(Y.T, f)).count("rows are subjects") == 1
        for f in ("2,1", "3,1")
    ),
)
check(
    "icc, icc_ci and repeatability with fewer rows than columns (4 x 6) compute and warn; 12 x 2 and 6 x 4 do not warn",
    lambda: (
        all(
            "rows are subjects" in notes(lambda f=f: f(sf.T))
            and notes(lambda f=f: f(Y)) == ""
            and notes(lambda f=f: f(sf)) == ""
            for f in (lambda y: ss.icc(y, "2,1"), lambda y: ss.icc_ci(y, "2,1"), ss.repeatability)
        )
        and abs(float(ss.icc(sf.T, "2,1")) - anova_icc(sf.T, "2,1")) < 1e-9
        and ss.repeatability(sf.T)["df"] == 20
    ),
)
check(
    "icc and icc_ci raise for one row, and all three for one column or a 1-D input (undefined)",
    lambda: (
        raises(lambda: ss.icc(Y[:1], "2,1"), "rows are subjects")
        and raises(lambda: ss.icc_ci(Y[:1], "2,1"), "rows are subjects")
        and all(
            raises(lambda f=f, y=y: f(y), "rows are subjects")
            for y in (Y[:, :1], Y[:, 0])
            for f in (lambda y: ss.icc(y, "2,1"), lambda y: ss.icc_ci(y, "2,1"), ss.repeatability)
        )
    ),
)
check(
    "icc, icc_ci and repeatability with a NaN raise",
    lambda: all(
        raises(lambda f=f: f(np.where(Y > 60, np.nan, Y)), "rows are subjects")
        for f in (lambda y: ss.icc(y, "2,1"), lambda y: ss.icc_ci(y, "2,1"), ss.repeatability)
    ),
)
check(
    "icc_3_1 is icc(form=3,1) of the two columns",
    lambda: (
        abs(ss.icc_3_1(t, r) - ss.icc(np.c_[t, r], "3,1")) < 1e-12
        and 0.85 < ss.icc_3_1(t, r) < 0.99
    ),
)
check(
    "within_subject_cv is wcv_pooled and rc of repeatability",
    lambda: (
        np.allclose(
            ss.within_subject_cv(t, r),
            (ss.repeatability(np.c_[t, r])["wcv_pooled"], ss.repeatability(np.c_[t, r])["rc"]),
            rtol=1e-12,
        )
        and 0.02 < ss.within_subject_cv(t, r)[0] < 0.08
    ),
)
g0 = np.random.default_rng(0)
Y3 = g0.normal(10, 2, 200)[:, None] + g0.normal(0, 0.5, (200, 3))
check(
    "repeatability recovers a within-subject SD of 0.5 (200 subjects x 3 sessions), df = 400",
    lambda: (
        lambda q: (
            abs(q["sw"] - 0.5) < 0.04 and q["sw_ci"][0] < 0.5 < q["sw_ci"][1] and q["df"] == 400
        )
    )(ss.repeatability(Y3)),
)

# ---- paired and two-group comparisons ----------------------------------------------------------------------------------
check(
    "paired_difference equals scipy.stats.ttest_rel and its interval holds the simulated shift 0.3",
    lambda: (
        lambda q, ref, sim: (
            abs(q["t"] - ref.statistic) < 1e-9
            and abs(q["p"] - ref.pvalue) < 1e-9
            and sim["ci"][0] < 0.3 < sim["ci"][1]
        )
    )(ss.paired_difference(a, b), ttest_rel(a, b), ss.paired_difference(Y3[:, 0] + 0.3, Y3[:, 1])),
)
check(
    "paired_difference of identical inputs gives p = 1, not p = 0",
    lambda: ss.paired_difference(a, a)["p"] == 1.0 and ss.paired_difference(a, a)["t"] == 0.0,
)
check(
    "paired_difference of a constant non-zero difference gives the limit (mean 2, t = dz = inf, p = 0) and a warning that names it",
    lambda: (
        (
            lambda q: (
                q["mean"] == 2.0
                and q["ci"] == [2.0, 2.0]
                and q["t"] == np.inf
                and q["dz"] == np.inf
                and q["p"] == 0.0
                and q["n"] == 4
            )
        )(ss.paired_difference([3, 4, 5, 6], [1, 2, 3, 4]))
        and "every difference equals 2 (SD 0)"
        in notes(lambda: ss.paired_difference([3, 4, 5, 6], [1, 2, 3, 4]))
        and notes(lambda: ss.paired_difference(a, b)) == ""
        and notes(lambda: ss.paired_difference(a, a)) == ""
    ),
)
check(
    "paired_difference with a NaN raises",
    lambda: raises(lambda: ss.paired_difference(np.r_[a, np.nan], np.r_[b, 1.0]), "NaN"),
)
check(
    "paired_difference refuses a (subjects x voxels) array: voxels are not subjects",
    lambda: raises(lambda: ss.paired_difference(V, np.zeros_like(V)), "per subject"),
)
check(
    "paired_difference and bland_altman refuse inputs of different length",
    lambda: (
        raises(lambda: ss.paired_difference(a, b[:4]), "same subjects")
        and raises(lambda: ss.bland_altman(a, b[:4]), "same subjects")
    ),
)
check(
    "bland_altman: a constant offset of 1 is the bias",
    lambda: abs(ss.bland_altman([1, 2, 3], [0, 1, 2])["bias"] - 1) < 1e-12,
)
check(
    "two_sample_t equals scipy.stats.ttest_ind (Welch and pooled)",
    lambda: (
        lambda w, ref, p, ref2: (
            abs(w["t"] - ref.statistic) < 1e-9
            and abs(w["p"] - ref.pvalue) < 1e-9
            and abs(p["p"] - ref2.pvalue) < 1e-9
            and p["ci"][0] < p["difference"] < p["ci"][1]
        )
    )(
        ss.two_sample_t(a[:5], g2, welch=True),
        ttest_ind(a[:5], g2, equal_var=False),
        ss.two_sample_t(a[:5], g2),
        ttest_ind(a[:5], g2),
    ),
)
check(
    "two_sample_t refuses a (subjects x voxels) array",
    lambda: raises(lambda: ss.two_sample_t(V, V + 0.1), "per subject"),
)
check(
    "two_sample_t of two equal constant groups gives p = 1, not NaN",
    lambda: ss.two_sample_t([1, 1, 1], [1, 1, 1])["p"] == 1.0,
)
check(
    "two_sample_t of two constant groups that differ gives the limit (difference -1, t = -inf, p = 0) and one warning that names it",
    lambda: (
        (
            lambda q: (
                q["difference"] == -1.0
                and q["t"] == -np.inf
                and q["p"] == 0.0
                and q["pooled_sd"] == 0.0
                and q["n"] == [3, 3]
            )
        )(ss.two_sample_t([1, 1, 1], [2, 2, 2]))
        and notes(lambda: ss.two_sample_t([1, 1, 1], [2, 2, 2])).startswith(
            "two_sample_t: both groups are constant (SD 0)"
        )
        and " | " not in notes(lambda: ss.two_sample_t([1, 1, 1], [2, 2, 2]))
        and notes(lambda: ss.two_sample_t(a[:5], g2)) == ""
        and "undefined (NaN)" in notes(lambda: ss.two_sample_t([1, 1, 1], [2, 2, 2], welch=True))
        and np.isnan(ss.two_sample_t([1, 1, 1], [2, 2, 2], welch=True)["p"])
    ),
)
check(
    "two_sample_t with a NaN raises",
    lambda: raises(lambda: ss.two_sample_t([1.0, np.nan, 3.0], [1.0, 2.0, 4.0]), "NaN"),
)

# ---- sample size ---------------------------------------------------------------------------------------------------------
check(
    "n_per_group: d = 0.5, alpha 0.05, power 0.8 gives 63 (normal) and 64 (exact) per group",
    lambda: (
        ss.n_per_group(0.5, 1.0, power=0.8) == 63
        and ss.n_per_group(0.5, 1.0, power=0.8, exact=True) == 64
    ),
)


def paired_power(n, dz=0.5, alpha=0.05):
    tc = tdist.ppf(1 - alpha / 2, n - 1)
    return nct.sf(tc, n - 1, dz * np.sqrt(n)) + nct.cdf(-tc, n - 1, dz * np.sqrt(n))


check(
    "n_paired: dz = 0.5, power 0.9 gives 43 (normal) and exactly 44 (noncentral t: power(43) < 0.9 <= power(44))",
    lambda: (
        ss.n_paired(1.0, 2.0, power=0.9) == 43
        and ss.n_paired(1.0, 2.0, power=0.9, exact=True) == 44
        and paired_power(43) < 0.9 <= paired_power(44)
    ),
)
check(
    "enrolment: 40 / 0.7 -> 58, 34 / 0.7 -> 49, 1 - 0.8 x 0.75 = 0.4, 30 / (0.25 x 0.7) -> 172, sqrt(2) x 2",
    lambda: (
        ss.inflate_for_loss(40, 0.3) == 58
        and ss.inflate_for_loss(34, 0.3) == 49
        and abs(ss.combined_fraction([0.2, 0.25]) - 0.4) < 1e-12
        and ss.n_total_unbalanced(30, 0.25, 0.3) == 172
        and abs(ss.sd_of_differences(2.0) - 2.828427) < 1e-6
    ),
)
for name, fn in {
    "icc_ci(ci=95)": lambda: ss.icc_ci(Y, "2,1", ci=95),
    "paired_difference(ci=95)": lambda: ss.paired_difference(a, b, ci=95),
    "two_sample_t(ci=95)": lambda: ss.two_sample_t(a, g2, ci=95),
    "repeatability(ci=95)": lambda: ss.repeatability(Y, ci=95),
    "n_per_group(power=80)": lambda: ss.n_per_group(0.5, 1.0, power=80),
    "n_paired(alpha=5)": lambda: ss.n_paired(1.0, 2.0, alpha=5),
    "inflate_for_loss(40, 30)": lambda: ss.inflate_for_loss(40, 30),
    "combined_fraction([20, 25])": lambda: ss.combined_fraction([20, 25]),
    "n_total_unbalanced(30, 25, 30)": lambda: ss.n_total_unbalanced(30, 25, 30),
}.items():
    check(
        f"a percent value raises instead of giving NaN or a negative size: {name}",
        lambda fn=fn: raises(fn, "fraction"),
    )

print("study_stats: " + ("all tests passed" if not fails else f"{len(fails)} FAILED"))
sys.exit(1 if fails else 0)

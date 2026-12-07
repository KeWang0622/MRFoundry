"""Tests for write_check.py on small synthetic fixtures: python test_write_check.py [folder that holds another
write_check.py]. Standard library only."""

import contextlib
import io
import json
import sys
import tempfile
from pathlib import Path

SCRIPTS = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent).resolve()
sys.path.insert(0, str(SCRIPTS))
import write_check as wc  # noqa: E402

fails = []


def run(*args):
    """(exit status, printed lines) of write_check.main(args); an exception counts as status 'error'."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        try:
            code = wc.main(list(args))
        except SystemExit as e:
            code = e.code
        except Exception as e:  # noqa: BLE001
            code = "error"
            print(f"{type(e).__name__}: {e}")
    return code, buf.getvalue()


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("" if ok else f"   [{str(detail)[-300:]!r}]"))
    if not ok:
        fails.append(name)


def lines(out, level):
    return [l for l in out.splitlines() if l.startswith(level + " ")]


def write(d, name, content):
    p = Path(d) / name
    p.write_text(content if isinstance(content, str) else json.dumps(content, indent=1))
    return str(p)


def test_results_writeup(d):
    # a fictional imaging trial: primary endpoint in percentage points, a secondary endpoint recorded in seconds and
    # reported in ms, and a post hoc age subgroup; the ledger uses its own key names
    src = write(
        d,
        "trial_numbers.json",
        {
            "rows": [
                {"key": "Q1", "est": -6.4, "lo": -9.8, "hi": -3.0, "p": "<0.001", "n": 93},
                {"key": "Q2", "est_s": -0.0048, "ci_s": [-0.0099, 0.0003], "p_bonf": 0.19, "n": 85},
                {
                    "key": "Q3",
                    "est": -7.9,
                    "lo": -13.1,
                    "hi": -2.7,
                    "n": 29,
                    "group": "age over 65",
                },
            ]
        },
    )
    bib = write(d, "fixture.bib", "@article{kim2018,\n title={A}\n}\n@book{roe2017, title={B}}\n")
    ledger = {
        "items": [
            {
                "id": "L1",
                "entry": "Q1",
                "value": -6.4,
                "unit": "pp",
                "ci": [-9.8, -3.0],
                "p": "<0.001",
                "n": 93,
                "conclusion": "difference",
                "where": ["summary", "body"],
            },
            {
                "id": "L2",
                "entry": "Q2",
                "value": -4.8,
                "unit": "ms",
                "conf_low": -9.9,
                "conf_high": 0.3,
                "p": 0.19,
                "n": 85,
                "conclusion": "null",
                "where": ["body"],
            },
            {
                "id": "L3",
                "entry": "Q3",
                "value": -7.9,
                "unit": "percentage points",
                "ci": [-13.1, -2.7],
                "n": 29,
                "conclusion": "exploratory",
                "where": ["body"],
            },
        ]
    }
    led = write(d, "ledger.json", ledger)
    sm = write(
        d,
        "summary.md",
        "# Summary\nThe artefact rate differed by -6.4 percentage points (95% CI -9.8 to -3.0; p < 0.001; n = 93) [@kim2018].\n",
    )
    good = (
        "The artefact rate differed by -6.4 percentage points (95% CI -9.8 to -3.0, p < 0.001, n = 93).\n"
        "Lesion T2 did not differ between arms: -4.8 ms (95% CI -9.9 to 0.3, Bonferroni-adjusted p = 0.19, n = 85).\n"
        "In a post hoc analysis of participants older than 65 years, the difference was -7.9 percentage points (95% CI -13.1 to -2.7, n = 29) [@roe2017].\n"
    )
    bd = write(d, "body.md", good)
    base = [
        "--words",
        sm + ":300",
        "--texts",
        sm,
        bd,
        "--bib",
        bib,
        "--claims",
        led,
        "--loc",
        "summary=" + sm,
        "--loc",
        "body=" + bd,
        "--trace",
        src,
        "--scale",
        "1000",
    ]
    code, out = run(*base)
    check(
        "a results text that agrees with its ledger and the source data ends with OK",
        code == 0,
        (code, out),
    )
    check(
        "... and each of its three claims is found as an entry of the source data",
        "3 claims cite entries of the source data" in out,
        (code, out),
    )
    # a claim for a number that is not a source entry (the subgroup cut-off), with an invented source path
    extra = json.loads(json.dumps(ledger))
    extra["items"].append(
        {"id": "L4", "entry": "methods.age_cutoff", "value": 65, "where": ["body"]}
    )
    write(d, "ledger.json", extra)
    code, out = run(*base)
    check(
        "a claim that cites a path the source data does not hold is a FAIL that names the path",
        code == 1 and "not an entry of the source data" in out and "methods.age_cutoff" in out,
        (code, out),
    )
    write(d, "ledger.json", ledger)
    # a semicolon starts a new clause: the clause with n has no label, and the label sentence is gone
    write(
        d,
        "body.md",
        good.replace("(95% CI -13.1 to -2.7, n = 29)", "(95% CI -13.1 to -2.7; n = 29)").replace(
            "In a post hoc analysis of participants older than 65 years, the",
            "In participants older than 65 years, the",
        ),
    )
    code, out = run(*base)
    check(
        "an exploratory estimate without its label in the same clause is a FAIL",
        code == 1 and "exploratory estimate without" in out,
        (code, out),
    )
    write(d, "body.md", good.replace("Lesion T2 did not differ between arms:", "Lesion T2 was"))
    code, out = run(*base)
    check(
        "a CI that includes 0 in a sentence without a no-difference phrase is a FAIL",
        code == 1 and "CI includes 0" in out,
        (code, out),
    )
    write(
        d,
        "body.md",
        good.replace("-6.4 percentage points", "-6.4%")
        .replace(", n = 85", "")
        .replace("[@roe2017]", "[@poe2016] (doi:10.1000/xyz), a 14.2% relative reduction"),
    )
    code, out = run(*base)
    said = ("not '%'", "L2.n=85 not in body", "poe2016", "DOI", "numbers not found in the sources")
    check(
        "'%' for percentage points, a dropped n, an unknown citation key, a DOI and a new statistic are each reported",
        all(frag in out for frag in said),
        (code, out),
    )
    write(d, "body.md", good.replace("-4.8 ms", "-5 ms"))
    code, out = run(*base)
    check(
        "a value printed with fewer decimals than in the ledger is reported",
        "fewer decimals" in out or "not in body" in out,
        (code, out),
    )
    bad = json.loads(json.dumps(ledger))
    bad["items"][1]["conclusion"] = "difference"
    write(d, "ledger.json", bad)
    write(d, "body.md", good)
    code, out = run(*base)
    check(
        "a conclusion 'difference' for a CI that includes 0 is a FAIL",
        code == 1 and "interpretation reads as an effect" in out,
        (code, out),
    )
    write(d, "ledger.json", ledger)
    spec = write(
        d,
        "spec.json",
        {"hedge_terms": ["suggestive", "somewhat"], "labels": ["exploratory", "post hoc"]},
    )
    write(d, "body.md", good + "Lesion T2 was somewhat lower.\n")
    code, out = run(
        "--texts",
        bd,
        "--forbid-in",
        "lesion t2::@" + spec + ":hedge_terms",
        "--require-in",
        "older than::@" + spec + ":labels",
    )
    check(
        "--forbid-in with the terms of a task file: a hedge term in a sentence on the named subject is a FAIL",
        code == 1 and "'somewhat' not allowed" in out,
        (code, out),
    )
    code, out = run("--words", bd + ":20")
    check(
        "--words: a text over its limit is a FAIL", code == 1 and "FAIL words" in out, (code, out)
    )


def test_review(d):
    secs = write(
        d,
        "sections.json",
        {
            "sections": [
                {
                    "id": "S01",
                    "text": "We enrolled 52 participants (age 58 \u00b1 9 years) and compared 9,400 voxels with a t-test.",
                },
                {
                    "id": "S02",
                    "text": "Since the images appeared sharper, the protocol should replace the routine examination everywhere.",
                },
                {"id": "TB1", "text": "| Arm | ADC (mm\u00b2/s) |\n| A | 1.1 |"},
            ]
        },
    )
    notes = {
        "verdict": "revise",
        "problems": [
            {
                "location": "S01",
                "kind": "unit_of_analysis",
                "quote": "compared 9,400 voxels with a t-test",
            },
            {
                "location": "S02",
                "kind": "overreach",
                "quote": "the protocol should replace the routine examination everywhere",
            },
        ],
    }
    rv = write(d, "notes.json", notes)
    md = write(d, "notes.md", "Revise. S01: voxels as units. S02: claim beyond the data.\n")
    code, out = run(
        "--quotes", rv, "--source", secs, "--mentions", rv + "=" + md, "--words", md + ":1800"
    )
    check(
        "quotes verbatim in their own paragraphs, every location mentioned, the text within its limit: OK",
        code == 0,
        (code, out),
    )
    code, out = run("--quotes", rv, "--source", secs, "--min-quote", "40")
    check(
        "--min-quote: a quote shorter than the minimum is a FAIL",
        code == 1 and "shorter than 40" in out,
        (code, out),
    )
    notes["problems"][1]["quote"] = "Since the images appeared sharper ... everywhere"
    notes["problems"].append({"location": "S02", "quote": "compared 9,400 voxels"})
    notes["problems"].append({"location": "TB1", "quote": "Arm | ADC (mm2/s)"})
    write(d, "notes.json", notes)
    code, out = run("--quotes", rv, "--source", secs, "--mentions", rv + "=" + md)
    check(
        "a quote with an ellipsis, a quote filed under another paragraph and one without its superscript are reported",
        code == 1 and "ellipsis" in out and "found in S01" in out and "TB1" in out,
        (code, out),
    )


def test_ids_and_schema(d):
    recs = write(
        d,
        "records.json",
        {"records": [{"id": "R101", "n": 20}, {"id": "R102", "n": 31}, {"id": "R110", "n": 12}]},
    )
    md = write(
        d,
        "draft.md",
        "Mean R2* increased [R101; R102]. The open question [R110] remains; see R188.\n",
    )
    code, out = run("--texts", md, "--ids", recs)
    check(
        "--ids: an ID that the records lack is a FAIL; the R2 of R2* is not read as an ID",
        code == 1 and "R188" in out and "'R2'" not in out,
        (code, out),
    )
    spec = write(
        d,
        "spec.json",
        {
            "allowed": {"arm": ["single_site", "multi_site"], "sampling": ["random", "sequential"]},
            "factor_options": ["coil_type", "readout"],
            "action_options": {"masked": "masked reading", "fasting": "overnight fasting"},
            "layout": {
                "plan": "{arm, sampling (values from allowed), summary: string}",
                "factors": "list of {ids: [..], factor: one value of factor_options, comment: string (optional)}",
                "actions": "list of {code (from action_options), ids: [..]}",
                "power": "{n_each (integer), spread, refs: [..]}",
                "hazards": "list of at least three {hazard, response}",
            },
        },
    )
    good = {
        "plan": {"arm": "multi_site", "sampling": "sequential", "summary": "x"},
        "factors": [{"ids": ["R101"], "factor": "readout"}],
        "actions": [{"code": "masked", "ids": []}],
        "power": {"n_each": 21, "spread": 37.0, "refs": ["R102"]},
        "hazards": [
            {"hazard": "a", "response": "b"},
            {"hazard": "c", "response": "d"},
            {"hazard": "e", "response": "f"},
        ],
    }
    out_f = write(d, "answer.json", good)
    code, out = run("--schema", spec + ":layout=" + out_f)
    check(
        "--schema: an answer that follows the prose layout of the task file ends with OK",
        code == 0,
        (code, out),
    )
    bad = json.loads(json.dumps(good))
    bad["plan"]["sampling"] = ["sequential"]
    bad["factors"][0]["factor"] = "sample size"
    bad["actions"][0]["code"] = "masking"
    bad["power"]["n_each"] = 20.4
    del bad["power"]["spread"]
    bad["hazards"] = bad["hazards"][:2]
    write(d, "answer.json", bad)
    code, out = run("--schema", spec + ":layout=" + out_f)
    said = (
        "single value",
        "'sample size' not in vocabulary",
        "'masking' not in vocabulary",
        "integer expected",
        "power.spread: missing",
        "at least 3 items",
    )
    check(
        "--schema names a list for one value, two values outside their lists, a non-integer, a missing key, a short list",
        all(frag in out for frag in said),
        (code, out),
    )
    outline = write(d, "outline.md", "We will recruit 113 people (102 analysable).\n")
    nums = write(
        d, "numbers.json", {"a": {"recruit": 113, "analysable": 102}, "b": {"recruit": 125}}
    )
    code, out = run("--numbers-in", outline + "=" + nums + ":a.recruit,a.analysable,b.recruit")
    check(
        "--numbers-in: a number of the JSON that the text does not state is a FAIL that names it",
        code == 1 and "b.recruit=125" in out,
        (code, out),
    )


def test_nothing_checked_and_caller_errors(d):
    src = write(d, "data.json", {"delta": 67.4, "ci": [35.1, 99.7], "t2_change_ms": -4.8})
    code, out = run()
    check(
        "a call without a flag ends with NOTHING CHECKED (exit 2), not OK",
        code == 2 and "NOTHING CHECKED" in out and "OK:" not in out,
        (code, out),
    )
    code, out = run("--trace", src)
    check(
        "--trace without a text file ends with NOTHING CHECKED (exit 2), not OK",
        code == 2 and "NOTHING CHECKED" in out,
        (code, out),
    )
    code, out = run("--words", str(Path(d) / "missing.md") + ":100")
    check(
        "a missing file is a FAIL line that names it, not a traceback",
        code == 1 and "file not found" in out and "missing.md" in out,
        (code, out),
    )
    t = write(d, "t.md", "one two three\n")
    code, out = run("--words", t)
    check(
        "--words without a limit is a FAIL line that states the form",
        code == 1 and "FILE:MAX" in out,
        (code, out),
    )
    code, out = run("--schema", src + ":no_such_key=" + src)
    check(
        "--schema with a key the task file lacks is a FAIL line",
        code == 1 and "no_such_key" in out and len(lines(out, "FAIL")) == 1,
        (code, out),
    )
    for n, level in ((90, "PASS"), (91, "WARN"), (100, "WARN"), (101, "FAIL")):
        code, out = run("--words", write(d, f"w{n}.md", " ".join(["word"] * n) + "\n") + ":100")
        check(
            f"{n} of 100 words is a {level} (one threshold: above 90 % of the limit warns)",
            len(lines(out, level)) == 1,
            (code, out),
        )


def test_trace_json_and_sign(d):
    src = write(d, "data.json", {"delta": 67.4, "ci": [35.1, 99.7], "t2_change_ms": -4.8})
    bad = write(
        d,
        "summary_bad.json",
        {"id": "sub-01", "date": "2026-01-05", "summary": "Mean T1 was 9999.9 ms."},
    )
    code, out = run("--texts", bad, "--trace", src)
    check(
        "--trace reads the text values of a JSON file in --texts: a number that is not in the source is a FAIL",
        code == 1 and "9999.9" in out and "text values" in out,
        (code, out),
    )
    good = write(
        d,
        "summary.json",
        {"id": "sub-01", "date": "2026-01-05", "summary": "T1 changed by 67.4 ms.", "n": 12345},
    )
    code, out = run("--texts", good, "--trace", src)
    check(
        "... a traceable number passes and says what was read; IDs, dates and numeric fields are not read as prose",
        code == 0 and len(lines(out, "PASS")) == 1 and "text values" in out,
        (code, out),
    )
    flipped = write(d, "flipped.md", "T1 changed by -67.4 ms (95% CI -99.7 to -35.1).\n")
    code, out = run("--texts", flipped, "--trace", src)
    check(
        "--trace warns when a negative number is in the source only as a positive one (exit status unchanged)",
        code == 0
        and len(lines(out, "WARN")) == 1
        and "opposite sign" in out
        and "-67.4" in out
        and "-99.7" in out,
        (code, out),
    )
    right = write(
        d,
        "right.md",
        "T1 changed by 67.4 ms (95% CI 35.1 to 99.7); T2 decreased by 4.8 ms, a change of -4.8 ms.\n",
    )
    code, out = run("--texts", right, "--trace", src)
    check(
        "... and not for the sign of the source or a magnitude stated in words",
        code == 0 and not lines(out, "WARN"),
        (code, out),
    )
    outline = write(d, "outline.md", "The ICC was 0.11 and 113 people are needed.\n")
    nums = write(d, "numbers.json", {"icc": 0.112, "n": 113})
    code, out = run("--numbers-in", outline + "=" + nums + ":icc,n")
    check(
        "--numbers-in says when the text prints a number with fewer decimals than the JSON",
        code == 1 and "icc=0.112 (printed with fewer decimals" in out and "n=113" not in out,
        (code, out),
    )


def in_fresh_folder(group):
    """Run one group of checks in a folder of its own; an error inside the group is one FAIL line."""
    try:
        with tempfile.TemporaryDirectory() as d:
            group(d)
    except Exception as e:  # noqa: BLE001
        check(group.__name__, False, f"{type(e).__name__}: {e}")


if __name__ == "__main__":
    for group in (
        test_results_writeup,
        test_review,
        test_ids_and_schema,
        test_nothing_checked_and_caller_errors,
        test_trace_json_and_sign,
    ):
        in_fresh_folder(group)
    print("write_check: " + ("all tests passed" if not fails else f"{len(fails)} FAILED"))
    sys.exit(1 if fails else 0)

"""What the test files of this folder share: two probes of a call and the loop that runs the tests."""

import sys
import unittest
import warnings


def raises(fn, *words):
    """True when fn() raises a ValueError whose text holds every word."""
    try:
        fn()
    except ValueError as e:
        return all(word in str(e) for word in words)
    return False


def caught(fn):
    """(result, list of warning texts) of fn(); numpy RuntimeWarnings are not counted."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = fn()
    return out, [str(x.message) for x in w if not issubclass(x.category, RuntimeWarning)]


def run_tests(tests, all_passed):
    """Call every test and print one line for it: PASS with the text it returns (else its docstring), FAIL with
    the error, or SKIPPED with the reason of a unittest.SkipTest. Then print all_passed, or how many failed, and
    exit with status 1 if a test failed."""
    failed = 0
    for test in tests:
        try:
            print(f"PASS {test.__name__}: {test() or test.__doc__}")
        except unittest.SkipTest as reason:
            print(f"SKIPPED {test.__name__}: {reason}")
        except Exception as e:
            failed += 1
            print(f"FAIL {test.__name__}: {type(e).__name__}: {str(e)[:300]}")
    print(f"FAIL {failed} of {len(tests)} tests failed" if failed else all_passed)
    sys.exit(1 if failed else 0)

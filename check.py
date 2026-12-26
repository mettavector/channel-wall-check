"""Compare two reported integrals for wall.vtp. Uses only standard Python."""

import argparse
import math
import sys

# Matched against a separate exact calculation in test_check.py.
AREA = (1.25, 0.75)
TOL = 0.000005
PAIRS = {
    "ramp": (25/16, 39/16),
    "bend": (11/8, 21/8),
    "face_mean": (7/4, 9/4),
    "smooth_before": (65/32, 63/32),
    "smooth_after": (17/8, 9/4),
    "ramp_mixed": (601/384, 303/128),
    "bend_mixed": (265/192, 159/64),
}
MEANINGS = {
    "ramp": "Ramp on points, or ramp converted to cells after clipping.",
    "bend": "Bend on points, or bend converted to cells after clipping.",
    "face_mean": "Original cell means, or either point field converted to cells before clipping.",
    "smooth_before": "Cell means averaged onto shared points before clipping.",
    "smooth_after": "Cell means averaged onto points on each clipped side separately.",
    "ramp_mixed": "Ramp averaged over vertices after clipping triangles into mixed shapes.",
    "bend_mixed": "Bend averaged over vertices after clipping triangles into mixed shapes.",
}


def close(pair, reference):
    return len(pair) == 2 and all(abs(x-y) <= TOL for x, y in zip(pair, reference))


def matching(pair):
    return [name for name, values in PAIRS.items() if close(pair, values)]


def compare(values, areas=None, expect=None):
    """Return (success, explanation) for the fixed x=1.25 fixture only."""
    if (len(values) != 2 or not all(map(math.isfinite, values)) or
            (areas is not None and (len(areas) != 2 or not all(map(math.isfinite, areas))))):
        raise ValueError("Enter two finite numbers for each pair.")
    if expect is not None and expect not in PAIRS:
        raise ValueError("Unknown reference case.")
    if areas is not None and not close(areas, AREA):
        if close(areas, AREA[::-1]):
            return False, "The areas appear reversed. Put x <= 1.25 first."
        return False, "Check coverage first. Expected areas 1.25 and 0.75."
    names = matching(values)
    if not names:
        weighted = [x*a for x, a in zip(values, AREA)]
        if matching(weighted):
            return False, "Matches area averages. Check normalization and report integrals."
        if matching(values[::-1]):
            return False, "The two values appear reversed. Put x <= 1.25 first."
        if matching([-x for x in values]):
            return False, "Matches after reversing both signs. Check the direction of the normal."
        return False, "No reference pair matches. Check the cut, field, units and conversion steps."
    lines = ["Consistent with " + name + ". " + MEANINGS[name] for name in names]
    if any(name.endswith("_mixed") for name in names):
        lines.append("Check for trapezoids and compare the point integral before conversion.")
    if areas is None:
        lines.append("Areas unchecked. Verify 1.25 and 0.75 separately.")
    gap = sum(values) - 4.
    if abs(gap) > 2*TOL:
        lines.append(f"Parts sum to {sum(values):.8g} instead of 4 ({100*gap/4:+.5g}%).")
    if expect is not None and expect not in names:
        lines.append(f"Expected {expect} with values {PAIRS[expect]}.")
        return False, " ".join(lines)
    if expect is None:
        lines.append("Use --expect to test the intended result.")
    return True, " ".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("values", nargs="*", type=float, metavar="INTEGRAL",
                        help="left and right integrals at x=1.25")
    parser.add_argument("--areas", nargs=2, type=float, metavar=("LEFT", "RIGHT"),
                        help="also check the two covered areas")
    parser.add_argument("--expect", choices=tuple(PAIRS),
                        help="fail if the pair differs from this reference")
    args = parser.parse_args(argv)
    if not args.values and args.areas is None and args.expect is None:
        print("wall.vtp at x=1.25. Left area 1.25, right area 0.75, uncut integral 4.")
        print(f"{'Reference':<17}{'Left':>13}{'Right':>13}{'Sum':>13}")
        for name, (left, right) in PAIRS.items():
            print(f"{name:<17}{left:13.9g}{right:13.9g}{left+right:13.9g}")
        print("Different workflows can give the same pair.")
        return 0
    try:
        ok, message = compare(args.values, args.areas, args.expect)
    except ValueError as err:
        parser.error(str(err))
    print(message)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
